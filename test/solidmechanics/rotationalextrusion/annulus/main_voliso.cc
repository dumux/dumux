// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \brief Thick-walled cylinder under internal pressure for the mixed displacement-pressure hyperelastic model
 *        (Taylor-Hood pairs) compared with the plane-strain Lamé solution, see README.md.
 *
 * The L2 errors of the displacement and of the pressure in the meridian plane (without the weight \f$ 2\pi R \f$) are
 * written to <tt>Problem.Name</tt>-errors.csv for bin/testing/dumux_convergencetest.py.
 */
#include <config.h>

#include <cmath>
#include <iomanip>
#include <iostream>
#include <memory>
#include <string>
#include <type_traits>

#include <dune/common/fvector.hh>
#include <dune/geometry/quadraturerules.hh>

#include <dumux/common/initialize.hh>
#include <dumux/common/parameters.hh>
#include <dumux/common/properties.hh>
#include <dumux/discretization/fem/interpolationpointdata.hh>
#include <dumux/io/grid/gridmanager_yasp.hh>
#include <dumux/linear/istlsolvers.hh>
#include <dumux/linear/linearalgebratraits.hh>
#include <dumux/linear/linearsolvertraits.hh>
#include <dumux/multidomain/assembler.hh>
#include <dumux/multidomain/newtonsolver.hh>
#include <dumux/multidomain/traits.hh>

#include <test/testing/convergencetest.hh>

#include "problem_voliso.hh"

int main(int argc, char** argv)
{
    using namespace Dumux;
    using MomentumTypeTag = Properties::TTag::AxisymmetricVolIsoMomentum;
    using PressureTypeTag = Properties::TTag::AxisymmetricVolIsoPressure;
    using Traits = MultiDomainTraits<MomentumTypeTag, PressureTypeTag>;
    using Scalar = typename Traits::Scalar;

    initialize(argc, argv);
    Parameters::init(argc, argv);

    using Grid = GetPropType<MomentumTypeTag, Properties::Grid>;
    GridManager<Grid> gridManager;
    gridManager.init();
    const auto& leafGridView = gridManager.grid().leafGridView();

    using MomentumGridGeometry = GetPropType<MomentumTypeTag, Properties::GridGeometry>;
    using PressureGridGeometry = GetPropType<PressureTypeTag, Properties::GridGeometry>;
    auto momentumGridGeometry = std::make_shared<MomentumGridGeometry>(leafGridView);
    auto pressureGridGeometry = std::make_shared<PressureGridGeometry>(leafGridView);

    using CouplingManager = GetPropType<MomentumTypeTag, Properties::CouplingManager>;
    auto couplingManager = std::make_shared<CouplingManager>(momentumGridGeometry, pressureGridGeometry);
    constexpr auto momentumIdx = CouplingManager::momentumIdx;
    constexpr auto pressureIdx = CouplingManager::pressureIdx;

    using MomentumProblem = GetPropType<MomentumTypeTag, Properties::Problem>;
    using PressureProblem = GetPropType<PressureTypeTag, Properties::Problem>;
    auto momentumProblem = std::make_shared<MomentumProblem>(momentumGridGeometry, couplingManager);
    auto pressureProblem = std::make_shared<PressureProblem>(pressureGridGeometry, couplingManager);

    typename Traits::SolutionVector x;
    x[momentumIdx].resize(momentumGridGeometry->numDofs());
    x[pressureIdx].resize(pressureGridGeometry->numDofs());
    x = 0.0;

    using MomentumGridVariables = GetPropType<MomentumTypeTag, Properties::GridVariables>;
    using PressureGridVariables = GetPropType<PressureTypeTag, Properties::GridVariables>;
    auto momentumGridVariables = std::make_shared<MomentumGridVariables>(momentumProblem, momentumGridGeometry);
    auto pressureGridVariables = std::make_shared<PressureGridVariables>(pressureProblem, pressureGridGeometry);
    momentumGridVariables->init(x[momentumIdx]);
    pressureGridVariables->init(x[pressureIdx]);

    couplingManager->init(momentumProblem, pressureProblem, x);
    couplingManager->computeColorsForAssembly();

    using Assembler = Experimental::MultiDomainAssembler<Traits, CouplingManager, DiffMethod::numeric>;
    auto assembler = std::make_shared<Assembler>(std::make_tuple(momentumProblem, pressureProblem),
                                                 std::make_tuple(momentumGridGeometry, pressureGridGeometry),
                                                 std::make_tuple(momentumGridVariables, pressureGridVariables),
                                                 couplingManager);

    using LinearSolver = UMFPackIstlSolver<SeqLinearSolverTraits, LinearAlgebraTraitsFromAssembler<Assembler>>;
    auto linearSolver = std::make_shared<LinearSolver>();
    MultiDomainNewtonSolver<Assembler, LinearSolver, CouplingManager> nonlinearSolver(assembler, linearSolver, couplingManager);
    nonlinearSolver.solve(x);

    using GlobalPosition = typename Grid::template Codim<0>::Geometry::GlobalCoordinate;
    using Vector = Dune::FieldVector<Scalar, 2>;
    const auto exactPressure = pressureProblem->exactPressure();
    auto momentumElemDisc = localView(*momentumGridGeometry);
    auto pressureElemDisc = localView(*pressureGridGeometry);
    Scalar l2ErrorU = 0.0, l2NormU = 0.0, l2ErrorP = 0.0, l2NormP = 0.0;
    for (const auto& element : elements(leafGridView))
    {
        momentumElemDisc.bind(element);
        pressureElemDisc.bind(element);
        const auto& geometry = element.geometry();
        const auto& momentumBasis = momentumElemDisc.feLocalBasis();
        const auto& pressureBasis = pressureElemDisc.feLocalBasis();
        using MomentumShapeData = FEInterpolationPointData<GlobalPosition, std::decay_t<decltype(momentumBasis)>>;
        using PressureShapeData = FEInterpolationPointData<GlobalPosition, std::decay_t<decltype(pressureBasis)>>;
        for (const auto& qp : Dune::QuadratureRules<Scalar, 2>::rule(geometry.type(), 8))
        {
            const auto global = geometry.global(qp.position());
            const auto weight = qp.weight()*geometry.integrationElement(qp.position());

            const MomentumShapeData momentumShapeData(geometry, qp.position(), global, momentumBasis);
            Vector u(0.0);
            for (const auto& localDof : localDofs(momentumElemDisc))
                u.axpy(momentumShapeData.shapeValues()[localDof.index()][0], x[momentumIdx][localDof.dofIndex()]);
            const auto exactU = momentumProblem->exactDisplacement(global);
            u -= exactU;
            l2ErrorU += weight*u.two_norm2();
            l2NormU += weight*exactU.two_norm2();

            const PressureShapeData pressureShapeData(geometry, qp.position(), global, pressureBasis);
            Scalar p = 0.0;
            for (const auto& localDof : localDofs(pressureElemDisc))
                p += pressureShapeData.shapeValues()[localDof.index()][0]*x[pressureIdx][localDof.dofIndex()][0];
            l2ErrorP += weight*(p - exactPressure)*(p - exactPressure);
            l2NormP += weight*exactPressure*exactPressure;
        }
    }

    const auto hMax = Test::maxElementDiameter(leafGridView);
    std::cout << std::setprecision(10) << "Max element diameter: " << hMax << "\n"
              << "L2 error displacement: " << std::sqrt(l2ErrorU) << " (relative " << std::sqrt(l2ErrorU/l2NormU) << ")\n"
              << "L2 error pressure: " << std::sqrt(l2ErrorP) << " (relative " << std::sqrt(l2ErrorP/l2NormP) << ")\n";
    Test::writeConvergenceTestErrors(getParam<std::string>("Problem.Name"), hMax,
                                     {{"L2(u)", std::sqrt(l2ErrorU)}, {"L2(p)", std::sqrt(l2ErrorP)}});

    return 0;
}
