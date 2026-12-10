// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \brief Homogeneous axisymmetric patch test of the mixed displacement-pressure hyperelastic model (Taylor-Hood pairs),
 *        see README.md.
 *
 * The largest nodal displacement error relative to the largest strain and the largest nodal pressure error relative to
 * the exact pressure have to be below <tt>Problem.Tolerance</tt>.
 */
#include <config.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <memory>

#include <dumux/common/initialize.hh>
#include <dumux/common/parameters.hh>
#include <dumux/common/properties.hh>
#include <dumux/io/grid/gridmanager_yasp.hh>
#include <dumux/linear/istlsolvers.hh>
#include <dumux/linear/linearalgebratraits.hh>
#include <dumux/linear/linearsolvertraits.hh>
#include <dumux/multidomain/assembler.hh>
#include <dumux/multidomain/newtonsolver.hh>
#include <dumux/multidomain/traits.hh>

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

    Scalar maxDisplacementError = 0.0;
    auto momentumElemDisc = localView(*momentumGridGeometry);
    for (const auto& element : elements(leafGridView))
    {
        momentumElemDisc.bind(element);
        for (const auto& localDof : localDofs(momentumElemDisc))
        {
            auto error = momentumProblem->exactDisplacement(ipData(momentumElemDisc, localDof).global());
            error.axpy(-1.0, x[momentumIdx][localDof.dofIndex()]);
            maxDisplacementError = std::max(maxDisplacementError, error.infinity_norm()/momentumProblem->strainScale());
        }
    }

    const auto exactPressure = pressureProblem->exactPressure();
    Scalar maxPressureError = 0.0;
    for (const auto& p : x[pressureIdx])
        maxPressureError = std::max(maxPressureError, std::abs(p[0] - exactPressure)/std::abs(exactPressure));

    const auto tolerance = getParam<Scalar>("Problem.Tolerance");
    std::cout << "Patch test: max nodal displacement error / strain = " << maxDisplacementError << "\n"
              << "Patch test: max nodal pressure error / pressure = " << maxPressureError << "\n";
    if (!(maxDisplacementError < tolerance) || !(maxPressureError < tolerance))
    {
        std::cerr << "Patch test failed: errors above " << tolerance << std::endl;
        return 1;
    }

    return 0;
}
