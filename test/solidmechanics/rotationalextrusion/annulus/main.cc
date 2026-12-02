// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \brief Thick-walled cylinder under internal pressure (linear elastic or hyperelastic; Box, PQ2 hybrid or PQ2FE)
 *        compared with the plane-strain Lamé solution, see README.md.
 *
 * The L2 error of the displacement in the meridian plane (without the weight \f$ 2\pi R \f$) is written to
 * <tt>Problem.Name</tt>-errors.csv for bin/testing/dumux_convergencetest.py.
 */
#include <config.h>

#include <cmath>
#include <iomanip>
#include <iostream>
#include <memory>
#include <type_traits>

#include <dune/common/fvector.hh>
#include <dune/geometry/quadraturerules.hh>

#include <dumux/common/initialize.hh>
#include <dumux/common/parameters.hh>
#include <dumux/common/properties.hh>
#include <dumux/assembly/assembler.hh>
#include <dumux/discretization/fem/interpolationpointdata.hh>
#include <dumux/io/grid/gridmanager_yasp.hh>
#include <dumux/linear/istlsolvers.hh>
#include <dumux/linear/linearalgebratraits.hh>
#include <dumux/linear/linearsolvertraits.hh>
#include <dumux/nonlinear/newtonsolver.hh>

#include <test/testing/convergencetest.hh>

#include "problem.hh"

int main(int argc, char** argv)
{
    using namespace Dumux;
    using TypeTag = Properties::TTag::AxisymmetricSolidTest;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;

    initialize(argc, argv);
    Parameters::init(argc, argv);

    using Grid = GetPropType<TypeTag, Properties::Grid>;
    GridManager<Grid> gridManager;
    gridManager.init();
    const auto& leafGridView = gridManager.grid().leafGridView();

    using GridGeometry = GetPropType<TypeTag, Properties::GridGeometry>;
    auto gridGeometry = std::make_shared<GridGeometry>(leafGridView);

    using Problem = GetPropType<TypeTag, Properties::Problem>;
    auto problem = std::make_shared<Problem>(gridGeometry);

    using SolutionVector = GetPropType<TypeTag, Properties::SolutionVector>;
    SolutionVector x(gridGeometry->numDofs());
    x = 0.0;

    using GridVariables = GetPropType<TypeTag, Properties::GridVariables>;
    auto gridVariables = std::make_shared<GridVariables>(problem, gridGeometry);
    gridVariables->init(x);

    using Assembler = Experimental::Assembler<TypeTag, DiffMethod::numeric>;
    auto assembler = std::make_shared<Assembler>(problem, gridGeometry, gridVariables);

    using LinearSolver = UMFPackIstlSolver<SeqLinearSolverTraits, LinearAlgebraTraitsFromAssembler<Assembler>>;
    auto linearSolver = std::make_shared<LinearSolver>();
    NewtonSolver<Assembler, LinearSolver> nonlinearSolver(assembler, linearSolver);
    nonlinearSolver.solve(x);

    using GlobalPosition = typename Grid::template Codim<0>::Geometry::GlobalCoordinate;
    using Vector = Dune::FieldVector<Scalar, 2>;
    auto elemDisc = localView(*gridGeometry);
    Scalar l2Error = 0.0, l2Norm = 0.0;
    for (const auto& element : elements(leafGridView))
    {
        elemDisc.bind(element);
        const auto& geometry = element.geometry();
        const auto& localBasis = elemDisc.feLocalBasis();
        using ShapeData = FEInterpolationPointData<GlobalPosition, std::decay_t<decltype(localBasis)>>;
        for (const auto& qp : Dune::QuadratureRules<Scalar, 2>::rule(geometry.type(), 8))
        {
            const auto global = geometry.global(qp.position());
            const ShapeData shapeData(geometry, qp.position(), global, localBasis);
            Vector error(0.0);
            for (const auto& localDof : localDofs(elemDisc))
                error.axpy(shapeData.shapeValues()[localDof.index()][0], x[localDof.dofIndex()]);
            const auto exact = problem->exactDisplacement(global);
            error -= exact;
            const auto weight = qp.weight()*geometry.integrationElement(qp.position());
            l2Error += weight*error.two_norm2();
            l2Norm += weight*exact.two_norm2();
        }
    }

    const auto hMax = Test::maxElementDiameter(leafGridView);
    std::cout << std::setprecision(10) << "Max element diameter: " << hMax << "\n"
              << "L2 error displacement: " << std::sqrt(l2Error)
              << " (relative " << std::sqrt(l2Error/l2Norm) << ")\n";
    Test::writeConvergenceTestErrors(getParam<std::string>("Problem.Name"), hMax, {{"L2(u)", std::sqrt(l2Error)}});

    return 0;
}
