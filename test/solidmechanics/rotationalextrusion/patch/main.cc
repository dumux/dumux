// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \brief Homogeneous axisymmetric patch test (linear elastic or hyperelastic; Box, PQ2 hybrid or PQ2FE), see README.md.
 *
 * The largest nodal error relative to the largest strain has to be below <tt>Problem.Tolerance</tt>.
 */
#include <config.h>

#include <algorithm>
#include <iostream>
#include <memory>

#include <dumux/common/initialize.hh>
#include <dumux/common/parameters.hh>
#include <dumux/common/properties.hh>
#include <dumux/assembly/assembler.hh>
#include <dumux/io/grid/gridmanager_yasp.hh>
#include <dumux/linear/istlsolvers.hh>
#include <dumux/linear/linearalgebratraits.hh>
#include <dumux/linear/linearsolvertraits.hh>
#include <dumux/nonlinear/newtonsolver.hh>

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

    Scalar maxError = 0.0;
    auto elemDisc = localView(*gridGeometry);
    for (const auto& element : elements(leafGridView))
    {
        elemDisc.bind(element);
        for (const auto& localDof : localDofs(elemDisc))
        {
            auto error = problem->exactDisplacement(ipData(elemDisc, localDof).global());
            error.axpy(-1.0, x[localDof.dofIndex()]);
            maxError = std::max(maxError, error.infinity_norm()/problem->strainScale());
        }
    }

    const auto tolerance = getParam<Scalar>("Problem.Tolerance");
    std::cout << "Patch test: max nodal error / strain = " << maxError << "\n";
    if (!(maxError < tolerance))
    {
        std::cerr << "Patch test failed: " << maxError << " >= " << tolerance << std::endl;
        return 1;
    }

    return 0;
}
