// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \ingroup TracerTests
 * \brief Convergence test for the advection of a tracer on grids with randomly displaced vertices
 *
 * The errors of the vertex and of the element dofs at the end time are written separately.
 */
#include <config.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <memory>
#include <random>

#include <dune/grid/common/gridfactory.hh>

#include <dumux/common/initialize.hh>
#include <dumux/common/parameters.hh>
#include <dumux/common/properties.hh>
#include <dumux/common/timeloop.hh>

#include <dumux/assembly/fvassembler.hh>
#include <dumux/discretization/cvfe/interpolate.hh>

#include <dumux/linear/istlsolvers.hh>
#include <dumux/linear/linearsolvertraits.hh>
#include <dumux/linear/linearalgebratraits.hh>
#include <dumux/nonlinear/newtonsolver.hh>

#include <test/testing/convergencetest.hh>

#include "properties.hh"

namespace Dumux {

//! The unit square divided into n x n squares of two triangles each, with vertices randomly displaced by up to a fraction of the square size per coordinate
template<class Grid>
std::shared_ptr<Grid> makePerturbedTriangleGrid(int n, double displacement, unsigned int seed)
{
    const double h = 1.0/n;
    std::mt19937 generator(seed);
    std::uniform_real_distribution<double> uniform(-displacement*h, displacement*h);

    Dune::GridFactory<Grid> factory;
    for (int j = 0; j <= n; ++j)
        for (int i = 0; i <= n; ++i)
            factory.insertVertex({ i*h + uniform(generator), j*h + uniform(generator) });

    const auto vertex = [n](int i, int j) { return static_cast<unsigned int>(i + j*(n+1)); };
    for (int j = 0; j < n; ++j)
    {
        for (int i = 0; i < n; ++i)
        {
            factory.insertElement(Dune::GeometryTypes::triangle, { vertex(i, j), vertex(i+1, j), vertex(i+1, j+1) });
            factory.insertElement(Dune::GeometryTypes::triangle, { vertex(i, j), vertex(i+1, j+1), vertex(i, j+1) });
        }
    }

    return std::shared_ptr<Grid>(factory.createGrid());
}

//! Write the relative discrete L2 errors of the mole fraction at the vertex and at the element dofs
template<class Problem, class GridGeometry, class SolutionVector>
void writeErrors(const Problem& problem, const GridGeometry& gridGeometry, const SolutionVector& x, double time)
{
    double vertexError = 0.0, vertexNorm = 0.0;
    double elementError = 0.0, elementNorm = 0.0;
    auto fvGeometry = localView(gridGeometry);
    for (const auto& element : elements(gridGeometry.gridView()))
    {
        fvGeometry.bindElement(element);
        for (const auto& scv : scvs(fvGeometry))
        {
            const double exact = problem.analyticalMoleFraction(scv.dofPosition(), time);
            const double delta = x[scv.dofIndex()][0] - exact;
            auto& error = scv.isOverlapping() ? elementError : vertexError;
            auto& norm = scv.isOverlapping() ? elementNorm : vertexNorm;
            error += scv.volume()*delta*delta;
            norm += scv.volume()*exact*exact;
        }
    }

    double minValue = x[0][0], maxValue = x[0][0];
    for (const auto& value : x)
    {
        minValue = std::min(minValue, value[0]);
        maxValue = std::max(maxValue, value[0]);
    }

    using std::sqrt;
    const double h = Test::maxElementDiameter(gridGeometry.gridView());
    const double vertexL2 = sqrt(vertexError/vertexNorm);
    const double elementL2 = sqrt(elementError/elementNorm);
    std::cout << "h " << h << ": relative L2 error at the vertices " << vertexL2
              << ", at the element dofs " << elementL2
              << ", mole fractions in [" << minValue << ", " << maxValue << "]" << std::endl;
    Test::writeConvergenceTestErrors(problem.name(), h, {{"L2(x)", vertexL2}, {"L2(x_b)", elementL2}});
}

} // end namespace Dumux

int main(int argc, char** argv)
{
    using namespace Dumux;

    using TypeTag = Properties::TTag::TYPETAG;

    Dumux::initialize(argc, argv);
    Parameters::init(argc, argv);

    using Grid = GetPropType<TypeTag, Properties::Grid>;
    const int cells = getParam<int>("Grid.Cells");
    const auto grid = makePerturbedTriangleGrid<Grid>(cells, getParam<double>("Grid.Displacement"),
                                                      getParam<unsigned int>("Grid.Seed"));

    using GridGeometry = GetPropType<TypeTag, Properties::GridGeometry>;
    auto gridGeometry = std::make_shared<GridGeometry>(grid->leafGridView());

    using Problem = GetPropType<TypeTag, Properties::Problem>;
    auto problem = std::make_shared<Problem>(gridGeometry);

    using SolutionVector = GetPropType<TypeTag, Properties::SolutionVector>;
    SolutionVector x(gridGeometry->numDofs());
    CVFE::interpolate(*gridGeometry, x, [&](const auto& globalPos) { return problem->initialAtPos(globalPos); });
    auto xOld = x;

    using GridVariables = GetPropType<TypeTag, Properties::GridVariables>;
    auto gridVariables = std::make_shared<GridVariables>(problem, gridGeometry);
    gridVariables->init(x);

    // time step proportional to the square size, so that the Courant number is the same on all grids
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    const auto tEnd = getParam<Scalar>("TimeLoop.TEnd");
    const auto courantNumber = getParam<Scalar>("TimeLoop.CourantNumber");
    const auto speed = problem->spatialParams().velocity().two_norm();
    using std::ceil;
    const int numSteps = static_cast<int>(ceil(tEnd*speed*cells/courantNumber));
    auto timeLoop = std::make_shared<TimeLoop<Scalar>>(0.0, tEnd/numSteps, tEnd);

    using Assembler = FVAssembler<TypeTag, DiffMethod::numeric>;
    auto assembler = std::make_shared<Assembler>(problem, gridGeometry, gridVariables, timeLoop, xOld);

    using LinearSolver = ILUBiCGSTABIstlSolver<LinearSolverTraits<GridGeometry>, LinearAlgebraTraitsFromAssembler<Assembler>>;
    auto linearSolver = std::make_shared<LinearSolver>(gridGeometry->gridView(), gridGeometry->dofMapper());

    NewtonSolver<Assembler, LinearSolver> nonLinearSolver(assembler, linearSolver);

    timeLoop->start();
    do
    {
        problem->setTime(timeLoop->time() + timeLoop->timeStepSize());
        nonLinearSolver.solve(x, *timeLoop);

        xOld = x;
        gridVariables->advanceTimeStep();
        timeLoop->advanceTimeStep();
        timeLoop->reportTimeStep();
    } while (!timeLoop->finished());

    timeLoop->finalize(grid->leafGridView().comm());

    writeErrors(*problem, *gridGeometry, x, timeLoop->time());

    Parameters::print();

    return 0;
}
