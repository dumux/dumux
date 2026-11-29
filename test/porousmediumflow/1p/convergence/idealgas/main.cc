// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \ingroup OnePTests
 * \brief Convergence test for the stationary flow of an ideal gas on grids with randomly displaced vertices
 *
 * The density of the gas, transported with the upwind scheme, varies in space. The errors of the vertex and of the
 * element dofs are written separately.
 */
#include <config.h>

#include <cmath>
#include <iostream>
#include <memory>
#include <random>
#include <type_traits>

#include <dune/grid/common/gridfactory.hh>

#include <dumux/common/initialize.hh>
#include <dumux/common/parameters.hh>
#include <dumux/common/properties.hh>

#include <dumux/discretization/concepts.hh>
#include <dumux/assembly/fvassembler.hh>
#include <dumux/assembly/assembler.hh>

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

//! Write the relative discrete L2 errors of the pressure at the vertex and at the element dofs
template<class Problem, class GridGeometry, class SolutionVector>
void writeErrors(const Problem& problem, const GridGeometry& gridGeometry, const SolutionVector& x)
{
    double vertexError = 0.0, vertexNorm = 0.0;
    double elementError = 0.0, elementNorm = 0.0;
    auto fvGeometry = localView(gridGeometry);
    for (const auto& element : elements(gridGeometry.gridView()))
    {
        fvGeometry.bindElement(element);
        for (const auto& scv : scvs(fvGeometry))
        {
            const double exact = problem.analyticalPressure(scv.dofPosition());
            const double delta = x[scv.dofIndex()][0] - exact;
            auto& error = scv.isOverlapping() ? elementError : vertexError;
            auto& norm = scv.isOverlapping() ? elementNorm : vertexNorm;
            error += scv.volume()*delta*delta;
            norm += scv.volume()*exact*exact;
        }
    }

    using std::sqrt;
    const double h = Test::maxElementDiameter(gridGeometry.gridView());
    const double vertexL2 = sqrt(vertexError/vertexNorm);
    const double elementL2 = sqrt(elementError/elementNorm);
    std::cout << "h " << h << ": relative L2 error at the vertices " << vertexL2
              << ", at the element dofs " << elementL2 << std::endl;
    Test::writeConvergenceTestErrors(problem.name(), h, {{"L2(p)", vertexL2}, {"L2(p_b)", elementL2}});
}

} // end namespace Dumux

int main(int argc, char** argv)
{
    using namespace Dumux;

    using TypeTag = Properties::TTag::TYPETAG;

    Dumux::initialize(argc, argv);
    Parameters::init(argc, argv);

    using Grid = GetPropType<TypeTag, Properties::Grid>;
    const auto grid = makePerturbedTriangleGrid<Grid>(getParam<int>("Grid.Cells"),
                                                      getParam<double>("Grid.Displacement"),
                                                      getParam<unsigned int>("Grid.Seed"));

    using GridGeometry = GetPropType<TypeTag, Properties::GridGeometry>;
    auto gridGeometry = std::make_shared<GridGeometry>(grid->leafGridView());

    using Problem = GetPropType<TypeTag, Properties::Problem>;
    auto problem = std::make_shared<Problem>(gridGeometry);

    using SolutionVector = GetPropType<TypeTag, Properties::SolutionVector>;
    SolutionVector x(gridGeometry->numDofs());
    x = getParam<double>("Problem.InitialPressure");

    using GridVariables = GetPropType<TypeTag, Properties::GridVariables>;
    auto gridVariables = std::make_shared<GridVariables>(problem, gridGeometry);
    gridVariables->init(x);

    using Assembler = std::conditional_t<Concept::FVGridVariables<GridVariables>,
                                         FVAssembler<TypeTag, DiffMethod::numeric>,
                                         Experimental::Assembler<TypeTag, DiffMethod::numeric>>;
    auto assembler = std::make_shared<Assembler>(problem, gridGeometry, gridVariables);

    using LinearSolver = ILUBiCGSTABIstlSolver<LinearSolverTraits<GridGeometry>, LinearAlgebraTraitsFromAssembler<Assembler>>;
    auto linearSolver = std::make_shared<LinearSolver>(gridGeometry->gridView(), gridGeometry->dofMapper());

    NewtonSolver<Assembler, LinearSolver> nonLinearSolver(assembler, linearSolver);
    nonLinearSolver.solve(x);

    writeErrors(*problem, *gridGeometry, x);

    Parameters::print();

    return 0;
}
