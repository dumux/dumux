// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \brief Clamped circular plate resolved through its thickness (linear elastic or hyperelastic; Box, PQ2 hybrid or
 *        PQ2FE) compared with the Mindlin-Reissner plate, see README.md.
 *
 * Computes the deflection \f$ w(0) \f$ of the midplane on the axis and the relative L2 error of the midplane deflection
 * on \f$ R \le \f$ <tt>Problem.ProfileRadius</tt> \f$ R_p \f$ against the Mindlin-Reissner solution; both have to be below
 * <tt>Problem.DeflectionTolerance</tt> and <tt>Problem.ProfileTolerance</tt>. They are written with \f$ h = t/R_p \f$ and
 * w(0) to <tt>Problem.Name</tt>-errors.csv (for bin/testing/dumux_convergencetest.py in the thickness), and the midplane
 * deflection (R, numerical, Mindlin-Reissner) at the vertices to <tt>Problem.Name</tt>-midplane.csv.
 */
#include <config.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <type_traits>
#include <vector>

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
    auto elemDisc = localView(*gridGeometry);
    const auto deflection = [&](const auto& geometry, const GlobalPosition& local)
    {
        const auto& localBasis = elemDisc.feLocalBasis();
        using ShapeData = FEInterpolationPointData<GlobalPosition, std::decay_t<decltype(localBasis)>>;
        const ShapeData shapeData(geometry, local, geometry.global(local), localBasis);
        Scalar w = 0.0;
        for (const auto& localDof : localDofs(elemDisc))
            w += shapeData.shapeValues()[localDof.index()][0]*x[localDof.dofIndex()][1];
        return w;
    };

    const auto plateRadius = problem->plateRadius();
    const auto midplane = problem->midplane();
    const auto profileRadius = getParam<Scalar>("Problem.ProfileRadius")*plateRadius;
    const auto eps = 1e-8*plateRadius;

    Scalar centerDeflection = 0.0;
    Scalar profileError = 0.0, profileNorm = 0.0;
    std::vector<std::array<Scalar, 2>> midplaneValues;
    const auto& edgeRule = Dune::QuadratureRules<Scalar, 1>::rule(Dune::GeometryTypes::line, 8);
    for (const auto& element : elements(leafGridView))
    {
        const auto& geometry = element.geometry();
        const auto lowerLeft = geometry.corner(0);
        const auto upperRight = geometry.corner(3);
        if (std::abs(lowerLeft[1] - midplane) > eps)
            continue;

        elemDisc.bind(element);
        midplaneValues.push_back({lowerLeft[0], deflection(geometry, GlobalPosition({0.0, 0.0}))});
        if (upperRight[0] > plateRadius - eps)
            midplaneValues.push_back({upperRight[0], deflection(geometry, GlobalPosition({1.0, 0.0}))});
        if (lowerLeft[0] < eps)
            centerDeflection = deflection(geometry, GlobalPosition({0.0, 0.0}));

        if (upperRight[0] > profileRadius + eps)
            continue;
        const auto length = upperRight[0] - lowerLeft[0];
        for (const auto& qp : edgeRule)
        {
            const GlobalPosition local({qp.position()[0], 0.0});
            const auto exact = problem->plateDeflection(geometry.global(local)[0]);
            const auto error = deflection(geometry, local) - exact;
            profileError += qp.weight()*length*error*error;
            profileNorm += qp.weight()*length*exact*exact;
        }
    }

    const auto name = getParam<std::string>("Problem.Name");
    std::sort(midplaneValues.begin(), midplaneValues.end());
    std::ofstream midplaneFile(name + "-midplane.csv");
    midplaneFile << std::setprecision(12) << "R,w,w_mindlin_reissner\n";
    for (const auto& [R, w] : midplaneValues)
        midplaneFile << R << "," << w << "," << problem->plateDeflection(R) << "\n";

    const auto referenceDeflection = problem->plateDeflection(0.0);
    const auto deflectionError = std::abs(centerDeflection - referenceDeflection)/std::abs(referenceDeflection);
    const auto relativeProfileError = std::sqrt(profileError/profileNorm);
    std::cout << std::setprecision(10) << "t/R_p: " << problem->thickness()/plateRadius << "\n"
              << "w(0): " << centerDeflection << " (Mindlin-Reissner " << referenceDeflection
              << ", relative deviation " << deflectionError << ")\n"
              << "Relative L2 error of the midplane deflection for R <= " << profileRadius << ": "
              << relativeProfileError << "\n";
    Test::writeConvergenceTestErrors(name, problem->thickness()/plateRadius, {
        {"w0", centerDeflection}, {"w0_deviation", deflectionError}, {"profile_error", relativeProfileError}
    });

    const auto deflectionTolerance = getParam<Scalar>("Problem.DeflectionTolerance");
    const auto profileTolerance = getParam<Scalar>("Problem.ProfileTolerance");
    if (!(deflectionError < deflectionTolerance) || !(relativeProfileError < profileTolerance))
    {
        std::cerr << "Plate validation failed" << std::endl;
        return 1;
    }

    return 0;
}
