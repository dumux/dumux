// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \brief Clamped plates with the hybrid Mindlin-Reissner plate against exact and reference solutions
 */
#include <config.h>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <memory>
#include <string>
#include <tuple>
#include <vector>

#include <dune/common/exceptions.hh>
#include <dune/common/hybridutilities.hh>
#include <dune/common/indices.hh>
#include <dune/common/timer.hh>
#include <dune/geometry/quadraturerules.hh>
#include <dune/grid/common/gridfactory.hh>

#include <dumux/common/initialize.hh>
#include <dumux/common/parameters.hh>
#include <dumux/common/properties.hh>
#include <dumux/geometry/diameter.hh>
#include <dumux/geometry/intersectingentities.hh>

#include <dumux/linear/istlsolvers.hh>
#include <dumux/linear/linearalgebratraits.hh>
#include <dumux/linear/linearsolvertraits.hh>

#include <dumux/multidomain/assembler.hh>
#include <dumux/multidomain/traits.hh>

#include <dumux/io/grid/gridmanager_foam.hh>

#include "properties.hh"

namespace Dumux {

//! the unit square in n by n cells, each cut into two triangles along the diagonal (0,0)-(1,1)
template<class Grid>
std::shared_ptr<Grid> makeUnitSquareGrid(int n)
{
    using GlobalPosition = typename Grid::template Codim<0>::Entity::Geometry::GlobalCoordinate;
    Dune::GridFactory<Grid> factory;
    for (int j = 0; j <= n; ++j)
        for (int i = 0; i <= n; ++i)
            factory.insertVertex(GlobalPosition{ double(i)/n, double(j)/n });
    const auto index = [n](int i, int j) { return static_cast<unsigned>(j*(n + 1) + i); };
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i)
        {
            factory.insertElement(Dune::GeometryTypes::triangle, { index(i, j), index(i + 1, j), index(i + 1, j + 1) });
            factory.insertElement(Dune::GeometryTypes::triangle, { index(i, j), index(i + 1, j + 1), index(i, j + 1) });
        }
    return std::shared_ptr<Grid>(factory.createGrid());
}

} // end namespace Dumux

int main(int argc, char** argv)
{
    using namespace Dumux;

    Dumux::initialize(argc, argv);
    Parameters::init(argc, argv);

    using RotationTypeTag = Properties::TTag::MRHybridTestRotation;
    using CurlPotentialTypeTag = Properties::TTag::MRHybridTestCurlPotential;
    using DeflectionTypeTag = Properties::TTag::MRHybridTestDeflection;

    using Grid = GetPropType<RotationTypeTag, Properties::Grid>;
    const auto plateCase = getParam<std::string>("Problem.Case");
    std::shared_ptr<Grid> grid;
    GridManager<Grid> gridManager;
    if (plateCase == "disk")
    {
        gridManager.init();
        grid = std::shared_ptr<Grid>(&gridManager.grid(), [](Grid*){});
    }
    else
        grid = makeUnitSquareGrid<Grid>(getParam<int>("Grid.Cells"));
    const auto& leafGridView = grid->leafGridView();

    auto rotationGG = std::make_shared<GetPropType<RotationTypeTag, Properties::GridGeometry>>(leafGridView);
    auto curlPotentialGG = std::make_shared<GetPropType<CurlPotentialTypeTag, Properties::GridGeometry>>(leafGridView);
    auto deflectionGG = std::make_shared<GetPropType<DeflectionTypeTag, Properties::GridGeometry>>(leafGridView);

    using CouplingManager = GetPropType<RotationTypeTag, Properties::CouplingManager>;
    auto couplingManager = std::make_shared<CouplingManager>(rotationGG, curlPotentialGG, deflectionGG);
    constexpr auto rotationIdx = CouplingManager::rotationIdx;
    constexpr auto curlPotentialIdx = CouplingManager::curlPotentialIdx;
    constexpr auto deflectionIdx = CouplingManager::deflectionIdx;

    auto rotationProblem = std::make_shared<GetPropType<RotationTypeTag, Properties::Problem>>(rotationGG, couplingManager);
    auto curlPotentialProblem = std::make_shared<GetPropType<CurlPotentialTypeTag, Properties::Problem>>(curlPotentialGG, couplingManager);
    auto deflectionProblem = std::make_shared<GetPropType<DeflectionTypeTag, Properties::Problem>>(deflectionGG, couplingManager);

    using Traits = Properties::MRHybridTestMDTraits;
    typename Traits::SolutionVector x;
    x[rotationIdx].resize(rotationGG->numDofs());
    x[curlPotentialIdx].resize(curlPotentialGG->numDofs());
    x[deflectionIdx].resize(deflectionGG->numDofs());
    x = 0.0;

    auto rotationGV = std::make_shared<GetPropType<RotationTypeTag, Properties::GridVariables>>(rotationProblem, rotationGG);
    auto curlPotentialGV = std::make_shared<GetPropType<CurlPotentialTypeTag, Properties::GridVariables>>(curlPotentialProblem, curlPotentialGG);
    auto deflectionGV = std::make_shared<GetPropType<DeflectionTypeTag, Properties::GridVariables>>(deflectionProblem, deflectionGG);
    couplingManager->init(rotationProblem, curlPotentialProblem, deflectionProblem, x);
    rotationGV->init(x[rotationIdx]);
    curlPotentialGV->init(x[curlPotentialIdx]);
    deflectionGV->init(x[deflectionIdx]);

    using Assembler = Experimental::MultiDomainAssembler<Traits, CouplingManager, DiffMethod::numeric>;
    auto assembler = std::make_shared<Assembler>(
        std::make_tuple(rotationProblem, curlPotentialProblem, deflectionProblem),
        std::make_tuple(rotationGG, curlPotentialGG, deflectionGG),
        std::make_tuple(rotationGV, curlPotentialGV, deflectionGV),
        couplingManager
    );
    using LinearSolver = UMFPackIstlSolver<SeqLinearSolverTraits, LinearAlgebraTraitsFromAssembler<Assembler>>;
    auto linearSolver = std::make_shared<LinearSolver>();

    // the problem is linear: one solve, and one more to remove the round-off of the numeric Jacobian
    double assemblyTime = 0.0, solveTime = 0.0, initialResidualNorm = 0.0;
    for (int step = 0; step < 2; ++step)
    {
        couplingManager->updateSolution(x);
        assembler->updateGridVariables(x);
        Dune::Timer timer;
        assembler->assembleJacobianAndResidual(x);
        if (step == 0)
        {
            assemblyTime = timer.elapsed();
            initialResidualNorm = assembler->residual().two_norm();
        }
        timer.reset();
        auto deltaX = x;
        deltaX = 0.0;
        linearSolver->solve(assembler->jacobian(), deltaX, assembler->residual());
        if (step == 0)
            solveTime = timer.elapsed();
        x -= deltaX;
    }
    couplingManager->updateSolution(x);
    assembler->updateGridVariables(x);
    assembler->assembleResidual(x);
    const auto finalResidualNorm = assembler->residual().two_norm();

    std::size_t nonzeros = 0;
    {
        using namespace Dune::Hybrid;
        const auto& A = assembler->jacobian();
        forEach(std::make_index_sequence<3>(), [&](auto i)
        {
            forEach(std::make_index_sequence<3>(), [&](auto j)
            {
                const auto& block = A[i][j];
                using BlockType = typename std::decay_t<decltype(block)>::block_type;
                nonzeros += block.nonzeroes()*BlockType::rows*BlockType::cols;
            });
        });
    }

    using Scalar = GetPropType<RotationTypeTag, Properties::Scalar>;
    using GlobalPosition = typename Grid::template Codim<0>::Entity::Geometry::GlobalCoordinate;
    using DeflectionIndices = typename GetPropType<DeflectionTypeTag, Properties::ModelTraits>::Indices;
    const auto unknowns = 2*rotationGG->numDofs() + curlPotentialGG->numDofs() + 2*deflectionGG->numDofs();

    Scalar hMax = 0.0;
    for (const auto& element : elements(leafGridView))
        hMax = std::max(hMax, Dumux::diameter(element.geometry()));

    std::cout << std::setprecision(10)
              << "Max element diameter: " << hMax << "\n"
              << "Unknowns: " << unknowns << "\n"
              << "Nonzeros: " << nonzeros << "\n"
              << "Assembly time: " << assemblyTime << "\n"
              << "Solve time: " << solveTime << "\n"
              << "Residual norm: initial " << initialResidualNorm << " final " << finalResidualNorm << std::endl;

    bool failed = !std::isfinite(finalResidualNorm);

    if (plateCase != "square")
    {
        const bool manufactured = plateCase != "disk";
        const bool potentials = plateCase == "potentials";
        const auto order = getParam<int>("Error.QuadratureOrder", 8);
        Scalar errorW = 0.0, normW = 0.0, errorTheta = 0.0, normTheta = 0.0;
        Scalar errorPhi = 0.0, normPhi = 0.0, errorPsi = 0.0, normPsi = 0.0;
        for (const auto& element : elements(leafGridView))
        {
            const auto deflection = couplingManager->interpolant(deflectionIdx, element);
            const auto rotation = couplingManager->interpolant(rotationIdx, element);
            const auto curlPotential = couplingManager->interpolant(curlPotentialIdx, element);
            const auto geometry = element.geometry();
            for (const auto& qp : Dune::QuadratureRules<Scalar, 2>::rule(geometry.type(), order))
            {
                const auto weight = qp.weight()*geometry.integrationElement(qp.position());
                const auto globalPos = geometry.global(qp.position());
                const auto w = deflection.value(qp.position())[DeflectionIndices::verticalDeformationIdx];
                const auto wExact = deflectionProblem->exactDeflection(globalPos);
                errorW += (w - wExact)*(w - wExact)*weight;
                normW += wExact*wExact*weight;
                if (potentials)
                {
                    const auto exact = deflectionProblem->exactPotentials(globalPos);
                    const auto phi = deflection.value(qp.position())[DeflectionIndices::shearGradPotentialIdx];
                    const auto psi = curlPotential.value(qp.position())[0];
                    errorPhi += (phi - exact[0])*(phi - exact[0])*weight;
                    normPhi += exact[0]*exact[0]*weight;
                    errorPsi += (psi - exact[1])*(psi - exact[1])*weight;
                    normPsi += exact[1]*exact[1]*weight;
                }
                if (manufactured)
                {
                    auto theta = rotation.value(qp.position());
                    const auto thetaExact = deflectionProblem->exactRotation(globalPos);
                    for (int d = 0; d < 2; ++d)
                    {
                        errorTheta += (theta[d] - thetaExact[d])*(theta[d] - thetaExact[d])*weight;
                        normTheta += thetaExact[d]*thetaExact[d]*weight;
                    }
                }
            }
        }
        const auto relErrorW = std::sqrt(errorW/normW);
        std::cout << "Relative L2-error deformation w: " << relErrorW << std::endl;
        failed = failed || !std::isfinite(relErrorW);
        if (manufactured)
        {
            const auto relErrorTheta = std::sqrt(errorTheta/normTheta);
            std::cout << "Relative L2-error rotation theta: " << relErrorTheta << std::endl;
            failed = failed || !std::isfinite(relErrorTheta);
        }
        if (potentials)
        {
            // a potential set to zero has no relative error; its discrete norm is reported instead
            const auto reportPotential = [&](const std::string& name, Scalar error2, Scalar norm2)
            {
                const auto value = norm2 > 0.0 ? std::sqrt(error2/norm2) : std::sqrt(error2);
                std::cout << (norm2 > 0.0 ? "Relative L2-error " : "L2-norm ") << name << ": " << value << std::endl;
                failed = failed || !std::isfinite(value);
            };
            reportPotential("shear gradient potential phi", errorPhi, normPhi);
            reportPotential("shear curl potential psi", errorPsi, normPsi);
        }
    }
    else
    {
        const auto F = deflectionProblem->force();
        const auto D = deflectionProblem->D(GlobalPosition(0.0));
        const auto nu = deflectionProblem->poissonRatio(GlobalPosition(0.0));

        // a field of one sub-problem at a point, from one element that contains it
        const auto evaluate = [&](auto domainIdx, const GlobalPosition& pos)
        {
            const auto& gridGeometry = couplingManager->problem(domainIdx).gridDiscretization();
            const auto element = gridGeometry.element(intersectingEntities(pos, gridGeometry.boundingBoxTree()).front());
            const auto field = couplingManager->interpolant(domainIdx, element);
            const auto localPos = element.geometry().local(pos);
            return std::make_tuple(field.value(localPos), field.gradients(localPos));
        };
        const auto moment11 = [&](const GlobalPosition& pos)
        {
            const auto gradTheta = std::get<1>(evaluate(rotationIdx, pos));
            return -D*(gradTheta[0][0] + nu*gradTheta[1][1]);
        };

        // the mean of M11 over the middle half 1/4 < y < 3/4 of the edge x = 1, from the elements on it
        Scalar integral = 0.0, length = 0.0;
        for (const auto& element : elements(leafGridView))
        {
            for (const auto& intersection : intersections(leafGridView, element))
            {
                const auto center = intersection.geometry().center();
                if (!intersection.boundary() || center[0] < 1.0 - 1e-10 || center[1] < 0.25 || center[1] > 0.75)
                    continue;
                const auto field = couplingManager->interpolant(rotationIdx, element);
                const auto& faceGeometry = intersection.geometry();
                const auto& inInside = intersection.geometryInInside();
                for (const auto& qp : Dune::QuadratureRules<Scalar, 1>::rule(faceGeometry.type(), 8))
                {
                    const auto weight = qp.weight()*faceGeometry.integrationElement(qp.position());
                    const auto gradTheta = field.gradients(inInside.global(qp.position()));
                    integral += -weight*D*(gradTheta[0][0] + nu*gradTheta[1][1]);
                    length += weight;
                }
            }
        }
        if (std::abs(length - 0.5) > 1e-10)
            DUNE_THROW(Dune::InvalidStateException, "The edge stretch 1/4 < y < 3/4 is not a union of element faces");

        const auto report = [&](const std::string& what, Scalar value, Scalar reference)
        {
            const auto error = std::abs(value/reference - 1.0);
            std::cout << what << ": " << std::setprecision(12) << value << " reference " << reference
                      << " relative deviation " << std::setprecision(3) << error << std::endl;
            failed = failed || !std::isfinite(error);
        };

        // Legendre-Galerkin reference of the Kirchhoff-Love clamped square, w counted against the load
        const GlobalPosition centre(0.5);
        const auto centreDeflection = std::get<0>(evaluate(deflectionIdx, centre));
        report("Centre deflection", centreDeflection[DeflectionIndices::verticalDeformationIdx], -0.0012653191*F/D);
        report("Centre moment M11", moment11(centre), -0.02290509*F);
        report("Edge mean moment M11", integral/length, 0.0449299155*F);
        report("Centre potential phi", centreDeflection[DeflectionIndices::shearGradPotentialIdx], -0.07367135*F);
    }

    return failed ? 1 : 0;
}
