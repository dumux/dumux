// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \brief Test of the upwind value on the overlapping sub-control volume faces of the PQ1Bubble scheme
 *
 * For a field that is linear in space, the value has to equal the field at the face center for both flow
 * directions, and the advective balance over the overlapping sub-control volume for a uniform velocity has to
 * equal its volume times the directional derivative of the field. The grids have randomly displaced vertices,
 * so the quadrilaterals and hexahedra are not parallelograms or parallelepipeds.
 */
#include <config.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <memory>
#include <numeric>
#include <random>
#include <string>
#include <vector>

#include <dune/common/exceptions.hh>
#include <dune/common/fmatrix.hh>
#include <dune/common/fvector.hh>
#include <dune/geometry/type.hh>
#include <dune/grid/common/gridfactory.hh>
#include <dune/grid/uggrid.hh>

#include <dumux/common/initialize.hh>
#include <dumux/discretization/pq1bubble/fvgridgeometry.hh>
#include <dumux/discretization/pq1bubble/overlappingscvfupwind.hh>

namespace Dumux {

// a lattice of cubes with randomly displaced vertices, optionally split into the simplices of the Kuhn triangulation
template<int dim>
std::unique_ptr<Dune::UGGrid<dim>> makePerturbedGrid(bool simplices, int numCellsPerDirection, double displacement, std::mt19937& generator)
{
    using GlobalPosition = Dune::FieldVector<double, dim>;
    const int n = numCellsPerDirection;
    const double h = 1.0/n;
    std::uniform_real_distribution<double> uniform(-displacement*h, displacement*h);

    const auto vertexIndex = [n](const std::array<int, dim>& lattice)
    {
        int index = 0;
        for (int k = dim-1; k >= 0; --k)
            index = index*(n+1) + lattice[k];
        return static_cast<unsigned int>(index);
    };

    Dune::GridFactory<Dune::UGGrid<dim>> factory;
    std::vector<GlobalPosition> vertices;
    for (int v = 0; v < static_cast<int>(std::pow(n+1, dim)); ++v)
    {
        GlobalPosition x;
        for (int k = 0, rest = v; k < dim; ++k, rest /= n+1)
            x[k] = (rest % (n+1))*h + uniform(generator);
        vertices.push_back(x);
        factory.insertVertex(x);
    }

    for (int c = 0; c < static_cast<int>(std::pow(n, dim)); ++c)
    {
        std::array<int, dim> base;
        for (int k = 0, rest = c; k < dim; ++k, rest /= n)
            base[k] = rest % n;

        if (!simplices)
        {
            std::vector<unsigned int> corners;
            for (int i = 0; i < (1<<dim); ++i)
            {
                auto lattice = base;
                for (int k = 0; k < dim; ++k)
                    if (i & (1<<k))
                        ++lattice[k];
                corners.push_back(vertexIndex(lattice));
            }
            factory.insertElement(Dune::GeometryTypes::cube(dim), corners);
            continue;
        }

        std::array<int, dim> permutation;
        std::iota(permutation.begin(), permutation.end(), 0);
        do
        {
            auto lattice = base;
            std::vector<unsigned int> corners{ vertexIndex(lattice) };
            for (int k : permutation)
            {
                ++lattice[k];
                corners.push_back(vertexIndex(lattice));
            }

            Dune::FieldMatrix<double, dim, dim> edges;
            for (int k = 0; k < dim; ++k)
                edges[k] = vertices[corners[k+1]] - vertices[corners[0]];
            if (edges.determinant() < 0.0)
                std::swap(corners[dim-1], corners[dim]);

            factory.insertElement(Dune::GeometryTypes::simplex(dim), corners);
        } while (std::next_permutation(permutation.begin(), permutation.end()));
    }

    return std::unique_ptr<Dune::UGGrid<dim>>(factory.createGrid());
}

template<class GridView>
void testOverlappingScvfUpwindValue(const GridView& gridView, const std::string& name,
                                    bool meanOfDofValuesIsInexact, std::mt19937& generator)
{
    static constexpr int dim = GridView::dimension;
    using GridGeometry = PQ1BubbleFVGridGeometry<double, GridView, true>;
    using Vector = Dune::FieldVector<double, dim>;

    std::uniform_real_distribution<double> uniform(-1.0, 1.0);
    Dune::FieldMatrix<double, dim, dim> gradient;
    Vector offset, velocity;
    for (int i = 0; i < dim; ++i)
    {
        offset[i] = uniform(generator);
        velocity[i] = uniform(generator);
        for (int j = 0; j < dim; ++j)
            gradient[i][j] = uniform(generator);
    }

    const auto field = [&](const Vector& x)
    {
        Vector u(offset);
        gradient.umv(x, u);
        return u;
    };

    Vector directionalDerivative(0.0);
    gradient.umv(velocity, directionalDerivative);

    GridGeometry gridGeometry(gridView);
    auto fvGeometry = localView(gridGeometry);

    std::size_t numOverlappingScvfs = 0;
    double maxValueError = 0.0;
    double maxBalanceError = 0.0;
    double minMeanBalanceError = std::numeric_limits<double>::max();
    for (const auto& element : elements(gridView))
    {
        fvGeometry.bind(element);
        const auto dofValue = [&](const auto& localDof) { return field(ipData(fvGeometry, localDof).global()); };
        const auto firstComponent = [&](const auto& localDof) { return dofValue(localDof)[0]; };

        Vector balance(0.0), meanBalance(0.0);
        double bubbleVolume = 0.0;
        for (const auto& scvf : scvfs(fvGeometry))
        {
            if (!scvf.isOverlapping())
                continue;

            ++numOverlappingScvfs;
            const auto exact = field(scvf.center());
            for (const bool bubbleIsUpwind : {true, false})
            {
                const auto value = overlappingScvfUpwindValue(fvGeometry, scvf, bubbleIsUpwind, dofValue);
                maxValueError = std::max(maxValueError, (value - exact).two_norm());
                const auto scalarValue = overlappingScvfUpwindValue(fvGeometry, scvf, bubbleIsUpwind, firstComponent);
                maxValueError = std::max(maxValueError, std::abs(scalarValue - exact[0]));
            }

            const auto& bubbleScv = fvGeometry.scv(scvf.insideScvIdx());
            const auto& vertexScv = fvGeometry.scv(scvf.outsideScvIdx());
            bubbleVolume = bubbleScv.volume();

            const double volumeFlux = (velocity*scvf.unitOuterNormal())*scvf.area();
            balance.axpy(volumeFlux, overlappingScvfUpwindValue(fvGeometry, scvf, volumeFlux > 0.0, dofValue));

            auto mean = field(bubbleScv.dofPosition());
            mean += field(vertexScv.dofPosition());
            meanBalance.axpy(0.5*volumeFlux, mean);
        }

        auto exactBalance = directionalDerivative;
        exactBalance *= bubbleVolume;
        maxBalanceError = std::max(maxBalanceError, (balance - exactBalance).two_norm()/exactBalance.two_norm());
        minMeanBalanceError = std::min(minMeanBalanceError, (meanBalance - exactBalance).two_norm()/exactBalance.two_norm());
    }

    std::cout << name << ": " << numOverlappingScvfs << " overlapping faces, max value error " << maxValueError
              << ", max relative balance error " << maxBalanceError
              << ", min relative balance error with the mean of the two dof values " << minMeanBalanceError << std::endl;

    if (numOverlappingScvfs == 0)
        DUNE_THROW(Dune::Exception, name << ": no overlapping faces");
    if (maxValueError > 1e-10)
        DUNE_THROW(Dune::Exception, name << ": upwind value differs from the linear field at the face center by " << maxValueError);
    if (maxBalanceError > 1e-10)
        DUNE_THROW(Dune::Exception, name << ": advective balance over the overlapping scv has a relative error of " << maxBalanceError);
    if (meanOfDofValuesIsInexact && minMeanBalanceError < 0.1)
        DUNE_THROW(Dune::Exception, name << ": the balance check does not detect the error of the mean of the two dof values");
}

} // end namespace Dumux

int main(int argc, char* argv[])
{
    using namespace Dumux;
    initialize(argc, argv);

    std::mt19937 generator(42);

    {
        const auto grid = makePerturbedGrid<2>(true, 4, 0.15, generator);
        testOverlappingScvfUpwindValue(grid->leafGridView(), "triangles", true, generator);
    }
    {
        const auto grid = makePerturbedGrid<2>(false, 4, 0.15, generator);
        testOverlappingScvfUpwindValue(grid->leafGridView(), "quadrilaterals", false, generator);
    }
    {
        const auto grid = makePerturbedGrid<3>(true, 3, 0.15, generator);
        testOverlappingScvfUpwindValue(grid->leafGridView(), "tetrahedra", true, generator);
    }
    {
        const auto grid = makePerturbedGrid<3>(false, 3, 0.15, generator);
        testOverlappingScvfUpwindValue(grid->leafGridView(), "hexahedra", true, generator);
    }

    return 0;
}
