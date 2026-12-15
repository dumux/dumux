// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \ingroup Discretization
 * \brief Test that the face quadrature rules of the CVFE schemes close the control volumes and elements of a distorted
 *        hexahedral grid
 *
 * The faces of distorted hexahedra are not planar. A face quadrature rule reproduces a constant flux only if the
 * weighted normals of each closed control volume (and each element for the intersection rules) sum to zero, which
 * requires the normal at each quadrature point. A constant source is balanced by the fluxes of a linear field only if
 * the volume of each control volume is the volume enclosed by its faces.
 */
#include <config.h>

#include <array>
#include <cmath>
#include <iostream>
#include <memory>
#include <random>
#include <string>
#include <vector>

#include <dune/common/exceptions.hh>
#include <dune/common/fvector.hh>
#include <dune/grid/uggrid.hh>
#include <dune/grid/utility/structuredgridfactory.hh>

#include <dumux/common/initialize.hh>
#include <dumux/discretization/box/fvgridgeometry.hh>
#include <dumux/discretization/pq1bubble/fvgridgeometry.hh>
#include <dumux/discretization/pq2/fvgridgeometry.hh>
#include <dumux/discretization/pq3/fvgridgeometry.hh>
#include <dumux/discretization/cvfe/quadraturerules.hh>

namespace Dumux::Test {

using Grid = Dune::UGGrid<3>;
using GridView = Grid::LeafGridView;
using GlobalPosition = Dune::FieldVector<double, 3>;

constexpr int numCells = 3;
constexpr double cellSize = 1.0/numCells;
constexpr double tolerance = 1e-13*cellSize*cellSize;

//! A unit cube of hexahedra whose interior vertices are moved randomly by up to a fifth of the cell size
std::unique_ptr<Grid> makeDistortedGrid()
{
    auto grid = Dune::StructuredGridFactory<Grid>::createCubeGrid(GlobalPosition(0.0), GlobalPosition(1.0),
                                                                    std::array<unsigned int, 3>{numCells, numCells, numCells});
    std::mt19937 generator(42);
    std::uniform_real_distribution<double> shift(-0.2*cellSize, 0.2*cellSize);
    for (const auto& vertex : vertices(grid->leafGridView()))
    {
        auto position = vertex.geometry().corner(0);
        bool interior = true;
        for (int i = 0; i < 3; ++i)
            interior = interior && position[i] > 1e-8 && position[i] < 1.0 - 1e-8;
        if (!interior)
            continue;
        for (int i = 0; i < 3; ++i)
            position[i] += shift(generator);
        grid->setPosition(vertex, position);
    }
    return grid;
}

bool isInterior(const GlobalPosition& position)
{
    for (int i = 0; i < 3; ++i)
        if (position[i] < 1e-8 || position[i] > 1.0 - 1e-8)
            return false;
    return true;
}

//! The largest sum of the weighted normals of the scvf rule over the faces of an interior control volume
template<class GridGeometry>
double maxControlVolumeDefect(const GridGeometry& gridGeometry)
{
    std::vector<GlobalPosition> sums(gridGeometry.numDofs(), GlobalPosition(0.0));
    std::vector<bool> interior(gridGeometry.numDofs(), true);
    auto fvGeometry = localView(gridGeometry);
    for (const auto& element : elements(gridGeometry.gridView()))
    {
        fvGeometry.bind(element);
        for (const auto& scv : scvs(fvGeometry))
            if (!isInterior(scv.dofPosition()))
                interior[scv.dofIndex()] = false;

        for (const auto& scvf : scvfs(fvGeometry))
        {
            if (scvf.boundary())
                continue;

            GlobalPosition vectorArea(0.0);
            for (const auto& qpData : CVFE::quadratureRule(fvGeometry, scvf))
                vectorArea.axpy(qpData.weight(), qpData.ipData().unitOuterNormal());
            sums[fvGeometry.scv(scvf.insideScvIdx()).dofIndex()] += vectorArea;
            sums[fvGeometry.scv(scvf.outsideScvIdx()).dofIndex()] -= vectorArea;
        }
    }

    double defect = 0.0;
    for (std::size_t dofIdx = 0; dofIdx < sums.size(); ++dofIdx)
        if (interior[dofIdx])
            defect = std::max(defect, sums[dofIdx].two_norm());
    return defect;
}

/*!
 * \brief The largest difference between the volume of an interior control volume and the volume enclosed by its faces
 *
 * By the divergence theorem, the enclosed volume is a third of the integral of the position times the normal over the
 * faces. The Dune rule of order two integrates it exactly on bilinear faces.
 */
template<class GridGeometry>
double maxControlVolumeVolumeDefect(const GridGeometry& gridGeometry)
{
    std::vector<double> volumes(gridGeometry.numDofs(), 0.0);
    std::vector<double> enclosedVolumes(gridGeometry.numDofs(), 0.0);
    std::vector<bool> interior(gridGeometry.numDofs(), true);
    auto fvGeometry = localView(gridGeometry);
    for (const auto& element : elements(gridGeometry.gridView()))
    {
        fvGeometry.bind(element);
        for (const auto& scv : scvs(fvGeometry))
        {
            if (!isInterior(scv.dofPosition()))
                interior[scv.dofIndex()] = false;
            volumes[scv.dofIndex()] += scv.volume();
        }

        for (const auto& scvf : scvfs(fvGeometry))
        {
            if (scvf.boundary())
                continue;

            double enclosedVolume = 0.0;
            for (const auto& qpData : CVFE::quadratureRule(fvGeometry, scvf, QuadratureRules::DuneQuadrature<2>{}))
                enclosedVolume += qpData.weight()*(qpData.ipData().global()*qpData.ipData().unitOuterNormal())/3.0;
            enclosedVolumes[fvGeometry.scv(scvf.insideScvIdx()).dofIndex()] += enclosedVolume;
            enclosedVolumes[fvGeometry.scv(scvf.outsideScvIdx()).dofIndex()] -= enclosedVolume;
        }
    }

    double defect = 0.0;
    for (std::size_t dofIdx = 0; dofIdx < volumes.size(); ++dofIdx)
        if (interior[dofIdx])
            defect = std::max(defect, std::abs(volumes[dofIdx] - enclosedVolumes[dofIdx]));
    return defect;
}

//! The largest sum of the weighted normals of an intersection rule over the faces of an element
template<class GridGeometry, class Rule>
double maxElementDefect(const GridGeometry& gridGeometry, Rule rule)
{
    double defect = 0.0;
    auto fvGeometry = localView(gridGeometry);
    for (const auto& element : elements(gridGeometry.gridView()))
    {
        fvGeometry.bind(element);
        GlobalPosition sum(0.0);
        for (const auto& intersection : intersections(gridGeometry.gridView(), element))
            for (const auto& qpData : CVFE::quadratureRule(fvGeometry, intersection, rule))
                sum.axpy(qpData.weight(), qpData.ipData().unitOuterNormal());
        defect = std::max(defect, sum.two_norm());
    }
    return defect;
}

int check(const std::string& name, double defect)
{
    const bool passed = defect < tolerance;
    std::cout << name << ": largest defect " << defect << (passed ? " (passed)" : " (FAILED)") << std::endl;
    return passed ? 0 : 1;
}

} // end namespace Dumux::Test

int main(int argc, char** argv)
{
    using namespace Dumux;
    using namespace Dumux::Test;
    initialize(argc, argv);

    const auto grid = makeDistortedGrid();
    const auto gridView = grid->leafGridView();

    using HybridPQ1BubbleTraits = HybridPQ1BubbleCVFEGridGeometryTraits<PQ1BubbleDefaultGridGeometryTraits<GridView>>;
    const auto box = std::make_shared<BoxFVGridGeometry<double, GridView>>(gridView);
    const auto pq1Bubble = std::make_shared<PQ1BubbleFVGridGeometry<double, GridView, true, HybridPQ1BubbleTraits>>(gridView);
    const auto pq2 = std::make_shared<PQ2FVGridGeometry<double, GridView>>(gridView);
    const auto pq3 = std::make_shared<PQ3FVGridGeometry<double, GridView>>(gridView);

    int failures = 0;
    failures += check("box control volumes", maxControlVolumeDefect(*box));
    failures += check("hybrid pq1bubble control volumes", maxControlVolumeDefect(*pq1Bubble));
    failures += check("pq2 control volumes", maxControlVolumeDefect(*pq2));
    failures += check("pq3 control volumes", maxControlVolumeDefect(*pq3));
    failures += check("box control volume volumes", maxControlVolumeVolumeDefect(*box));
    failures += check("hybrid pq1bubble control volume volumes", maxControlVolumeVolumeDefect(*pq1Bubble));
    failures += check("pq2 control volume volumes", maxControlVolumeVolumeDefect(*pq2));
    failures += check("pq3 control volume volumes", maxControlVolumeVolumeDefect(*pq3));
    failures += check("elements, intersection Dune rule", maxElementDefect(*pq2, QuadratureRules::DuneQuadrature<4>{}));
    failures += check("elements, intersection midpoint rule", maxElementDefect(*pq2, QuadratureRules::MidpointQuadrature{}));

    if (failures > 0)
        DUNE_THROW(Dune::Exception, failures << " face quadrature rules do not close the control volumes or elements");
    return 0;
}
