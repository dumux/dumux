// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \brief The root-soil coupling terms on distributed grids equal the sequential ones
 *
 * Every rank sets up the soil and root problems on the whole grids with a sequential communicator as the
 * reference, and on distributed grids: the soil partition of the YaspGrid, the roots distributed by the soil
 * partition or by a recursive coordinate bisection (parameter Root.Partition). For two pressure fields, the
 * coupling source of every owned soil cell and root element has to equal the reference at the same position,
 * the sources of soil and roots have to cancel (water balance), and the uptake of every plant has to equal the
 * reference. The plants are told apart by the x-coordinate of the root elements (parameter Test.PlantSplitX).
 */
#include <config.h>

#include <array>
#include <bitset>
#include <cmath>
#include <iostream>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include <dune/common/parallel/mpihelper.hh>
#include <dune/foamgrid/parallel/partition.hh>

#include <dumux/common/initialize.hh>
#include <dumux/common/parameters.hh>
#include <dumux/common/properties.hh>
#include <dumux/io/grid/gridmanager_foam.hh>
#include <dumux/multidomain/embedded/lowdimpartition.hh>
#include <dumux/multidomain/traits.hh>

#include "couplingreconstruction.hh"
#include "properties.hh"

namespace Dumux {

using BulkTypeTag = Properties::TTag::BULKTYPETAG;
using LowDimTypeTag = Properties::TTag::LOWDIMTYPETAG;
using BulkGrid = GetPropType<BulkTypeTag, Properties::Grid>;
using LowDimGrid = GetPropType<LowDimTypeTag, Properties::Grid>;

//! a position rounded so that it identifies an element in the sequential and the distributed grids
using Key = std::array<long long, 3>;

template<class Position>
Key key(const Position& x)
{ return {std::llround(x[0]*1e9), std::llround(x[1]*1e9), std::llround(x[2]*1e9)}; }

//! The coupling sources of the owned soil cells and root elements for one pressure field
struct Sources
{
    std::array<std::map<Key, double>, 2> values;
    std::array<double, 2> total = {0.0, 0.0};
    std::array<double, 2> magnitude = {0.0, 0.0};
    std::array<double, 2> plantUptake = {0.0, 0.0};
};

std::unique_ptr<BulkGrid> makeSoilGrid(Dune::MPIHelper::MPICommunicator mpiComm)
{
    using Position = typename BulkGrid::template Codim<0>::Geometry::GlobalCoordinate;
    const auto lowerLeft = getParam<Position>("Soil.Grid.LowerLeft");
    const auto upperRight = getParam<Position>("Soil.Grid.UpperRight");
    const auto cells = getParam<std::array<int, 3>>("Soil.Grid.Cells");
    const auto overlap = getParam<int>("Soil.Grid.Overlap", 1);
    const Dune::Communication<Dune::MPIHelper::MPICommunicator> comm(mpiComm);
    return std::make_unique<BulkGrid>(lowerLeft, upperRight, cells, std::bitset<3>(), overlap, comm);
}

/*!
 * \brief The coupling sources for two pressure fields
 * \note Collective over the communication of the soil grid view.
 */
template<class BulkGridView, class LowDimGridView, class GridData>
std::vector<Sources> computeSources(const BulkGridView& bulkGridView, const LowDimGridView& lowDimGridView,
                                    std::shared_ptr<GridData> gridData)
{
    using Traits = MultiDomainTraits<BulkTypeTag, LowDimTypeTag>;
    constexpr auto bulkIdx = Traits::template SubDomain<0>::Index();
    constexpr auto lowDimIdx = Traits::template SubDomain<1>::Index();

    using BulkGridGeometry = GetPropType<BulkTypeTag, Properties::GridGeometry>;
    using LowDimGridGeometry = GetPropType<LowDimTypeTag, Properties::GridGeometry>;
    auto bulkGridGeometry = std::make_shared<BulkGridGeometry>(bulkGridView);
    auto lowDimGridGeometry = std::make_shared<LowDimGridGeometry>(lowDimGridView);

    using CouplingManager = GetPropType<BulkTypeTag, Properties::CouplingManager>;
    auto couplingManager = std::make_shared<CouplingManager>(bulkGridGeometry, lowDimGridGeometry);

    using BulkProblem = GetPropType<BulkTypeTag, Properties::Problem>;
    auto bulkProblem = std::make_shared<BulkProblem>(bulkGridGeometry, couplingManager);
    using LowDimSpatialParams = GetPropType<LowDimTypeTag, Properties::SpatialParams>;
    auto lowDimSpatialParams = std::make_shared<LowDimSpatialParams>(lowDimGridGeometry, gridData);
    using LowDimProblem = GetPropType<LowDimTypeTag, Properties::Problem>;
    using Position = typename BulkGrid::template Codim<0>::Geometry::GlobalCoordinate;
    const auto domainSize = getParam<Position>("Soil.Grid.UpperRight") - getParam<Position>("Soil.Grid.LowerLeft");
    auto lowDimProblem = std::make_shared<LowDimProblem>(lowDimGridGeometry, lowDimSpatialParams, couplingManager, domainSize);

    typename Traits::SolutionVector sol;
    sol[bulkIdx].resize(bulkGridGeometry->numDofs());
    sol[lowDimIdx].resize(lowDimGridGeometry->numDofs());
    const auto setSolution = [&](int state)
    {
        bulkProblem->applyInitialSolution(sol[bulkIdx]);
        lowDimProblem->applyInitialSolution(sol[lowDimIdx]);
        if (state == 0)
            return;

        for (const auto& element : elements(bulkGridView))
        {
            const auto x = element.geometry().center();
            sol[bulkIdx][bulkGridGeometry->elementMapper().index(element)][0] -= 4.0e4*(1.0 + std::sin(40.0*x[0] + 70.0*x[1] - 30.0*x[2]));
        }
        for (const auto& element : elements(lowDimGridView))
        {
            const auto x = element.geometry().center();
            sol[lowDimIdx][lowDimGridGeometry->elementMapper().index(element)][0] -= 3.0e5*(1.0 + 2.0*x[2]);
        }
    };
    setSolution(0);

    using Reconstruction = typename CouplingManager::Reconstruction;
    auto reconstruction = std::make_shared<Reconstruction>();
    reconstruction->enableCache();
    couplingManager->init(bulkProblem, lowDimProblem, reconstruction, sol);
    bulkProblem->computePointSourceMap();
    lowDimProblem->computePointSourceMap();

    using BulkGridVariables = GetPropType<BulkTypeTag, Properties::GridVariables>;
    using LowDimGridVariables = GetPropType<LowDimTypeTag, Properties::GridVariables>;
    auto bulkGridVariables = std::make_shared<BulkGridVariables>(bulkProblem, bulkGridGeometry);
    auto lowDimGridVariables = std::make_shared<LowDimGridVariables>(lowDimProblem, lowDimGridGeometry);
    bulkGridVariables->init(sol[bulkIdx]);
    lowDimGridVariables->init(sol[lowDimIdx]);

    const auto& comm = bulkGridView.comm();
    const auto plantSplitX = getParam<double>("Test.PlantSplitX", 1e100);
    std::vector<Sources> result;
    for (int state = 0; state < 2; ++state)
    {
        if (state > 0)
        {
            setSolution(state);
            couplingManager->updateSolution(sol);
            bulkGridVariables->update(sol[bulkIdx]);
            lowDimGridVariables->update(sol[lowDimIdx]);
        }

        auto& sources = result.emplace_back();
        const auto collect = [&](auto domainIdx, const auto& problem, const auto& gridGeometry, const auto& gridVariables,
                                 const auto& x, auto&& elementSource)
        {
            auto fvGeometry = localView(gridGeometry);
            auto elemVolVars = localView(gridVariables.curGridVolVars());
            for (const auto& element : elements(gridGeometry.gridView(), Dune::Partitions::interior))
            {
                fvGeometry.bindElement(element);
                elemVolVars.bindElement(element, fvGeometry, x);
                double source = 0.0;
                for (const auto& scv : scvs(fvGeometry))
                    source += elementSource(problem, element, fvGeometry, elemVolVars, scv)[0]
                              *scv.volume()*elemVolVars[scv].extrusionFactor();

                const auto center = element.geometry().center();
                sources.values[domainIdx][key(center)] = source;
                sources.total[domainIdx] += source;
                sources.magnitude[domainIdx] += std::abs(source);
                if (domainIdx == lowDimIdx)
                    sources.plantUptake[center[0] < plantSplitX ? 0 : 1] += source;
            }
        };
        collect(bulkIdx, *bulkProblem, *bulkGridGeometry, *bulkGridVariables, sol[bulkIdx],
                [](const auto& p, const auto& e, const auto& fvg, const auto& evv, const auto& scv){ return p.source(e, fvg, evv, scv); });
        collect(lowDimIdx, *lowDimProblem, *lowDimGridGeometry, *lowDimGridVariables, sol[lowDimIdx],
                [](const auto& p, const auto& e, const auto& fvg, const auto& evv, const auto& scv){ return p.scvPointSources(e, fvg, evv, scv); });

        for (int domain = 0; domain < 2; ++domain)
        {
            sources.total[domain] = comm.sum(sources.total[domain]);
            sources.magnitude[domain] = comm.sum(sources.magnitude[domain]);
        }
        for (auto& uptake : sources.plantUptake)
            uptake = comm.sum(uptake);
    }

    return result;
}

} // end namespace Dumux

int main(int argc, char** argv)
{
    using namespace Dumux;

    initialize(argc, argv);
    const auto& mpiHelper = Dune::MPIHelper::instance();
    Parameters::init(argc, argv);
    const Dune::Communication<Dune::MPIHelper::MPICommunicator> comm(mpiHelper.getCommunicator());
    const auto refinement = getParam<int>("Test.RootRefinement", 0);

    // the reference on the whole grids with a sequential communicator
    const auto fullSoilGrid = makeSoilGrid(mpiHelper.getLocalCommunicator());
    GridManager<LowDimGrid> fullRootGridManager;
    fullRootGridManager.init("Root");
    fullRootGridManager.grid().globalRefine(refinement);
    const auto reference = computeSources(fullSoilGrid->leafGridView(), fullRootGridManager.grid().leafGridView(),
                                          fullRootGridManager.getGridData());

    // the distributed grids, the root parameters of the grid file are migrated by the grid manager
    const auto soilGrid = makeSoilGrid(mpiHelper.getCommunicator());
    const auto soilGridView = soilGrid->leafGridView();
    GridManager<LowDimGrid> rootGridManager;
    rootGridManager.init("Root");
    auto& rootGrid = rootGridManager.grid();
    rootGrid.setCommunicator(soilGridView.comm());
    const auto owners = getParam<std::string>("Root.Partition") == "Soil"
        ? lowDimPartition(soilGridView, rootGrid.leafGridView())
        : Dune::FoamGridParallel::recursiveCoordinateBisection(rootGrid.leafGridView(), comm.size());
    rootGrid.setPartition(owners, getParamFromGroup<int>("Root", "Grid.Overlap", 1));
    rootGridManager.loadBalance();
    rootGrid.globalRefine(refinement);
    const auto distributed = computeSources(soilGridView, rootGrid.leafGridView(), rootGridManager.getGridData());

    int failures = 0;
    const auto fail = [&](const std::string& message){ std::cerr << "rank " << comm.rank() << ": " << message << std::endl; ++failures; };

    static constexpr double tolerance = 1e-12;
    const std::array<std::string, 2> domainNames{"soil", "root"};
    for (std::size_t state = 0; state < reference.size(); ++state)
    {
        const auto& ref = reference[state];
        const auto& dist = distributed[state];
        const auto prefix = "state " + std::to_string(state) + ": ";

        for (const auto* s : {&ref, &dist})
        {
            const auto imbalance = std::abs(s->total[0] + s->total[1]);
            const auto scale = s->magnitude[0] + s->magnitude[1];
            if (!(imbalance <= tolerance*scale))
                fail(prefix + (s == &ref ? "sequential" : "distributed") + ": soil and root sources do not cancel, imbalance "
                     + std::to_string(imbalance/scale));
        }

        for (int domain = 0; domain < 2; ++domain)
        {
            double maxRef = 0.0;
            for (const auto& [k, value] : ref.values[domain])
                maxRef = std::max(maxRef, std::abs(value));
            if (maxRef == 0.0)
                fail(prefix + domainNames[domain] + ": no coupling sources in the reference");

            double maxDiff = 0.0;
            for (const auto& [k, value] : dist.values[domain])
            {
                const auto it = ref.values[domain].find(k);
                if (it == ref.values[domain].end())
                {
                    fail(prefix + domainNames[domain] + ": an owned element is not in the reference");
                    continue;
                }
                if (!std::isfinite(value))
                    fail(prefix + domainNames[domain] + ": a coupling source is not finite");
                maxDiff = std::max(maxDiff, std::abs(value - it->second));
            }

            const auto numOwned = comm.sum(dist.values[domain].size());
            if (numOwned != ref.values[domain].size())
                fail(prefix + domainNames[domain] + ": " + std::to_string(numOwned) + " owned elements instead of "
                     + std::to_string(ref.values[domain].size()));

            const auto relDiff = comm.max(maxDiff)/maxRef;
            if (comm.rank() == 0)
                std::cout << prefix << domainNames[domain] << ": max |distributed - sequential| / max |sequential| = " << relDiff << std::endl;
            if (relDiff > tolerance)
                fail(prefix + domainNames[domain] + ": sources differ from the sequential ones by " + std::to_string(relDiff));
        }

        for (int plant = 0; plant < 2; ++plant)
        {
            const auto diff = std::abs(dist.plantUptake[plant] - ref.plantUptake[plant]);
            if (comm.rank() == 0)
                std::cout << prefix << "uptake of plant " << plant << ": " << dist.plantUptake[plant]
                          << " (sequential " << ref.plantUptake[plant] << ")" << std::endl;
            if (!(diff <= tolerance*std::abs(ref.magnitude[1])))
                fail(prefix + "uptake of plant " + std::to_string(plant) + " differs from the sequential one by " + std::to_string(diff));
        }
        if (getParam<int>("Test.NumPlants", 1) == 2 && (ref.plantUptake[0] == 0.0 || ref.plantUptake[1] == 0.0))
            fail(prefix + "a plant without uptake in the reference");
    }

    failures = comm.sum(failures);
    if (comm.rank() == 0)
        std::cout << (failures == 0 ? "PASSED" : "FAILED") << " on " << comm.size() << " processes" << std::endl;

    return failures == 0 ? 0 : 1;
}
