// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \brief Test writing and reading back (loadSolution) the solution of the CVFE schemes PQ1Bubble, PQ2 and PQ3
 *
 * The data is written in the same way as by the VtkOutputModule: PQ1Bubble on the grid vertices
 * and elements, PQ2 and PQ3 on the Lagrange grid of the higher-order output.
 */
#include <config.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <type_traits>
#include <vector>

#include <dune/common/exceptions.hh>
#include <dune/common/fvector.hh>
#include <dune/common/parallel/mpihelper.hh>
#include <dune/grid/common/partitionset.hh>
#include <dune/istl/bvector.hh>

#include <dumux/common/initialize.hh>
#include <dumux/common/parameters.hh>
#include <dumux/discretization/pq1bubble/fvgridgeometry.hh>
#include <dumux/discretization/pq2/fvgridgeometry.hh>
#include <dumux/discretization/pq3/fvgridgeometry.hh>
#include <dumux/io/grid/gridmanager_yasp.hh>
#include <dumux/io/grid/gridmanager_alu.hh>
#include <dumux/io/vtkoutputmodule.hh>
#include <dumux/io/cvfehigherorderoutput.hh>
#include <dumux/io/format.hh>
#include <dumux/io/loadsolution.hh>

namespace Dumux {

static constexpr int numPv = 2;
using SolutionVector = Dune::BlockVector<Dune::FieldVector<double, numPv>>;

std::string pvName(int pvIdx, int /*state*/ = 0)
{ return "pv" + std::to_string(pvIdx); }

// fill the solution from a function of the dof position such that values on
// shared dofs agree on all processes
template<class GridGeometry>
SolutionVector exactSolution(const GridGeometry& gridGeometry)
{
    SolutionVector x(gridGeometry.numDofs());
    x = 0.0;

    auto fvGeometry = localView(gridGeometry);
    for (const auto& element : elements(gridGeometry.gridView()))
    {
        fvGeometry.bindElement(element);
        for (const auto& localDof : localDofs(fvGeometry))
        {
            const auto pos = ipData(fvGeometry, localDof).global();
            x[localDof.dofIndex()][0] = std::sin(1.3*pos[0]) + pos[1]*pos[1] + 0.1*pos[pos.size()-1];
            x[localDof.dofIndex()][1] = std::exp(pos[0]*pos[1]) - 0.3*pos[pos.size()-1];
        }
    }

    return x;
}

std::vector<std::vector<double>> components(const SolutionVector& x)
{
    std::vector<std::vector<double>> result(numPv, std::vector<double>(x.size()));
    for (std::size_t i = 0; i < x.size(); ++i)
        for (int pvIdx = 0; pvIdx < numPv; ++pvIdx)
            result[pvIdx][i] = x[i][pvIdx];
    return result;
}

// write like the VtkOutputModule does for PQ1Bubble: vertex dofs as point data, element dofs as cell data
template<class GridGeometry>
std::string writeVertexAndCellData(const GridGeometry& gridGeometry, const SolutionVector& x, const std::string& name)
{
    constexpr int dim = GridGeometry::GridView::dimension;
    const auto data = components(x);

    VtkOutputModuleBase<GridGeometry> vtkWriter(gridGeometry, name);
    using Field = typename VtkOutputModuleBase<GridGeometry>::Field;
    for (int pvIdx = 0; pvIdx < numPv; ++pvIdx)
    {
        vtkWriter.addField(Field(gridGeometry.gridView(), gridGeometry.dofMapper(), data[pvIdx], pvName(pvIdx),
                                 /*numComp*/1, /*codim*/dim, Dune::VTK::conforming, Vtk::Precision::float64));
        vtkWriter.addField(Field(gridGeometry.gridView(), gridGeometry.dofMapper(), data[pvIdx], pvName(pvIdx),
                                 /*numComp*/1, /*codim*/0, Dune::VTK::conforming, Vtk::Precision::float64));
    }
    vtkWriter.write(0.0);

    const auto& comm = gridGeometry.gridView().comm();
    if (comm.size() > 1)
        return Fmt::format("s{:04}-{}-00000.pvtu", comm.size(), name);
    return name + "-00000.vtu";
}

// write like the VtkOutputModule does for PQ2/PQ3 with higher-order output
template<class GridGeometry>
std::string writeHigherOrderData(const GridGeometry& gridGeometry, const SolutionVector& x, const std::string& name)
{
    const auto data = components(x);
    IO::CVFEHigherOrderGridWriter<GridGeometry> writer{IO::Format::vtu, gridGeometry.gridView()};
    for (int pvIdx = 0; pvIdx < numPv; ++pvIdx)
        writer.setPointField(pvName(pvIdx), data[pvIdx]);
    return writer.write(name);
}

template<class GridGeometry>
void checkLoadedSolution(const GridGeometry& gridGeometry, const std::string& fileName)
{
    const auto x = exactSolution(gridGeometry);
    SolutionVector y(gridGeometry.numDofs());
    y = -1.0e10;
    loadSolution(y, fileName, [](int pvIdx, int state) { return pvName(pvIdx, state); }, gridGeometry);

    // compare all dofs of all elements, including those that are only received by communication
    double maxError = 0.0;
    auto fvGeometry = localView(gridGeometry);
    for (const auto& element : elements(gridGeometry.gridView()))
    {
        fvGeometry.bindElement(element);
        for (const auto& localDof : localDofs(fvGeometry))
            for (int pvIdx = 0; pvIdx < numPv; ++pvIdx)
                maxError = std::max(maxError, std::abs(y[localDof.dofIndex()][pvIdx] - x[localDof.dofIndex()][pvIdx]));
    }

    maxError = gridGeometry.gridView().comm().max(maxError);
    if (gridGeometry.gridView().comm().rank() == 0)
        std::cout << "Loaded " << fileName << ": max. error " << maxError << std::endl;
    if (maxError > 1e-12)
        DUNE_THROW(Dune::Exception, "Loaded solution from " << fileName << " differs from the written one (max. error " << maxError << ")");
}

} // end namespace Dumux

int main(int argc, char** argv)
{
    using namespace Dumux;
    initialize(argc, argv);

    using Grid = GRIDTYPE;
    static constexpr int dim = Grid::dimension;
    Parameters::init([](Dune::ParameterTree& params) {
        params["Grid.UpperRight"] = dim == 2 ? "1.0 1.0" : "1.0 1.0 1.0";
        params["Grid.Cells"] = dim == 2 ? "4 5" : "2 2 3";
        params["Vtk.Precision"] = "Float64";
    });

    GridManager<Grid> gridManager;
    gridManager.init();
    const auto& gridView = gridManager.grid().leafGridView();
    using GridView = std::decay_t<decltype(gridView)>;

    // runs with different numbers of processes must not overwrite each other's files
    std::string suffix = GRIDNAME;
    if (gridView.comm().size() > 1)
        suffix += "_np" + std::to_string(gridView.comm().size());

    {
        PQ1BubbleFVGridGeometry<double, GridView> gridGeometry(gridView);
        const auto fileName = writeVertexAndCellData(gridGeometry, exactSolution(gridGeometry), "test_loadsolution_pq1bubble_" + suffix);
        checkLoadedSolution(gridGeometry, fileName);
    }
    {
        PQ2FVGridGeometry<double, GridView> gridGeometry(gridView);
        const auto fileName = writeHigherOrderData(gridGeometry, exactSolution(gridGeometry), "test_loadsolution_pq2_" + suffix);
        checkLoadedSolution(gridGeometry, fileName);
    }
    {
        PQ3FVGridGeometry<double, GridView> gridGeometry(gridView);
        const auto fileName = writeHigherOrderData(gridGeometry, exactSolution(gridGeometry), "test_loadsolution_pq3_" + suffix);
        checkLoadedSolution(gridGeometry, fileName);
    }

    return 0;
}
