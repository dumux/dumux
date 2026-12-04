// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \brief Test the higher-order output of the VtkOutputModule (Vtk.AddHigherOrderOutput) and the
 *        restart from it with loadSolution for the hybrid PQ2 and PQ3 schemes
 *
 * The pressure of a one-phase model is set to a function of the dof positions, written by the
 * VtkOutputModule, read back from the higher-order output and compared on all dofs.
 */
#include <config.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <memory>
#include <string>
#include <tuple>

#include <dune/common/exceptions.hh>
#include <dune/grid/yaspgrid.hh>
#if HAVE_DUNE_ALUGRID
#include <dune/alugrid/grid.hh>
#endif

#include <dumux/common/initialize.hh>
#include <dumux/common/parameters.hh>
#include <dumux/common/properties.hh>
#include <dumux/common/problemwithspatialparams.hh>
#include <dumux/discretization/pq2.hh>
#include <dumux/discretization/pq3.hh>
#include <dumux/io/grid/gridmanager_yasp.hh>
#include <dumux/io/grid/gridmanager_alu.hh>
#include <dumux/io/loadsolution.hh>
#include <dumux/io/vtkoutputmodule.hh>
#include <dumux/material/components/constant.hh>
#include <dumux/material/fluidsystems/1pliquid.hh>
#include <dumux/porousmediumflow/1p/model.hh>
#include <dumux/porousmediumflow/spatialparams.hh>

namespace Dumux {

//! Constant porosity and permeability (spatial parameters of the hybrid schemes)
template<class GridGeometry, class Scalar>
class HigherOrderOutputTestSpatialParams
: public Experimental::PorousMediumFlowSpatialParams<GridGeometry, Scalar, HigherOrderOutputTestSpatialParams<GridGeometry, Scalar>>
{
    using ParentType = Experimental::PorousMediumFlowSpatialParams<GridGeometry, Scalar, HigherOrderOutputTestSpatialParams<GridGeometry, Scalar>>;

public:
    using PermeabilityType = Scalar;
    using ParentType::ParentType;

    template<class ElementDiscretization, class IpData, class ElementSolution>
    PermeabilityType permeability(const ElementDiscretization&, const IpData&, const ElementSolution&) const
    { return 1e-10; }

    template<class ElementDiscretization, class IpData, class ElementSolution>
    Scalar porosity(const ElementDiscretization&, const IpData&, const ElementSolution&) const
    { return 0.4; }
};

//! The problem only provides the pressure field that is written and read back
template<class TypeTag>
class HigherOrderOutputTestProblem : public Experimental::ProblemWithSpatialParams<TypeTag>
{
    using ParentType = Experimental::ProblemWithSpatialParams<TypeTag>;
    using GridGeometry = GetPropType<TypeTag, Properties::GridGeometry>;
    using PrimaryVariables = GetPropType<TypeTag, Properties::PrimaryVariables>;
    using GlobalPosition = typename GridGeometry::GridView::template Codim<0>::Geometry::GlobalCoordinate;

public:
    using ParentType::ParentType;

    //! A smooth function that is not in the polynomial space of PQ3
    PrimaryVariables pressureAtPos(const GlobalPosition& pos) const
    {
        PrimaryVariables values(1.0e5);
        for (int i = 0; i < GlobalPosition::dimension; ++i)
            values[0] += std::sin(1.3*pos[i] + 0.2*i) + 0.1*pos[i]*pos[i]*pos[i]*pos[i];
        return values;
    }
};

namespace Properties {

namespace TTag {
struct HigherOrderOutputTest { using InheritsFrom = std::tuple<OneP>; };
struct HigherOrderOutputTestPQ2 { using InheritsFrom = std::tuple<HigherOrderOutputTest, PQ2HybridModel>; };
struct HigherOrderOutputTestPQ3 { using InheritsFrom = std::tuple<HigherOrderOutputTest, PQ3HybridModel>; };
} // end namespace TTag

template<class TypeTag>
struct Grid<TypeTag, TTag::HigherOrderOutputTest> { using type = GRIDTYPE; };

template<class TypeTag>
struct Problem<TypeTag, TTag::HigherOrderOutputTest> { using type = HigherOrderOutputTestProblem<TypeTag>; };

template<class TypeTag>
struct SpatialParams<TypeTag, TTag::HigherOrderOutputTest>
{
    using type = HigherOrderOutputTestSpatialParams<GetPropType<TypeTag, Properties::GridGeometry>,
                                                    GetPropType<TypeTag, Properties::Scalar>>;
};

template<class TypeTag>
struct FluidSystem<TypeTag, TTag::HigherOrderOutputTest>
{
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using type = FluidSystems::OnePLiquid<Scalar, Components::Constant<1, Scalar>>;
};

} // end namespace Properties

//! The higher-order output file of the first time step written by the VtkOutputModule
template<class GridView>
std::string higherOrderFileName(const GridView& gridView, const std::string& name)
{
    const auto fileName = name + "_ho-00000";
    const auto extension = gridView.comm().size() > 1 ? ".pvtu" : ".vtu";
    if (std::filesystem::exists(fileName + extension))
        return fileName + extension;
    DUNE_THROW(Dune::IOError, "The higher-order output " << fileName << extension << " was not written");
}

template<class TypeTag, class GridView>
void writeAndLoad(const GridView& gridView, const std::string& name)
{
    using GridGeometry = GetPropType<TypeTag, Properties::GridGeometry>;
    auto gridGeometry = std::make_shared<GridGeometry>(gridView);

    using Problem = GetPropType<TypeTag, Properties::Problem>;
    auto problem = std::make_shared<Problem>(gridGeometry);

    using SolutionVector = GetPropType<TypeTag, Properties::SolutionVector>;
    SolutionVector x(gridGeometry->numDofs());
    auto fvGeometry = localView(*gridGeometry);
    for (const auto& element : elements(gridView))
    {
        fvGeometry.bindElement(element);
        for (const auto& localDof : localDofs(fvGeometry))
            x[localDof.dofIndex()] = problem->pressureAtPos(ipData(fvGeometry, localDof).global());
    }

    using GridVariables = GetPropType<TypeTag, Properties::GridVariables>;
    auto gridVariables = std::make_shared<GridVariables>(problem, gridGeometry);
    gridVariables->init(x);

    VtkOutputModule<GridVariables, SolutionVector> vtkWriter(*gridVariables, x, name);
    using IOFields = GetPropType<TypeTag, Properties::IOFields>;
    IOFields::initOutputModule(vtkWriter);
    vtkWriter.write(0.0);

    SolutionVector y(gridGeometry->numDofs());
    y = -1.0e10;
    using PrimaryVariables = GetPropType<TypeTag, Properties::PrimaryVariables>;
    using ModelTraits = GetPropType<TypeTag, Properties::ModelTraits>;
    using FluidSystem = GetPropType<TypeTag, Properties::FluidSystem>;
    const auto fileName = higherOrderFileName(gridView, name);
    loadSolution(y, fileName, createPVNameFunction<IOFields, PrimaryVariables, ModelTraits, FluidSystem>(), *gridGeometry);

    // compare all dofs of all elements, including those that are only received by communication
    double maxError = 0.0;
    for (const auto& element : elements(gridView))
    {
        fvGeometry.bindElement(element);
        for (const auto& localDof : localDofs(fvGeometry))
            maxError = std::max(maxError, std::abs(y[localDof.dofIndex()][0] - x[localDof.dofIndex()][0]));
    }

    maxError = gridView.comm().max(maxError);
    if (gridView.comm().rank() == 0)
        std::cout << "Loaded " << fileName << ": max. error " << maxError << std::endl;
    if (maxError > 1e-12*1.0e5)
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
        params["Vtk.AddHigherOrderOutput"] = "true";
        params["Component.LiquidDensity"] = "1000.0";
        params["Component.LiquidDynamicViscosity"] = "1e-3";
    });

    GridManager<Grid> gridManager;
    gridManager.init();
    const auto& gridView = gridManager.grid().leafGridView();

    // runs with different numbers of processes must not overwrite each other's files
    std::string suffix = GRIDNAME;
    if (gridView.comm().size() > 1)
        suffix += "_np" + std::to_string(gridView.comm().size());

    writeAndLoad<Properties::TTag::HigherOrderOutputTestPQ2>(gridView, "test_vtkoutputmodule_higherorder_pq2_" + suffix);
    writeAndLoad<Properties::TTag::HigherOrderOutputTestPQ3>(gridView, "test_vtkoutputmodule_higherorder_pq3_" + suffix);

    return 0;
}
