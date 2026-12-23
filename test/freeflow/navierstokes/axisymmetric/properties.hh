// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \ingroup NavierStokesTests
 * \brief Properties of the axisymmetric Stokes flow with known pressure in a cylinder that contains the rotation axis
 */
#ifndef DUMUX_TEST_FREEFLOW_NAVIERSTOKES_AXISYMMETRIC_PROPERTIES_HH
#define DUMUX_TEST_FREEFLOW_NAVIERSTOKES_AXISYMMETRIC_PROPERTIES_HH

#include <dune/grid/yaspgrid.hh>

#include <dumux/freeflow/navierstokes/momentum/cvfe/model.hh>
#include <dumux/freeflow/navierstokes/momentum/problem.hh>

#include <dumux/discretization/extrusion.hh>
#include <dumux/discretization/pq1bubble.hh>
#include <dumux/discretization/pq2.hh>

#include <dumux/material/fluidsystems/1pliquid.hh>
#include <dumux/material/components/constant.hh>

#include "problem.hh"

namespace Dumux::Properties {

// Create new type tags
namespace TTag {
struct AxisymmetricStokes { };
struct AxisymmetricStokesPQ1Bubble { using InheritsFrom = std::tuple<AxisymmetricStokes, NavierStokesMomentumCVFE, PQ1BubbleModel>; };
struct AxisymmetricStokesPQ1BubbleHybrid { using InheritsFrom = std::tuple<AxisymmetricStokes, NavierStokesMomentumCVFE, PQ1BubbleHybridModel>; };
struct AxisymmetricStokesPQ2Hybrid { using InheritsFrom = std::tuple<AxisymmetricStokes, NavierStokesMomentumCVFE, PQ2HybridModel>; };
struct AxisymmetricStokesPQ2FE { using InheritsFrom = std::tuple<AxisymmetricStokes, NavierStokesMomentumFE, PQ2FEModel>; };
} // end namespace TTag

// the fluid system
template<class TypeTag>
struct FluidSystem<TypeTag, TTag::AxisymmetricStokes>
{
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using type = FluidSystems::OnePLiquid<Scalar, Dumux::Components::Constant<1, Scalar> >;
};

// Set the grid type
template<class TypeTag>
struct Grid<TypeTag, TTag::AxisymmetricStokes>
{ using type = Dune::YaspGrid<2>; };

// Set the problem property
template<class TypeTag>
struct Problem<TypeTag, TTag::AxisymmetricStokes>
{ using type = AxisymmetricStokesTestProblem<TypeTag, Dumux::CVFENavierStokesMomentumProblem<TypeTag>>; };

//! Assemble with the variables per local dof
template<class TypeTag>
struct Transition::UseVariables<TypeTag, TTag::AxisymmetricStokesPQ1Bubble> { static constexpr bool value = true; };

template<class TypeTag>
struct EnableGridGeometryCache<TypeTag, TTag::AxisymmetricStokes> { static constexpr bool value = true; };
template<class TypeTag>
struct EnableGridFluxVariablesCache<TypeTag, TTag::AxisymmetricStokes> { static constexpr bool value = true; };
template<class TypeTag>
struct EnableGridVolumeVariablesCache<TypeTag, TTag::AxisymmetricStokes> { static constexpr bool value = true; };

//! Rotation of the grid about the x-axis
template<class BaseTraits>
struct AxisymmetricStokesGridGeometryTraits : public BaseTraits
{ using Extrusion = RotationalExtrusion<1>; };

template<class TypeTag>
struct GridGeometry<TypeTag, TTag::AxisymmetricStokesPQ1Bubble>
{
private:
    static constexpr bool enableCache = getPropValue<TypeTag, Properties::EnableGridGeometryCache>();
    using GridView = typename GetPropType<TypeTag, Properties::Grid>::LeafGridView;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using Traits = AxisymmetricStokesGridGeometryTraits<PQ1BubbleDefaultGridGeometryTraits<GridView>>;
public:
    using type = PQ1BubbleFVGridGeometry<Scalar, GridView, enableCache, Traits>;
};

template<class TypeTag>
struct GridGeometry<TypeTag, TTag::AxisymmetricStokesPQ1BubbleHybrid>
{
private:
    static constexpr bool enableCache = getPropValue<TypeTag, Properties::EnableGridGeometryCache>();
    using GridView = typename GetPropType<TypeTag, Properties::Grid>::LeafGridView;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using MapperTraits = PQ1BubbleMapperTraits<GridView, /*numCubeBubbles=*/2>;
    using Traits = AxisymmetricStokesGridGeometryTraits<
        HybridPQ1BubbleCVFEGridGeometryTraits<PQ1BubbleDefaultGridGeometryTraits<GridView, MapperTraits>>
    >;
public:
    using type = PQ1BubbleFVGridGeometry<Scalar, GridView, enableCache, Traits>;
};

template<class TypeTag>
struct GridGeometry<TypeTag, TTag::AxisymmetricStokesPQ2Hybrid>
{
private:
    static constexpr bool enableCache = getPropValue<TypeTag, Properties::EnableGridGeometryCache>();
    using GridView = typename GetPropType<TypeTag, Properties::Grid>::LeafGridView;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using Traits = AxisymmetricStokesGridGeometryTraits<PQ2DefaultGridGeometryTraits<GridView>>;
public:
    using type = PQ2FVGridGeometry<Scalar, GridView, enableCache, Traits>;
};

template<class TypeTag>
struct GridGeometry<TypeTag, TTag::AxisymmetricStokesPQ2FE>
{
private:
    static constexpr bool enableCache = getPropValue<TypeTag, Properties::EnableGridGeometryCache>();
    using GridView = typename GetPropType<TypeTag, Properties::Grid>::LeafGridView;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using Traits = AxisymmetricStokesGridGeometryTraits<Experimental::PQ2FEDefaultGridDiscretizationTraits<GridView, Scalar>>;
public:
    using type = Experimental::PQ2FEGridDiscretization<Scalar, GridView, enableCache, Traits>;
};

} // end namespace Dumux::Properties

#endif
