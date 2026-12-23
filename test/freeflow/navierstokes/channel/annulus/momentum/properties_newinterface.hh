// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \brief Properties of the flow between two coaxial cylinders with known pressure (assembly with local degrees of freedom)
 */
#ifndef DUMUX_TEST_FREEFLOW_NAVIERSTOKES_ANNULUS_MOMENTUM_PROPERTIES_NEWINTERFACE_HH
#define DUMUX_TEST_FREEFLOW_NAVIERSTOKES_ANNULUS_MOMENTUM_PROPERTIES_NEWINTERFACE_HH

#include <dune/grid/yaspgrid.hh>

#include <dumux/freeflow/navierstokes/momentum/cvfe/model.hh>
#include <dumux/freeflow/navierstokes/momentum/problem.hh>

#include <dumux/discretization/extrusion.hh>
#include <dumux/discretization/pq1bubble.hh>
#include <dumux/discretization/pq2.hh>

#include <dumux/material/fluidsystems/1pliquid.hh>
#include <dumux/material/components/constant.hh>

#include "problem_newinterface.hh"

namespace Dumux::Properties {

// Create new type tags
namespace TTag {
struct AnnulusFlow { };
struct AnnulusFlowPQ1Bubble { using InheritsFrom = std::tuple<AnnulusFlow, NavierStokesMomentumCVFE, PQ1BubbleModel>; };
struct AnnulusFlowPQ2Hybrid { using InheritsFrom = std::tuple<AnnulusFlow, NavierStokesMomentumCVFE, PQ2HybridModel>; };
struct AnnulusFlowPQ2FE { using InheritsFrom = std::tuple<AnnulusFlow, NavierStokesMomentumFE, PQ2FEModel>; };
} // end namespace TTag

// the fluid system
template<class TypeTag>
struct FluidSystem<TypeTag, TTag::AnnulusFlow>
{
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using type = FluidSystems::OnePLiquid<Scalar, Dumux::Components::Constant<1, Scalar> >;
};

// Set the grid type
template<class TypeTag>
struct Grid<TypeTag, TTag::AnnulusFlow>
{ using type = Dune::YaspGrid<2, Dune::TensorProductCoordinates<GetPropType<TypeTag, Properties::Scalar>, 2> >; };

// Set the problem property
template<class TypeTag>
struct Problem<TypeTag, TTag::AnnulusFlow>
{ using type = FreeFlowAnnulusMomentumProblemNewInterface<TypeTag, Dumux::CVFENavierStokesMomentumProblem<TypeTag>>; };

//! Assemble with the variables per local dof
template<class TypeTag>
struct Transition::UseVariables<TypeTag, TTag::AnnulusFlowPQ1Bubble> { static constexpr bool value = true; };

template<class TypeTag>
struct EnableGridGeometryCache<TypeTag, TTag::AnnulusFlow> { static constexpr bool value = true; };
template<class TypeTag>
struct EnableGridFluxVariablesCache<TypeTag, TTag::AnnulusFlow> { static constexpr bool value = true; };
template<class TypeTag>
struct EnableGridVolumeVariablesCache<TypeTag, TTag::AnnulusFlow> { static constexpr bool value = true; };

// rotation-symmetric grid geometry forming an annular channel
template<class TypeTag>
struct GridGeometry<TypeTag, TTag::AnnulusFlowPQ1Bubble>
{
private:
    static constexpr bool enableCache = getPropValue<TypeTag, Properties::EnableGridGeometryCache>();
    using GridView = typename GetPropType<TypeTag, Properties::Grid>::LeafGridView;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;

    struct Traits : public PQ1BubbleDefaultGridGeometryTraits<GridView>
    { using Extrusion = RotationalExtrusion<0>; };

public:
    using type = PQ1BubbleFVGridGeometry<Scalar, GridView, enableCache, Traits>;
};

// rotation-symmetric grid geometry forming an annular channel
template<class TypeTag>
struct GridGeometry<TypeTag, TTag::AnnulusFlowPQ2Hybrid>
{
private:
    static constexpr bool enableCache = getPropValue<TypeTag, Properties::EnableGridGeometryCache>();
    using GridView = typename GetPropType<TypeTag, Properties::Grid>::LeafGridView;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;

    struct Traits : public PQ2DefaultGridGeometryTraits<GridView>
    { using Extrusion = RotationalExtrusion<0>; };

public:
    using type = PQ2FVGridGeometry<Scalar, GridView, enableCache, Traits>;
};

// rotation-symmetric grid discretization forming an annular channel
template<class TypeTag>
struct GridGeometry<TypeTag, TTag::AnnulusFlowPQ2FE>
{
private:
    static constexpr bool enableCache = getPropValue<TypeTag, Properties::EnableGridGeometryCache>();
    using GridView = typename GetPropType<TypeTag, Properties::Grid>::LeafGridView;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;

    struct Traits : public Experimental::PQ2FEDefaultGridDiscretizationTraits<GridView, Scalar>
    { using Extrusion = RotationalExtrusion<0>; };

public:
    using type = Experimental::PQ2FEGridDiscretization<Scalar, GridView, enableCache, Traits>;
};

} // end namespace Dumux::Properties

#endif
