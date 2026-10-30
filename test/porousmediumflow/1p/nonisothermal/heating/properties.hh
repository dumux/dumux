// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \ingroup OnePTests
 * \brief The properties of the non-isothermal single-phase test with uniform heating
 */
#ifndef DUMUX_ONEPNI_HEATING_PROPERTIES_HH
#define DUMUX_ONEPNI_HEATING_PROPERTIES_HH

#include <dune/grid/yaspgrid.hh>
#if HAVE_DUNE_ALUGRID
#include <dune/alugrid/grid.hh>
#endif

#include <dumux/discretization/box.hh>
#include <dumux/discretization/pq1bubble.hh>
#include <dumux/discretization/pq2.hh>
#include <dumux/discretization/pq3.hh>

#include <dumux/material/components/constant.hh>
#include <dumux/material/fluidsystems/1pliquid.hh>

#include <dumux/porousmediumflow/1p/model.hh>

#include "spatialparams.hh"
#include "problem.hh"

#ifndef GRIDTYPE
#define GRIDTYPE Dune::YaspGrid<2>
#endif

namespace Dumux::Properties {

namespace TTag {
struct OnePNIHeating { using InheritsFrom = std::tuple<OnePNI>; };
struct OnePNIHeatingBox { using InheritsFrom = std::tuple<OnePNIHeating, BoxModel>; };
struct OnePNIHeatingPQ1Bubble { using InheritsFrom = std::tuple<OnePNIHeating, PQ1BubbleHybridModel>; };
struct OnePNIHeatingPQ2 { using InheritsFrom = std::tuple<OnePNIHeating, PQ2HybridModel>; };
struct OnePNIHeatingPQ3 { using InheritsFrom = std::tuple<OnePNIHeating, PQ3HybridModel>; };
} // end namespace TTag

template<class TypeTag>
struct Grid<TypeTag, TTag::OnePNIHeating> { using type = GRIDTYPE; };

template<class TypeTag>
struct Problem<TypeTag, TTag::OnePNIHeating> { using type = OnePNIHeatingProblem<TypeTag>; };

template<class TypeTag>
struct FluidSystem<TypeTag, TTag::OnePNIHeating>
{
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using type = FluidSystems::OnePLiquid<Scalar, Components::Constant<1, Scalar>>;
};

template<class TypeTag>
struct SpatialParams<TypeTag, TTag::OnePNIHeating>
{
    using type = OnePNIHeatingSpatialParams<GetPropType<TypeTag, Properties::GridGeometry>,
                                            GetPropType<TypeTag, Properties::Scalar>>;
};

template<class TypeTag>
struct Transition::UseVariables<TypeTag, TTag::OnePNIHeating> { static constexpr bool value = true; };

} // end namespace Dumux::Properties

#endif
