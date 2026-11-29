// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \ingroup OnePTests
 * \brief The properties of the convergence test for the stationary flow of an ideal gas
 */
#ifndef DUMUX_TEST_ONEP_IDEALGAS_PROPERTIES_HH
#define DUMUX_TEST_ONEP_IDEALGAS_PROPERTIES_HH

#include <dune/grid/uggrid.hh>

#include <dumux/discretization/pq1bubble.hh>

#include <dumux/material/components/simpleh2o.hh>
#include <dumux/material/fluidsystems/1pgas.hh>
#include <dumux/porousmediumflow/1p/model.hh>

#include "spatialparams.hh"
#include "problem.hh"
#include "problem_newinterface.hh"

namespace Dumux::Properties {

namespace TTag {
struct OnePIdealGas { using InheritsFrom = std::tuple<OneP>; };
struct OnePIdealGasPQ1Bubble { using InheritsFrom = std::tuple<OnePIdealGas, PQ1BubbleModel>; };
struct OnePIdealGasPQ1BubbleNewInterface { using InheritsFrom = std::tuple<OnePIdealGas, PQ1BubbleModel>; };
} // end namespace TTag

template<class TypeTag>
struct Grid<TypeTag, TTag::OnePIdealGas> { using type = Dune::UGGrid<2>; };

template<class TypeTag>
struct Problem<TypeTag, TTag::OnePIdealGas> { using type = IdealGasProblem<TypeTag>; };

//! A gas with the density of an ideal gas and a constant viscosity
template<class TypeTag>
struct FluidSystem<TypeTag, TTag::OnePIdealGas>
{
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using type = FluidSystems::OnePGas<Scalar, Components::SimpleH2O<Scalar>>;
};

template<class TypeTag>
struct SpatialParams<TypeTag, TTag::OnePIdealGas>
{
    using type = IdealGasSpatialParams<GetPropType<TypeTag, Properties::GridGeometry>,
                                       GetPropType<TypeTag, Properties::Scalar>>;
};

template<class TypeTag>
struct Problem<TypeTag, TTag::OnePIdealGasPQ1BubbleNewInterface> { using type = IdealGasProblemNewInterface<TypeTag>; };

template<class TypeTag>
struct Transition::UseVariables<TypeTag, TTag::OnePIdealGasPQ1BubbleNewInterface> { static constexpr bool value = true; };

} // end namespace Dumux::Properties

#endif
