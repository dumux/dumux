// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \brief Properties for the Buckley-Leverett two-phase test.
 */
#ifndef DUMUX_TEST_TWOP_BUCKLEYLEVERETT_PROPERTIES_HH
#define DUMUX_TEST_TWOP_BUCKLEYLEVERETT_PROPERTIES_HH

#include <dune/grid/yaspgrid.hh>
#if HAVE_DUNE_UGGRID
#include <dune/grid/uggrid.hh>
#endif

#include <dumux/discretization/cctpfa.hh>
#include <dumux/discretization/pq1bubble.hh>

#include <dumux/material/components/simpleh2o.hh>
#include <dumux/material/components/constant.hh>
#include <dumux/material/fluidsystems/1pliquid.hh>
#include <dumux/material/fluidsystems/2pimmiscible.hh>

#include <dumux/porousmediumflow/2p/model.hh>
#include <dumux/porousmediumflow/2p/incompressiblelocalresidual.hh>

#include "problem.hh"
#include "spatialparams.hh"

#ifndef GRIDTYPE
#define GRIDTYPE Dune::YaspGrid<2>
#endif

namespace Dumux::Properties::TTag {

struct TwoPBuckleyLeverett
{
    using InheritsFrom = std::tuple<TwoP>;

    using Grid = GRIDTYPE;

    template<class TypeTag>
    using Problem = BuckleyLeverettProblem<TypeTag>;

    template<class TypeTag>
    using LocalResidual = TwoPIncompressibleLocalResidual<TypeTag>;

    using Scalar = double;

    using WettingPhase = FluidSystems::OnePLiquid<Scalar, Components::SimpleH2O<Scalar>>;
    using NonwettingPhase = FluidSystems::OnePLiquid<Scalar, Components::Constant<2, Scalar>>;
    using FluidSystem = FluidSystems::TwoPImmiscible<Scalar, WettingPhase, NonwettingPhase>;

    template<class TypeTag>
    using SpatialParams = BuckleyLeverettSpatialParams<GetPropType<TypeTag, Properties::GridGeometry>, Scalar>;

    using EnableGridVolumeVariablesCache = std::true_type;
    using EnableGridFluxVariablesCache = std::true_type;
    using EnableGridGeometryCache = std::true_type;
};

struct TwoPBuckleyLeverettTpfa { using InheritsFrom = std::tuple<TwoPBuckleyLeverett, CCTpfaModel>; };
struct TwoPBuckleyLeverettPQ1Bubble { using InheritsFrom = std::tuple<TwoPBuckleyLeverett, PQ1BubbleModel>; };

} // end namespace Dumux::Properties::TTag

#endif
