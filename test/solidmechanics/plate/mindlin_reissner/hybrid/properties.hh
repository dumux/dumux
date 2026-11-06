// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \brief Properties of the clamped plates for the hybrid Mindlin-Reissner plate
 *
 * `MR_HYBRID_ORDER` 1: rotations in \f$ P_1 \f$ with bubble, all other fields in \f$ P_1 \f$.
 * 3: rotations and deflection of order three, the curl potential of order two.
 */
#ifndef DUMUX_MINDLIN_REISSNER_HYBRID_TEST_PROPERTIES_HH
#define DUMUX_MINDLIN_REISSNER_HYBRID_TEST_PROPERTIES_HH

#include <type_traits>

#include <dune/foamgrid/foamgrid.hh>

#include <dumux/discretization/box.hh>
#include <dumux/discretization/pq1bubble.hh>
#include <dumux/discretization/pq2.hh>
#include <dumux/discretization/pq3.hh>
#include <dumux/multidomain/traits.hh>

#include <dumux/solidmechanics/plate/mindlin_reissner/hybrid/model.hh>
#include <dumux/solidmechanics/plate/mindlin_reissner/hybrid/couplingmanager.hh>

#include "problem.hh"

#ifndef MR_HYBRID_ORDER
#define MR_HYBRID_ORDER 3
#endif

namespace Dumux::Properties {

namespace TTag {
struct MRHybridTestCommon
{
    using Grid = Dune::FoamGrid<2, 2>;
    using EnableGridGeometryCache = std::true_type;
    using EnableGridVolumeVariablesCache = std::true_type;
};

#if MR_HYBRID_ORDER == 1
struct MRHybridTestRotation { using InheritsFrom = std::tuple<MRHybridTestCommon, MindlinReissnerHybridRotation, PQ1BubbleModel>; };
struct MRHybridTestCurlPotential { using InheritsFrom = std::tuple<MRHybridTestCommon, MindlinReissnerHybridCurlPotential, BoxModel>; };
struct MRHybridTestDeflection { using InheritsFrom = std::tuple<MRHybridTestCommon, MindlinReissnerHybridDeflection, BoxModel>; };
#elif MR_HYBRID_ORDER == 3
struct MRHybridTestRotation { using InheritsFrom = std::tuple<MRHybridTestCommon, MindlinReissnerHybridRotation, PQ3HybridModel>; };
struct MRHybridTestCurlPotential { using InheritsFrom = std::tuple<MRHybridTestCommon, MindlinReissnerHybridCurlPotential, PQ2HybridModel>; };
struct MRHybridTestDeflection { using InheritsFrom = std::tuple<MRHybridTestCommon, MindlinReissnerHybridDeflection, PQ3HybridModel>; };
#endif
} // end namespace TTag

#if MR_HYBRID_ORDER == 3
template<class TypeTag>
struct GridGeometry<TypeTag, TTag::MRHybridTestCommon>
{
    using GridView = typename GetPropType<TypeTag, Properties::Grid>::LeafGridView;
    using type = MindlinReissnerHybridGridGeometry<GetPropType<TypeTag, Properties::Scalar>, GridView, 3>;
};

template<class TypeTag>
struct GridGeometry<TypeTag, TTag::MRHybridTestCurlPotential>
{
    using GridView = typename GetPropType<TypeTag, Properties::Grid>::LeafGridView;
    using type = MindlinReissnerHybridGridGeometry<GetPropType<TypeTag, Properties::Scalar>, GridView, 2>;
};
#endif

template<class TypeTag>
struct Problem<TypeTag, TTag::MRHybridTestCommon> { using type = MindlinReissnerHybridTestProblem<TypeTag>; };

using MRHybridTestMDTraits = MultiDomainTraits<TTag::MRHybridTestRotation, TTag::MRHybridTestCurlPotential,
                                               TTag::MRHybridTestDeflection>;

template<class TypeTag>
struct CouplingManager<TypeTag, TTag::MRHybridTestCommon> { using type = MindlinReissnerHybridCouplingManager<MRHybridTestMDTraits>; };

} // end namespace Dumux::Properties

#endif
