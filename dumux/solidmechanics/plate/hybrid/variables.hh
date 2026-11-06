// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \ingroup Plate
 * \brief Variables and grid variables of the sub-problems of a hybrid plate
 */
#ifndef DUMUX_PLATE_HYBRID_VARIABLES_HH
#define DUMUX_PLATE_HYBRID_VARIABLES_HH

#include <type_traits>

#include <dumux/common/properties.hh>
#include <dumux/common/concepts/ipdata_.hh>
#include <dumux/discretization/gridvariables.hh>
#include <dumux/discretization/cvfe/gridvariablescache_.hh>
#include <dumux/discretization/cvfe/hybrid/gridvariablescache.hh>
#include <dumux/discretization/cvfe/interpolationpointdata.hh>

namespace Dumux {

/*!
 * \ingroup Plate
 * \brief The number of equations and the indices of a plate sub-problem
 */
template<class I, int n>
struct PlateHybridModelTraits
{
    using Indices = I;
    static constexpr int numEq() { return n; }
};

template<class PV, class MT>
struct PlateHybridVariablesTraits
{
    using PrimaryVariables = PV;
    using ModelTraits = MT;
};

/*!
 * \ingroup Plate
 * \brief The primary variables of one degree of freedom of a plate sub-problem
 */
template<class Traits>
class PlateHybridVariables
{
    using Scalar = typename Traits::PrimaryVariables::value_type;
    static_assert(Traits::PrimaryVariables::dimension == Traits::ModelTraits::numEq());

public:
    using PrimaryVariables = typename Traits::PrimaryVariables;
    using Indices = typename Traits::ModelTraits::Indices;

    template<class ElementSolution, class Problem, class FVElementGeometry, Concept::LocalDofIpData IpData>
    void update(const ElementSolution& elemSol,
                const Problem& problem,
                const FVElementGeometry& fvGeometry,
                const IpData& ipData)
    { priVars_ = elemSol[ipData.localDofIndex()]; }

    Scalar priVar(int pvIdx) const
    { return priVars_[pvIdx]; }

    const PrimaryVariables& priVars() const
    { return priVars_; }

    Scalar extrusionFactor() const
    { return 1.0; }

private:
    PrimaryVariables priVars_;
};

namespace Detail {

template<class GridGeometry>
constexpr bool isHybridCVFE()
{
    if constexpr (requires { GridGeometry::enableHybridCVFE; })
        return GridGeometry::enableHybridCVFE;
    else
        return false;
}

} // end namespace Detail

/*!
 * \ingroup Plate
 * \brief The grid variables of a plate sub-problem, with the hybrid cache on hybrid grid geometries
 */
template<class TypeTag>
struct PlateHybridGridVariables
{
private:
    using GG = GetPropType<TypeTag, Properties::GridGeometry>;
    using Problem = GetPropType<TypeTag, Properties::Problem>;
    using Variables = GetPropType<TypeTag, Properties::VolumeVariables>;
    using IpDataCache = Dumux::CVFE::LocalBasisInterpolationPointData<GG>;
    static constexpr bool enableCache = getPropValue<TypeTag, Properties::EnableGridVolumeVariablesCache>();

    using HybridCache = Dumux::Experimental::CVFE::HybridCVFEGridVariablesCache<
        Dumux::Experimental::CVFE::HybridCVFEDefaultGridVariablesCacheTraits<Problem, Variables, IpDataCache>, enableCache
    >;
    using Cache = Dumux::Experimental::CVFE::CVFEGridVariablesCache<
        Dumux::Experimental::CVFE::CVFEDefaultGridVariablesCacheTraits<Problem, Variables, IpDataCache>, enableCache
    >;

public:
    using type = Dumux::Experimental::GridVariables<GG, std::conditional_t<Detail::isHybridCVFE<GG>(), HybridCache, Cache>>;
};

} // end namespace Dumux

#endif
