// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \ingroup OnePTests
 * \brief The spatial params of the non-isothermal single-phase test with uniform heating
 */
#ifndef DUMUX_ONEPNI_HEATING_SPATIALPARAMS_HH
#define DUMUX_ONEPNI_HEATING_SPATIALPARAMS_HH

#include <dumux/common/parameters.hh>
#include <dumux/porousmediumflow/fvspatialparams1p.hh>

namespace Dumux {

/*!
 * \ingroup OnePTests
 * \brief Uniform porosity and permeability
 */
template<class GridGeometry, class Scalar>
class OnePNIHeatingSpatialParams
: public FVPorousMediumFlowSpatialParamsOneP<GridGeometry, Scalar,
                                             OnePNIHeatingSpatialParams<GridGeometry, Scalar>>
{
    using ThisType = OnePNIHeatingSpatialParams<GridGeometry, Scalar>;
    using ParentType = FVPorousMediumFlowSpatialParamsOneP<GridGeometry, Scalar, ThisType>;
    using GridView = typename GridGeometry::GridView;
    using GlobalPosition = typename GridView::template Codim<0>::Entity::Geometry::GlobalCoordinate;

public:
    using PermeabilityType = Scalar;

    OnePNIHeatingSpatialParams(std::shared_ptr<const GridGeometry> gridGeometry)
    : ParentType(gridGeometry)
    , permeability_(getParam<Scalar>("SpatialParams.Permeability"))
    , porosity_(getParam<Scalar>("SpatialParams.Porosity"))
    {}

    PermeabilityType permeabilityAtPos(const GlobalPosition& globalPos) const
    { return permeability_; }

    Scalar porosityAtPos(const GlobalPosition& globalPos) const
    { return porosity_; }

    template<class ElementDiscretization, class IpData, class ElementSolution>
    PermeabilityType permeability(const ElementDiscretization&, const IpData& ipData, const ElementSolution&) const
    { return permeabilityAtPos(ipData.global()); }

    template<class ElementDiscretization, class IpData, class ElementSolution>
    Scalar porosity(const ElementDiscretization&, const IpData& ipData, const ElementSolution&) const
    { return porosityAtPos(ipData.global()); }

    using ParentType::permeability;
    using ParentType::porosity;

private:
    Scalar permeability_;
    Scalar porosity_;
};

} // end namespace Dumux

#endif
