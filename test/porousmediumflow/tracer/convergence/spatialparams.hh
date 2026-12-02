// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \ingroup TracerTests
 * \brief The spatial params of the convergence test for the advection of a tracer
 */
#ifndef DUMUX_TEST_TRACER_CONVERGENCE_SPATIALPARAMS_HH
#define DUMUX_TEST_TRACER_CONVERGENCE_SPATIALPARAMS_HH

#include <dumux/common/parameters.hh>
#include <dumux/porousmediumflow/fvspatialparams1p.hh>

namespace Dumux {

/*!
 * \ingroup TracerTests
 * \brief A uniform velocity, and porosity and molar density of one, so that the mole fraction is transported unchanged
 */
template<class GridGeometry, class Scalar>
class TracerConvergenceSpatialParams
: public FVPorousMediumFlowSpatialParamsOneP<GridGeometry, Scalar, TracerConvergenceSpatialParams<GridGeometry, Scalar>>
{
    using ThisType = TracerConvergenceSpatialParams<GridGeometry, Scalar>;
    using ParentType = FVPorousMediumFlowSpatialParamsOneP<GridGeometry, Scalar, ThisType>;
    using FVElementGeometry = typename GridGeometry::LocalView;
    using SubControlVolume = typename FVElementGeometry::SubControlVolume;
    using SubControlVolumeFace = typename FVElementGeometry::SubControlVolumeFace;
    using Element = typename GridGeometry::GridView::template Codim<0>::Entity;
    using GlobalPosition = typename Element::Geometry::GlobalCoordinate;

public:
    TracerConvergenceSpatialParams(std::shared_ptr<const GridGeometry> gridGeometry)
    : ParentType(gridGeometry)
    , velocity_(getParam<GlobalPosition>("Problem.Velocity"))
    {}

    Scalar porosityAtPos(const GlobalPosition& globalPos) const
    { return 1.0; }

    Scalar fluidDensity(const Element& element, const SubControlVolume& scv) const
    { return 1.0; }

    Scalar fluidMolarMass(const Element& element, const SubControlVolume& scv) const
    { return 1.0; }

    const GlobalPosition& velocity() const
    { return velocity_; }

    template<class ElementVolumeVariables>
    Scalar volumeFlux(const Element& element,
                      const FVElementGeometry& fvGeometry,
                      const ElementVolumeVariables& elemVolVars,
                      const SubControlVolumeFace& scvf) const
    { return (velocity_*scvf.unitOuterNormal())*scvf.area(); }

private:
    GlobalPosition velocity_;
};

} // end namespace Dumux

#endif
