// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \brief Spatial parameters of the axisymmetric solid tests: a homogeneous material with Young's modulus
 *        <tt>SpatialParams.YoungsModulus</tt> and Poisson's ratio <tt>SpatialParams.PoissonRatio</tt>.
 */
#ifndef DUMUX_TEST_SOLIDMECHANICS_ROTATIONALEXTRUSION_SPATIALPARAMS_HH
#define DUMUX_TEST_SOLIDMECHANICS_ROTATIONALEXTRUSION_SPATIALPARAMS_HH

#include <dumux/common/parameters.hh>
#include <dumux/solidmechanics/elastic/lameparams.hh>
#include <dumux/solidmechanics/elastic/spatialparams.hh>

namespace Dumux {

template<class GridGeometry, class Scalar>
class AxisymmetricSolidSpatialParams
: public Experimental::ElasticSpatialParams<GridGeometry, Scalar, AxisymmetricSolidSpatialParams<GridGeometry, Scalar>>
{
    using ThisType = AxisymmetricSolidSpatialParams<GridGeometry, Scalar>;
    using ParentType = Experimental::ElasticSpatialParams<GridGeometry, Scalar, ThisType>;
    using GlobalPosition = typename GridGeometry::GridView::template Codim<0>::Entity::Geometry::GlobalCoordinate;

public:
    using LameParams = Dumux::LameParams<Scalar>;

    AxisymmetricSolidSpatialParams(std::shared_ptr<const GridGeometry> gridGeometry)
    : ParentType(gridGeometry)
    , youngsModulus_(getParam<Scalar>("SpatialParams.YoungsModulus"))
    , poissonRatio_(getParam<Scalar>("SpatialParams.PoissonRatio"))
    {
        lameParams_.setLambda(poissonRatio_*youngsModulus_/((1.0 + poissonRatio_)*(1.0 - 2.0*poissonRatio_)));
        lameParams_.setMu(youngsModulus_/(2.0*(1.0 + poissonRatio_)));
    }

    const LameParams& lameParamsAtPos(const GlobalPosition&) const
    { return lameParams_; }

    Scalar youngsModulus() const
    { return youngsModulus_; }

    Scalar poissonRatio() const
    { return poissonRatio_; }

private:
    Scalar youngsModulus_, poissonRatio_;
    LameParams lameParams_;
};

} // end namespace Dumux

#endif
