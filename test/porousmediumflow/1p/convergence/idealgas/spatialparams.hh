// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \ingroup OnePTests
 * \brief The spatial params of the convergence test for the stationary flow of an ideal gas
 */
#ifndef DUMUX_TEST_ONEP_IDEALGAS_SPATIALPARAMS_HH
#define DUMUX_TEST_ONEP_IDEALGAS_SPATIALPARAMS_HH

#include <dumux/common/parameters.hh>
#include <dumux/porousmediumflow/fvspatialparams1p.hh>

namespace Dumux {

/*!
 * \ingroup OnePTests
 * \brief Homogeneous and isotropic medium
 */
template<class GridGeometry, class Scalar>
class IdealGasSpatialParams
: public FVPorousMediumFlowSpatialParamsOneP<GridGeometry, Scalar, IdealGasSpatialParams<GridGeometry, Scalar>>
{
    using ThisType = IdealGasSpatialParams<GridGeometry, Scalar>;
    using ParentType = FVPorousMediumFlowSpatialParamsOneP<GridGeometry, Scalar, ThisType>;
    using GlobalPosition = typename GridGeometry::GridView::template Codim<0>::Entity::Geometry::GlobalCoordinate;

public:
    using PermeabilityType = Scalar;

    IdealGasSpatialParams(std::shared_ptr<const GridGeometry> gridGeometry)
    : ParentType(gridGeometry)
    , permeability_(getParam<Scalar>("SpatialParams.Permeability"))
    , porosity_(getParam<Scalar>("SpatialParams.Porosity"))
    {}

    PermeabilityType permeabilityAtPos(const GlobalPosition& globalPos) const
    { return permeability_; }

    Scalar porosityAtPos(const GlobalPosition& globalPos) const
    { return porosity_; }

    template<class ElementDiscretization, class IpData, class ElementSolution>
    PermeabilityType permeability(const ElementDiscretization& elemDisc,
                                  const IpData& ipData,
                                  const ElementSolution& elemSol) const
    { return permeability_; }

    template<class ElementDiscretization, class IpData, class ElementSolution>
    Scalar porosity(const ElementDiscretization& elemDisc,
                    const IpData& ipData,
                    const ElementSolution& elemSol) const
    { return porosity_; }

private:
    Scalar permeability_;
    Scalar porosity_;
};

} // end namespace Dumux

#endif
