// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \brief Shared properties of the axisymmetric tests of the mixed displacement-pressure hyperelastic model: the momentum
 *        and the pressure subdomain on the same structured quadrilateral grid of the meridian plane, rotated about the
 *        y-axis (<tt>RotationalExtrusion<0></tt>, x = R). Each case sets the problems.
 *
 * Compile definitions (Taylor-Hood pairs):
 * - <tt>MOMENTUM_DISCRETIZATION_MODEL</tt>: <tt>PQ2HybridModel</tt> or <tt>PQ2FEModel</tt>,
 * - <tt>PRESSURE_DISCRETIZATION_MODEL</tt>: <tt>BoxModel</tt> or <tt>PQ1FEModel</tt>.
 */
#ifndef DUMUX_TEST_SOLIDMECHANICS_ROTATIONALEXTRUSION_PROPERTIES_VOLISO_HH
#define DUMUX_TEST_SOLIDMECHANICS_ROTATIONALEXTRUSION_PROPERTIES_VOLISO_HH

#include <tuple>

#include <dune/grid/yaspgrid.hh>

#include <dumux/common/properties.hh>
#include <dumux/multidomain/traits.hh>
#include <dumux/solidmechanics/hyperelastic_voliso/model.hh>
#include <dumux/solidmechanics/hyperelastic_voliso/couplingmanager.hh>

#include <test/solidmechanics/rotationalextrusion/gridgeometry.hh>
#include <test/solidmechanics/rotationalextrusion/spatialparams.hh>

#ifndef MOMENTUM_DISCRETIZATION_MODEL
#define MOMENTUM_DISCRETIZATION_MODEL PQ2FEModel
#endif

#ifndef PRESSURE_DISCRETIZATION_MODEL
#define PRESSURE_DISCRETIZATION_MODEL PQ1FEModel
#endif

namespace Dumux::Properties {

namespace TTag {
struct AxisymmetricVolIsoTest {};
struct AxisymmetricVolIsoMomentum
{ using InheritsFrom = std::tuple<AxisymmetricVolIsoTest, HyperelasticVolIsoMomentumModel, MOMENTUM_DISCRETIZATION_MODEL>; };
struct AxisymmetricVolIsoPressure
{ using InheritsFrom = std::tuple<AxisymmetricVolIsoTest, HyperelasticVolIsoPressureModel, PRESSURE_DISCRETIZATION_MODEL>; };
} // end namespace TTag

template<class TypeTag>
struct Grid<TypeTag, TTag::AxisymmetricVolIsoTest>
{ using type = Dune::YaspGrid<2, Dune::EquidistantOffsetCoordinates<double, 2>>; };

template<class TypeTag>
struct EnableGridGeometryCache<TypeTag, TTag::AxisymmetricVolIsoTest>
{ static constexpr bool value = true; };

template<class TypeTag>
struct GridGeometry<TypeTag, TTag::AxisymmetricVolIsoMomentum>
{
private:
    static constexpr bool enableCache = getPropValue<TypeTag, Properties::EnableGridGeometryCache>();
    using GridView = typename GetPropType<TypeTag, Properties::Grid>::LeafGridView;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
public:
    using type = typename AxisymmetricSolid::Detail::RotationalGridGeometry<Scalar, GridView, enableCache, TTag::MOMENTUM_DISCRETIZATION_MODEL>::type;
};

template<class TypeTag>
struct GridGeometry<TypeTag, TTag::AxisymmetricVolIsoPressure>
{
private:
    static constexpr bool enableCache = getPropValue<TypeTag, Properties::EnableGridGeometryCache>();
    using GridView = typename GetPropType<TypeTag, Properties::Grid>::LeafGridView;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
public:
    using type = typename AxisymmetricSolid::Detail::RotationalGridGeometry<Scalar, GridView, enableCache, TTag::PRESSURE_DISCRETIZATION_MODEL>::type;
};

template<class TypeTag>
struct SpatialParams<TypeTag, TTag::AxisymmetricVolIsoTest>
{
    using type = AxisymmetricSolidSpatialParams<GetPropType<TypeTag, Properties::GridGeometry>,
                                                GetPropType<TypeTag, Properties::Scalar>>;
};

template<class TypeTag>
struct CouplingManager<TypeTag, TTag::AxisymmetricVolIsoTest>
{
    using type = HyperelasticVolIsoCouplingManager<MultiDomainTraits<TTag::AxisymmetricVolIsoMomentum,
                                                                     TTag::AxisymmetricVolIsoPressure>>;
};

} // end namespace Dumux::Properties

#endif
