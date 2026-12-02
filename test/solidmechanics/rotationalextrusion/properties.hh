// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \brief Shared properties of the axisymmetric solid tests on a structured quadrilateral grid of the meridian plane,
 *        rotated about the y-axis (<tt>RotationalExtrusion<0></tt>, x = R). Each case sets the problem.
 *
 * Compile definitions:
 * - <tt>SOLID_MODEL</tt>: <tt>Hyperelastic</tt> (Neo-Hookean) or <tt>Elastic</tt> (linear elastic),
 * - <tt>DISCRETIZATION_MODEL</tt>: <tt>BoxModel</tt>, <tt>PQ2HybridModel</tt> or <tt>PQ2FEModel</tt>.
 */
#ifndef DUMUX_TEST_SOLIDMECHANICS_ROTATIONALEXTRUSION_PROPERTIES_HH
#define DUMUX_TEST_SOLIDMECHANICS_ROTATIONALEXTRUSION_PROPERTIES_HH

#include <tuple>
#include <type_traits>

#include <dune/grid/yaspgrid.hh>

#include <dumux/common/properties.hh>
#include <dumux/discretization/box.hh>
#include <dumux/discretization/extrusion.hh>
#include <dumux/discretization/pq2.hh>
#include <dumux/discretization/cvfe/quadraturerules.hh>
#include <dumux/solidmechanics/elastic/model.hh>
#include <dumux/solidmechanics/hyperelastic/model.hh>

#include <test/solidmechanics/rotationalextrusion/spatialparams.hh>

#ifndef SOLID_MODEL
#define SOLID_MODEL Hyperelastic
#endif

#ifndef DISCRETIZATION_MODEL
#define DISCRETIZATION_MODEL PQ2FEModel
#endif

namespace Dumux::AxisymmetricSolid::Detail {

//! The grid geometry of a discretization with the rotational extrusion about the y-axis
template<class Scalar, class GridView, bool enableCache, class DiscretizationModel>
struct RotationalGridGeometry;

template<class Scalar, class GridView, bool enableCache>
struct RotationalGridGeometry<Scalar, GridView, enableCache, Properties::TTag::BoxModel>
{
    struct Traits : public BoxDefaultGridGeometryTraits<GridView>
    { using Extrusion = RotationalExtrusion<0>; };
    using type = BoxFVGridGeometry<Scalar, GridView, enableCache, Traits>;
};

template<class Scalar, class GridView, bool enableCache>
struct RotationalGridGeometry<Scalar, GridView, enableCache, Properties::TTag::PQ2HybridModel>
{
    template<int order> using Rule = QuadratureRules::DuneQuadrature<order>;
    using QuadratureTraits = PQ2QuadratureTraits<GridView, Rule<3>, Rule<3>, Rule<5>, Rule<5>, Rule<5>>;
    struct Traits : public PQ2DefaultGridGeometryTraits<GridView, PQ2MapperTraits<GridView>, QuadratureTraits>
    { using Extrusion = RotationalExtrusion<0>; };
    using type = PQ2FVGridGeometry<Scalar, GridView, enableCache, Traits>;
};

template<class Scalar, class GridView, bool enableCache>
struct RotationalGridGeometry<Scalar, GridView, enableCache, Properties::TTag::PQ2FEModel>
{
    template<int order> using Rule = QuadratureRules::DuneQuadrature<order>;
    using QuadratureTraits = Experimental::PQ2FEQuadratureTraits<GridView, Rule<5>, Rule<5>, Rule<5>>;
    struct Traits : public Experimental::PQ2FEDefaultGridDiscretizationTraits<GridView, Scalar, PQ2MapperTraits<GridView>, QuadratureTraits>
    { using Extrusion = RotationalExtrusion<0>; };
    using type = Experimental::PQ2FEGridDiscretization<Scalar, GridView, enableCache, Traits>;
};

} // end namespace Dumux::AxisymmetricSolid::Detail

namespace Dumux::Properties {

namespace TTag {
struct AxisymmetricSolidTest { using InheritsFrom = std::tuple<SOLID_MODEL, DISCRETIZATION_MODEL>; };
} // end namespace TTag

template<class TypeTag>
struct Grid<TypeTag, TTag::AxisymmetricSolidTest>
{ using type = Dune::YaspGrid<2, Dune::EquidistantOffsetCoordinates<double, 2>>; };

template<class TypeTag>
struct EnableGridGeometryCache<TypeTag, TTag::AxisymmetricSolidTest>
{ static constexpr bool value = true; };

template<class TypeTag>
struct Transition::UseVariables<TypeTag, TTag::AxisymmetricSolidTest>
{ static constexpr bool value = std::is_same_v<TTag::SOLID_MODEL, TTag::Elastic>; };

template<class TypeTag>
struct GridGeometry<TypeTag, TTag::AxisymmetricSolidTest>
{
private:
    static constexpr bool enableCache = getPropValue<TypeTag, Properties::EnableGridGeometryCache>();
    using GridView = typename GetPropType<TypeTag, Properties::Grid>::LeafGridView;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
public:
    using type = typename AxisymmetricSolid::Detail::RotationalGridGeometry<Scalar, GridView, enableCache, TTag::DISCRETIZATION_MODEL>::type;
};

template<class TypeTag>
struct SpatialParams<TypeTag, TTag::AxisymmetricSolidTest>
{
    using type = AxisymmetricSolidSpatialParams<GetPropType<TypeTag, Properties::GridGeometry>,
                                                GetPropType<TypeTag, Properties::Scalar>>;
};

} // end namespace Dumux::Properties

#endif
