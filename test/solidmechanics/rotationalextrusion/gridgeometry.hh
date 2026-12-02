// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \brief Grid geometries of the axisymmetric solid tests with the rotational extrusion about the y-axis
 *        (<tt>RotationalExtrusion<0></tt>, x = R)
 */
#ifndef DUMUX_TEST_SOLIDMECHANICS_ROTATIONALEXTRUSION_GRIDGEOMETRY_HH
#define DUMUX_TEST_SOLIDMECHANICS_ROTATIONALEXTRUSION_GRIDGEOMETRY_HH

#include <dumux/common/properties.hh>
#include <dumux/discretization/box.hh>
#include <dumux/discretization/extrusion.hh>
#include <dumux/discretization/pq1.hh>
#include <dumux/discretization/pq2.hh>
#include <dumux/discretization/cvfe/quadraturerules.hh>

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

template<class Scalar, class GridView, bool enableCache>
struct RotationalGridGeometry<Scalar, GridView, enableCache, Properties::TTag::PQ1FEModel>
{
    template<int order> using Rule = QuadratureRules::DuneQuadrature<order>;
    using QuadratureTraits = Experimental::PQ1FEQuadratureTraits<GridView, Rule<3>, Rule<3>, Rule<3>>;
    struct Traits : public Experimental::PQ1FEDefaultGridDiscretizationTraits<GridView, Scalar, Experimental::PQ1FEMapperTraits<GridView>, QuadratureTraits>
    { using Extrusion = RotationalExtrusion<0>; };
    using type = Experimental::PQ1FEGridDiscretization<Scalar, GridView, enableCache, Traits>;
};

} // end namespace Dumux::AxisymmetricSolid::Detail

#endif
