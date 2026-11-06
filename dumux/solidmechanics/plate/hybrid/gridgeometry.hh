// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \ingroup Plate
 * \brief Hybrid grid geometries of order two and three with a given quadrature
 */
#ifndef DUMUX_PLATE_HYBRID_GRID_GEOMETRY_HH
#define DUMUX_PLATE_HYBRID_GRID_GEOMETRY_HH

#include <dumux/discretization/pq2.hh>
#include <dumux/discretization/pq3.hh>
#include <dumux/discretization/cvfe/quadraturerules.hh>

namespace Dumux {

namespace Detail {
template<class Scalar, class GridView, int order, class QuadratureTraits> struct PlateHybridGridGeometry;

template<class Scalar, class GridView, class QuadratureTraits>
struct PlateHybridGridGeometry<Scalar, GridView, 2, QuadratureTraits>
{
    using Traits = PQ2DefaultGridGeometryTraits<GridView, PQ2MapperTraits<GridView>, QuadratureTraits>;
    using type = PQ2FVGridGeometry<Scalar, GridView, true, Traits>;
};

template<class Scalar, class GridView, class QuadratureTraits>
struct PlateHybridGridGeometry<Scalar, GridView, 3, QuadratureTraits>
{
    using Traits = PQ3DefaultGridGeometryTraits<GridView, PQ3MapperTraits<GridView>, QuadratureTraits>;
    using type = PQ3FVGridGeometry<Scalar, GridView, true, Traits>;
};
} // end namespace Detail

/*!
 * \ingroup Plate
 * \brief The hybrid grid geometry of order two or three with the quadrature of a plate model
 *
 * The local residuals precompute basis values per quadrature point of the grid geometry's
 * rules, so a model sets its quadrature here rather than at the call site.
 */
template<class Scalar, class GridView, int order, class QuadratureTraits>
using PlateHybridGridGeometry = typename Detail::PlateHybridGridGeometry<Scalar, GridView, order, QuadratureTraits>::type;

} // end namespace Dumux

#endif
