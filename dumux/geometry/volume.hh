// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \ingroup Geometry
 * \brief Compute the volume of several common geometry types
 */
#ifndef DUMUX_GEOMETRY_VOLUME_HH
#define DUMUX_GEOMETRY_VOLUME_HH

#include <array>
#include <cmath>
#include <limits>
#include <type_traits>

#include <dune/common/exceptions.hh>
#include <dune/geometry/type.hh>
#include <dune/geometry/quadraturerules.hh>

#include <dumux/common/math.hh>

namespace Dumux {

/*!
 * \ingroup Geometry
 * \brief Compute the volume of several common geometry types
 * \param type the geometry type
 * \param c a function returning the ith corner (in Dune reference element order)
 *         e.g. `[&](unsigned int i){ return corners[i]; }`, where `corners` is a
 *         random access container storing the corners, and the returned corner is stored
 *         in a container (e.g. Dune::FieldVector) that exports `value_type` and `dimension`.
 * \tparam dim the dimension of the geometry
 * \tparam CornerF the function type (is deduced)
 * \return volume of the geometry or NaN signalling not implemented
 * \note This is only correct for convex polytopes (flat sides), except for hexahedra, whose volume is also exact
 *       for non-planar (bilinear) faces, i.e. the volume of the multilinear geometry
 */
template<int dim, class CornerF>
auto convexPolytopeVolume(Dune::GeometryType type, const CornerF& c)
{
    using ctype = typename std::decay_t<decltype(c(0))>::value_type;
    static constexpr int coordDim = std::decay_t<decltype(c(0))>::dimension;
    static_assert(coordDim >= dim, "Coordinate dimension has to be larger than geometry dimension");

    // not implemented for coordinate dimension larger than 3
    if constexpr (coordDim > 3)
        return std::numeric_limits<ctype>::quiet_NaN();

    if constexpr (dim == 0)
        return 1.0;

    else if constexpr (dim == 1)
        return (c(1)-c(0)).two_norm();

    else if constexpr (dim == 2)
    {
        if (type == Dune::GeometryTypes::triangle)
        {
            if constexpr (coordDim == 2)
            {
                // make sure we are using positive volumes
                // the cross product of edge vectors might be negative,
                // depending on the element orientation
                using std::abs;
                return 0.5*abs(Dumux::crossProduct(c(1)-c(0), c(2)-c(0)));
            }
            else // coordDim == 3
                return 0.5*Dumux::crossProduct(c(1)-c(0), c(2)-c(0)).two_norm();

        }
        else if (type == Dune::GeometryTypes::quadrilateral)
        {
            if constexpr (coordDim == 2)
            {
                // make sure we are using positive volumes
                // the cross product of diagonals might be negative,
                // depending on the element orientation
                using std::abs;
                return 0.5*abs(Dumux::crossProduct(c(3)-c(0), c(2)-c(1)));
            }
            else // coordDim == 3
                return 0.5*Dumux::crossProduct(c(3)-c(0), c(2)-c(1)).two_norm();

        }
        else
            return std::numeric_limits<ctype>::quiet_NaN();
    }

    else if constexpr (dim == 3)
    {
        if (type == Dune::GeometryTypes::tetrahedron)
        {
            using std::abs;
            return 1.0/6.0 * abs(
                Dumux::tripleProduct(c(3)-c(0), c(1)-c(0), c(2)-c(0))
            );
        }
        else if (type == Dune::GeometryTypes::hexahedron)
        {
            // The faces of a hexahedron are bilinear surfaces, which are not planar in general. The enclosed volume is
            // the integral of the Jacobian determinant of the trilinear map, a polynomial of degree two in each
            // direction, which the Gauss rule with two points per direction integrates exactly.
            using GlobalPosition = std::decay_t<decltype(c(0))>;
            std::array<GlobalPosition, 8> corners;
            for (int i = 0; i < 8; ++i)
                corners[i] = c(i);

            using std::sqrt;
            const ctype offset = 0.5/sqrt(3.0);
            ctype volume = 0.0;
            for (int qpIdx = 0; qpIdx < 8; ++qpIdx)
            {
                std::array<ctype, 3> local;
                for (int dirIdx = 0; dirIdx < 3; ++dirIdx)
                    local[dirIdx] = ((qpIdx >> dirIdx) & 1) ? 0.5 + offset : 0.5 - offset;

                std::array<GlobalPosition, 3> tangents;
                for (int dirIdx = 0; dirIdx < 3; ++dirIdx)
                {
                    tangents[dirIdx] = 0.0;
                    for (int i = 0; i < 8; ++i)
                    {
                        ctype weight = ((i >> dirIdx) & 1) ? 1.0 : -1.0;
                        for (int otherIdx = 0; otherIdx < 3; ++otherIdx)
                            if (otherIdx != dirIdx)
                                weight *= ((i >> otherIdx) & 1) ? local[otherIdx] : 1.0 - local[otherIdx];
                        tangents[dirIdx].axpy(weight, corners[i]);
                    }
                }
                volume += Dumux::tripleProduct(tangents[0], tangents[1], tangents[2]);
            }

            using std::abs;
            return abs(volume)/8.0;
        }
        else if (type == Dune::GeometryTypes::pyramid)
        {
            // 1/3 * base * height
            // for base see case Dune::GeometryTypes::quadrilateral above
            // = 1/3 * (1/2 * norm(ADxBC)) * ((ADxBC)/norm(AD x BC) ⋅ AE)
            // = 1/6 * (AD x BC) ⋅ AE
            using std::abs;
            return 1.0/6.0 * abs(
                Dumux::tripleProduct(c(3)-c(0), c(2)-c(1), c(4)-c(0))
            );
        }
        else if (type == Dune::GeometryTypes::prism)
        {
            // compute as sum of a pyramid (0-1-3-4-5) and a tetrahedron (2-0-1-5)
            using std::abs;
            return 1.0/6.0 * (
                abs(Dumux::tripleProduct(c(3)-c(1), c(4)-c(0), c(5)-c(0)))
                + abs(Dumux::tripleProduct(c(5)-c(2), c(0)-c(2), c(1)-c(2)))
            );
        }
        else
            return std::numeric_limits<ctype>::quiet_NaN();
    }
    else
        return std::numeric_limits<ctype>::quiet_NaN();
}

/*!
 * \ingroup Geometry
 * \brief The volume of a given geometry
 */
template<class Geometry>
auto convexPolytopeVolume(const Geometry& geo)
{
    const auto v = convexPolytopeVolume<Geometry::mydimension>(
        geo.type(), [&](unsigned int i){ return geo.corner(i); }
    );

    // fall back to the method of the geometry if no specialized
    // volume function is implemented for the geometry type
    return std::isnan(v) ? geo.volume() : v;
}

/*!
 * \ingroup Geometry
 * \brief The volume of a given geometry
 */
template<class Geometry>
auto volume(const Geometry& geo, unsigned int integrationOrder = 4)
{
    using ctype = typename Geometry::ctype;
    ctype volume = 0.0;
    const auto rule = Dune::QuadratureRules<ctype, Geometry::mydimension>::rule(geo.type(), integrationOrder);
    for (const auto& qp : rule)
        volume += geo.integrationElement(qp.position())*qp.weight();
    return volume;
}

/*!
 * \ingroup Geometry
 * \brief The volume of a given geometry with an extrusion/transformation policy
 * \note depending on the transformation this might not be an accurate quadrature rule anymore
 */
template<class Geometry, class Transformation>
auto volume(const Geometry& geo, Transformation transformation, unsigned int integrationOrder = 4)
{
    using ctype = typename Geometry::ctype;
    ctype volume = 0.0;
    const auto rule = Dune::QuadratureRules<ctype, Geometry::mydimension>::rule(geo.type(), integrationOrder);
    for (const auto& qp : rule)
        volume += transformation.integrationElement(geo, qp.position())*qp.weight();
    return volume;
}

} // end namespace Dumux

#endif
