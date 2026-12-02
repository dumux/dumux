// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \ingroup PQ1BubbleDiscretization
 * \brief Upwind value transported over the faces of the overlapping sub-control volume
 */
#ifndef DUMUX_DISCRETIZATION_PQ1BUBBLE_OVERLAPPING_SCVF_UPWIND_HH
#define DUMUX_DISCRETIZATION_PQ1BUBBLE_OVERLAPPING_SCVF_UPWIND_HH

#include <algorithm>
#include <cassert>
#include <limits>
#include <ranges>
#include <type_traits>
#include <vector>

#include <dune/common/exceptions.hh>
#include <dune/common/fvector.hh>
#include <dune/geometry/type.hh>
#include <dune/localfunctions/lagrange/lagrangecube.hh>
#include <dune/localfunctions/lagrange/lagrangesimplex.hh>

namespace Dumux::Detail::PQ1Bubble {

//! Evaluate the P1/Q1 basis functions of the vertices of a simplex or cube reference element
template<class Scalar, int dim, class LocalPosition>
void evaluateVertexBasis(const Dune::GeometryType& type,
                         const LocalPosition& x,
                         std::vector<Dune::FieldVector<Scalar, 1>>& values)
{
    if (type.isSimplex())
    {
        static const Dune::LagrangeSimplexLocalFiniteElement<Scalar, Scalar, dim, 1> simplex;
        simplex.localBasis().evaluateFunction(x, values);
    }
    else if (type.isCube())
    {
        static const Dune::LagrangeCubeLocalFiniteElement<Scalar, Scalar, dim, 1> cube;
        cube.localBasis().evaluateFunction(x, values);
    }
    else
        DUNE_THROW(Dune::NotImplemented, "PQ1Bubble vertex basis for " << type);
}

} // end namespace Dumux::Detail::PQ1Bubble

namespace Dumux {

/*!
 * \ingroup PQ1BubbleDiscretization
 * \brief The value transported over an overlapping sub-control volume face, reconstructed from the upwind side
 *
 * An overlapping face separates the overlapping sub-control volume of the bubble dof from the sub-control volume
 * of a vertex dof and only enters the balance of the bubble dof. With the P1/Q1 interpolant \f$ u_\mathrm{v} \f$ of
 * the vertex dofs, the value is \f$ u_\mathrm{v}(x_f) \f$ if the vertex side is upwind and
 * \f$ u_\mathrm{b} + u_\mathrm{v}(x_f) - u_\mathrm{v}(x_\mathrm{b}) \f$ if the bubble side is upwind, where
 * \f$ x_f \f$ is the face center and \f$ u_\mathrm{b} \f$ the value of the bubble dof at its position \f$ x_\mathrm{b} \f$.
 * Both values are exact for fields that are linear in space, so for such fields the advective term of the
 * bubble balance is exact as well.
 *
 * \param fvGeometry The element finite volume geometry bound to the element of the face
 * \param scvf An overlapping sub-control volume face
 * \param bubbleIsUpwind Whether the flow over the face leaves the overlapping sub-control volume
 * \param dofValue Callable returning the transported quantity of a local dof, `dofValue(localDof)`
 */
template<class FVElementGeometry, class DofValue>
auto overlappingScvfUpwindValue(const FVElementGeometry& fvGeometry,
                                const typename FVElementGeometry::SubControlVolumeFace& scvf,
                                bool bubbleIsUpwind,
                                const DofValue& dofValue)
{
    using GridView = typename FVElementGeometry::GridGeometry::GridView;
    using Scalar = typename GridView::ctype;
    static constexpr int dim = GridView::dimension;
    using LocalDof = std::ranges::range_value_t<decltype(localDofs(fvGeometry))>;
    using Value = std::decay_t<std::invoke_result_t<const DofValue&, const LocalDof&>>;

    const auto& bubbleScv = fvGeometry.scv(scvf.insideScvIdx());
    assert(scvf.isOverlapping() && bubbleScv.isOverlapping());

    const auto type = fvGeometry.element().type();
    std::vector<Dune::FieldVector<Scalar, 1>> atFace, atBubble;
    Detail::PQ1Bubble::evaluateVertexBasis<Scalar, dim>(type, ipData(fvGeometry, scvf).local(), atFace);
    Detail::PQ1Bubble::evaluateVertexBasis<Scalar, dim>(type, ipData(fvGeometry, bubbleScv).local(), atBubble);

    Value value(0.0);
    const auto add = [&](const Scalar weight, const Value& v)
    {
        if constexpr (std::is_arithmetic_v<Value>)
            value += weight*v;
        else
            value.axpy(weight, v);
    };

    for (const auto& localDof : localDofs(fvGeometry))
    {
        const auto i = localDof.index();
        if (i < atFace.size())
            add(bubbleIsUpwind ? atFace[i][0] - atBubble[i][0] : atFace[i][0], dofValue(localDof));
        else if (bubbleIsUpwind && i == bubbleScv.localDofIndex())
            add(1.0, dofValue(localDof));
    }

    return value;
}

/*!
 * \ingroup PQ1BubbleDiscretization
 * \brief The upwind value of overlappingScvfUpwindValue limited to the range of the dof values of the element
 *
 * The value lies between the smallest and the largest dof value of the element, so transported quantities that
 * are bounded at the dofs, like mobilities or mole fractions, stay bounded on the face. For fields that are linear
 * in space the limit is not active, since such a field takes its extreme values in the element at vertices.
 *
 * \param fvGeometry The element finite volume geometry bound to the element of the face
 * \param scvf An overlapping sub-control volume face
 * \param bubbleIsUpwind Whether the flow over the face leaves the overlapping sub-control volume
 * \param dofValue Callable returning the scalar transported quantity of a local dof, `dofValue(localDof)`
 */
template<class FVElementGeometry, class DofValue>
auto boundedOverlappingScvfUpwindValue(const FVElementGeometry& fvGeometry,
                                       const typename FVElementGeometry::SubControlVolumeFace& scvf,
                                       bool bubbleIsUpwind,
                                       const DofValue& dofValue)
{
    using LocalDof = std::ranges::range_value_t<decltype(localDofs(fvGeometry))>;
    using Value = std::decay_t<std::invoke_result_t<const DofValue&, const LocalDof&>>;
    static_assert(std::is_arithmetic_v<Value>, "The bounded upwind value is defined for scalar quantities");

    Value lower = std::numeric_limits<Value>::max();
    Value upper = std::numeric_limits<Value>::lowest();
    for (const auto& localDof : localDofs(fvGeometry))
    {
        const Value v = dofValue(localDof);
        lower = std::min(lower, v);
        upper = std::max(upper, v);
    }

    return std::clamp(overlappingScvfUpwindValue(fvGeometry, scvf, bubbleIsUpwind, dofValue), lower, upper);
}

} // end namespace Dumux

#endif
