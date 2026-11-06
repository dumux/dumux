// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \ingroup Plate
 * \brief The finite element field of one plate sub-problem restricted to one element
 */
#ifndef DUMUX_PLATE_HYBRID_ELEMENT_INTERPOLANT_HH
#define DUMUX_PLATE_HYBRID_ELEMENT_INTERPOLANT_HH

#include <vector>

#include <dune/common/fmatrix.hh>
#include <dumux/common/typetraits/localdofs_.hh>

namespace Dumux {

/*!
 * \ingroup Plate
 * \brief The field of one sub-problem on one element, evaluated at local coordinates
 *
 * All sub-problems of a plate share the grid, so the local coordinates of a quadrature point
 * of one sub-problem address the same point in the element of every other one, and each
 * field is evaluated with its own local basis there.
 */
template<class GridGeometry, class PrimaryVariables>
class PlateElementInterpolant
{
    using GridView = typename GridGeometry::GridView;
    using Element = typename GridView::template Codim<0>::Entity;
    using ElementGeometry = typename Element::Geometry;
    using LocalPosition = typename ElementGeometry::LocalCoordinate;
    using Scalar = typename PrimaryVariables::value_type;
    using LocalBasis = typename GridGeometry::FeCache::FiniteElementType::Traits::LocalBasisType;
    using ShapeValue = typename LocalBasis::Traits::RangeType;
    using ShapeJacobian = typename LocalBasis::Traits::JacobianType;

    static constexpr int numPv = PrimaryVariables::dimension;
    static constexpr int dimWorld = GridView::dimensionworld;

public:
    using GlobalPosition = typename ElementGeometry::GlobalCoordinate;
    //! one row per primary variable
    using Gradients = Dune::FieldMatrix<Scalar, numPv, dimWorld>;

    //! The field of a solution vector on an element
    template<class SolutionVector>
    PlateElementInterpolant(const GridGeometry& gridGeometry, const Element& element, const SolutionVector& sol)
    : geometry_(element.geometry())
    {
        auto fvGeometry = localView(gridGeometry);
        fvGeometry.bindElement(element);
        localBasis_ = &fvGeometry.feLocalBasis();
        coefficients_.resize(Dumux::Detail::LocalDofs::numLocalDofs(fvGeometry));
        for (const auto& localDof : localDofs(fvGeometry))
            coefficients_[localDof.index()] = sol[localDof.dofIndex()];
    }

    //! The field of the element variables of a bound element
    template<class FVElementGeometry, class ElementVariables>
    PlateElementInterpolant(const FVElementGeometry& fvGeometry, const ElementVariables& elemVars)
    : geometry_(fvGeometry.elementGeometry())
    , localBasis_(&fvGeometry.feLocalBasis())
    {
        coefficients_.resize(Dumux::Detail::LocalDofs::numLocalDofs(fvGeometry));
        for (const auto& localDof : localDofs(fvGeometry))
            coefficients_[localDof.index()] = elemVars[localDof].priVars();
    }

    //! The field with given coefficients of the local degrees of freedom of a bound element
    template<class FVElementGeometry>
    PlateElementInterpolant(const FVElementGeometry& fvGeometry, std::vector<PrimaryVariables> coefficients)
    : geometry_(fvGeometry.elementGeometry())
    , localBasis_(&fvGeometry.feLocalBasis())
    , coefficients_(std::move(coefficients))
    {}

    PrimaryVariables value(const LocalPosition& localPos) const
    {
        localBasis_->evaluateFunction(localPos, shapeValues_);
        PrimaryVariables result(0.0);
        for (std::size_t i = 0; i < coefficients_.size(); ++i)
            result.axpy(shapeValues_[i][0], coefficients_[i]);
        return result;
    }

    Gradients gradients(const LocalPosition& localPos) const
    {
        localBasis_->evaluateJacobian(localPos, shapeJacobians_);
        const auto jacInvT = geometry_.jacobianInverseTransposed(localPos);
        Gradients result(0.0);
        GlobalPosition gradN;
        for (std::size_t i = 0; i < coefficients_.size(); ++i)
        {
            jacInvT.mv(shapeJacobians_[i][0], gradN);
            for (int pvIdx = 0; pvIdx < numPv; ++pvIdx)
                result[pvIdx].axpy(coefficients_[i][pvIdx], gradN);
        }
        return result;
    }

    //! the polynomial order of the local basis
    int order() const
    { return localBasis_->order(); }

    const ElementGeometry& geometry() const
    { return geometry_; }

private:
    ElementGeometry geometry_;
    const LocalBasis* localBasis_;
    std::vector<PrimaryVariables> coefficients_;
    mutable std::vector<ShapeValue> shapeValues_;
    mutable std::vector<ShapeJacobian> shapeJacobians_;
};

} // end namespace Dumux

#endif
