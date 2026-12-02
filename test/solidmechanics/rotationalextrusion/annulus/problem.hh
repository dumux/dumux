// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \brief Thick-walled cylinder \f$ R_i \le R \le R_o \f$ under internal pressure in plane strain, the meridian annulus
 *        (x = R, y = Z) compared with the Lamé solution, see README.md.
 *
 * The inner face carries the pressure p, the outer face is traction-free, and \f$ u_Z = 0 \f$ holds on the top and bottom
 * faces with free \f$ u_R \f$. The exact small-strain displacement is
 * \f$ u_R = \frac{(1+\nu) p R_i^2}{E (R_o^2 - R_i^2)} \left( (1-2\nu) R + \frac{R_o^2}{R} \right) \f$, \f$ u_Z = 0 \f$.
 */
#ifndef DUMUX_TEST_SOLIDMECHANICS_ROTATIONALEXTRUSION_ANNULUS_PROBLEM_HH
#define DUMUX_TEST_SOLIDMECHANICS_ROTATIONALEXTRUSION_ANNULUS_PROBLEM_HH

#include <cmath>
#include <memory>
#include <vector>

#include <dune/common/fvector.hh>

#include <dumux/common/boundarytypes_.hh>
#include <dumux/common/constraintinfo.hh>
#include <dumux/common/indextraits.hh>
#include <dumux/common/math.hh>
#include <dumux/common/numeqvector.hh>
#include <dumux/common/parameters.hh>
#include <dumux/common/problemwithspatialparams.hh>
#include <dumux/common/properties.hh>
#include <dumux/discretization/dirichletconstraints.hh>

#include <test/solidmechanics/rotationalextrusion/properties.hh>

namespace Dumux {

template<class TypeTag>
class AxisymmetricAnnulusProblem : public Experimental::ProblemWithSpatialParams<TypeTag>
{
    using ParentType = Experimental::ProblemWithSpatialParams<TypeTag>;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using GridGeometry = GetPropType<TypeTag, Properties::GridGeometry>;
    using ElementDiscretization = typename GridGeometry::LocalView;
    using GridView = typename GridGeometry::GridView;
    using GlobalPosition = typename GridView::template Codim<0>::Entity::Geometry::GlobalCoordinate;
    using PrimaryVariables = GetPropType<TypeTag, Properties::PrimaryVariables>;
    using NumEqVector = Dumux::NumEqVector<PrimaryVariables>;
    using BoundaryTypes = Experimental::BoundaryTypes<PrimaryVariables::size()>;
    using GridIndexType = typename IndexTraits<GridView>::GridIndex;

    static constexpr int numEq = PrimaryVariables::size();
    static constexpr int radialIdx = 0;
    static constexpr int axialIdx = 1;
    using ConstraintInfo = DirichletConstraintInfo<numEq>;
    using ConstraintValues = Dune::FieldVector<Scalar, numEq>;
    using DirichletConstraintData = Dumux::DirichletConstraintData<ConstraintInfo, ConstraintValues, GridIndexType>;

public:
    AxisymmetricAnnulusProblem(std::shared_ptr<const GridGeometry> gridGeometry)
    : ParentType(gridGeometry)
    {
        youngsModulus_ = this->spatialParams().youngsModulus();
        poissonRatio_ = this->spatialParams().poissonRatio();
        const auto& lame = this->spatialParams().lameParamsAtPos(GlobalPosition(0.0));
        lambda_ = lame.lambda();
        mu_ = lame.mu();
        pressure_ = getParam<Scalar>("Problem.Pressure");

        const auto& bBoxMin = this->gridDiscretization().bBoxMin();
        const auto& bBoxMax = this->gridDiscretization().bBoxMax();
        innerRadius_ = bBoxMin[radialIdx];
        outerRadius_ = bBoxMax[radialIdx];
        bottom_ = bBoxMin[axialIdx];
        top_ = bBoxMax[axialIdx];
        eps_ = 1e-8*(outerRadius_ - innerRadius_);

        appendDirichletConstraints_();
    }

    /*!
     * \brief The first Piola-Kirchhoff stress
     *        \f$ \mathbf{P} = \mu (\mathbf{F} - \mathbf{F}^{-\top}) + \lambda \ln J \, \mathbf{F}^{-\top} \f$ of the compressible
     *        Neo-Hookean solid (hyperelastic model)
     * \param F the deformation gradient, 3x3 with the hoop stretch as entry (2, 2) for the rotational extrusion
     */
    template<class Tensor>
    Tensor firstPiolaKirchhoffStressTensor(const Tensor& F) const
    {
        using std::log;
        auto FinvT = F;
        FinvT.invert();
        FinvT = getTransposed(FinvT);
        Tensor P = F;
        P -= FinvT;
        P *= mu_;
        P.axpy(lambda_*log(F.determinant()), FinvT);
        return P;
    }

    template<class ElementVariables, class IpData>
    NumEqVector source(const ElementDiscretization&, const ElementVariables&, const IpData&) const
    { return NumEqVector(0.0); }

    BoundaryTypes boundaryTypesAtPos(const GlobalPosition& pos) const
    {
        BoundaryTypes values;
        if (onInnerFace_(pos))
            values.setAllFluxBoundary();
        return values;
    }

    //! The boundary term \f$ \mathbf{g} = -\mathbf{P}\mathbf{N} \f$ of the pressure on the inner face
    template<class ElementVariables, class FaceIpData>
    NumEqVector boundaryFlux(const ElementDiscretization&, const ElementVariables&, const FaceIpData& ipData) const
    {
        NumEqVector flux(0.0);
        if (onInnerFace_(ipData.global()))
            flux[radialIdx] = -pressure_;
        return flux;
    }

    const auto& constraints() const
    { return constraints_; }

    GlobalPosition exactDisplacement(const GlobalPosition& pos) const
    {
        const auto R = pos[radialIdx];
        const auto Ri2 = innerRadius_*innerRadius_;
        const auto Ro2 = outerRadius_*outerRadius_;
        const auto factor = (1.0 + poissonRatio_)*pressure_*Ri2/(youngsModulus_*(Ro2 - Ri2));
        return {factor*((1.0 - 2.0*poissonRatio_)*R + Ro2/R), 0.0};
    }

private:
    bool onInnerFace_(const GlobalPosition& pos) const
    { return pos[radialIdx] < innerRadius_ + eps_; }

    bool onTopOrBottomFace_(const GlobalPosition& pos) const
    { return pos[axialIdx] < bottom_ + eps_ || pos[axialIdx] > top_ - eps_; }

    void appendDirichletConstraints_()
    {
        appendBoundaryDirichletConstraints(
            constraints_, this->gridDiscretization(),
            [&](const auto&, const auto& boundaryFace, const auto&)
            {
                ConstraintInfo info;
                if (onTopOrBottomFace_(boundaryFace.center()))
                    info.set(axialIdx, axialIdx);
                return info;
            },
            [](const auto&, const auto&)
            { return PrimaryVariables(0.0); }
        );
    }

    Scalar youngsModulus_, poissonRatio_, lambda_, mu_, pressure_;
    Scalar innerRadius_, outerRadius_, bottom_, top_, eps_;
    std::vector<DirichletConstraintData> constraints_;
};

} // end namespace Dumux

namespace Dumux::Properties {

template<class TypeTag>
struct Problem<TypeTag, TTag::AxisymmetricSolidTest>
{ using type = AxisymmetricAnnulusProblem<TypeTag>; };

} // end namespace Dumux::Properties

#endif
