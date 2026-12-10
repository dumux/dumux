// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \brief Thick-walled cylinder under internal pressure in plane strain for the mixed displacement-pressure hyperelastic
 *        model, compared with the Lamé solution, see README.md.
 *
 * The boundary conditions are those of the single-field annulus. In the small-strain limit, the pressure is
 * \f$ p_s = \lambda \operatorname{tr}\boldsymbol{\varepsilon} = 2 \lambda A \f$ with the coefficient \f$ A \f$ of
 * \f$ u_R = A R + B/R \f$.
 */
#ifndef DUMUX_TEST_SOLIDMECHANICS_ROTATIONALEXTRUSION_ANNULUS_PROBLEM_VOLISO_HH
#define DUMUX_TEST_SOLIDMECHANICS_ROTATIONALEXTRUSION_ANNULUS_PROBLEM_VOLISO_HH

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

#include <test/solidmechanics/rotationalextrusion/properties_voliso.hh>

namespace Dumux {

//! The Lamé solution \f$ u_R = A R + B/R \f$ of the thick-walled cylinder in plane strain
template<class Scalar>
struct LameCylinderCoefficients
{
    LameCylinderCoefficients(Scalar youngsModulus, Scalar poissonRatio, Scalar pressure,
                             Scalar innerRadius, Scalar outerRadius)
    {
        const auto Ri2 = innerRadius*innerRadius;
        const auto Ro2 = outerRadius*outerRadius;
        const auto factor = (1.0 + poissonRatio)*pressure*Ri2/(youngsModulus*(Ro2 - Ri2));
        A = factor*(1.0 - 2.0*poissonRatio);
        B = factor*Ro2;
    }

    Scalar A, B;
};

template<class TypeTag>
class AxisymmetricVolIsoAnnulusMomentumProblem : public Experimental::ProblemWithSpatialParams<TypeTag>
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
    using CouplingManager = GetPropType<TypeTag, Properties::CouplingManager>;

    static constexpr int numEq = PrimaryVariables::size();
    static constexpr int radialIdx = 0;
    static constexpr int axialIdx = 1;
    using ConstraintInfo = DirichletConstraintInfo<numEq>;
    using ConstraintValues = Dune::FieldVector<Scalar, numEq>;
    using DirichletConstraintData = Dumux::DirichletConstraintData<ConstraintInfo, ConstraintValues, GridIndexType>;

public:
    AxisymmetricVolIsoAnnulusMomentumProblem(std::shared_ptr<const GridGeometry> gridGeometry,
                                             std::shared_ptr<CouplingManager> couplingManager)
    : ParentType(gridGeometry)
    , couplingManager_(couplingManager)
    {
        mu_ = this->spatialParams().lameParamsAtPos(GlobalPosition(0.0)).mu();
        pressure_ = getParam<Scalar>("Problem.Pressure");

        const auto& bBoxMin = this->gridDiscretization().bBoxMin();
        const auto& bBoxMax = this->gridDiscretization().bBoxMax();
        innerRadius_ = bBoxMin[radialIdx];
        bottom_ = bBoxMin[axialIdx];
        top_ = bBoxMax[axialIdx];
        eps_ = 1e-8*(bBoxMax[radialIdx] - innerRadius_);

        appendDirichletConstraints_();
    }

    const CouplingManager& couplingManager() const
    { return *couplingManager_; }

    /*!
     * \brief The stress \f$ \mu (\mathbf{F} - \mathbf{F}^{-\top}) \f$ of the energy
     *        \f$ \frac{\mu}{2}(\operatorname{tr}\mathbf{C} - 3 - 2\ln J) + \frac{\lambda}{2}(J - 1)^2 \f$ without its
     *        volumetric part \f$ p_s J \mathbf{F}^{-\top} \f$
     * \param F the deformation gradient, 3x3 with the hoop stretch as entry (2, 2) for the rotational extrusion
     */
    template<class Tensor, class Position>
    Tensor isochoricFirstPiolaKirchhoffStressTensor(const Tensor& F, const ElementDiscretization&, const Position&) const
    {
        auto FinvT = F;
        FinvT.invert();
        FinvT = getTransposed(FinvT);
        Tensor P = F;
        P -= FinvT;
        P *= mu_;
        return P;
    }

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
        const auto& sp = this->spatialParams();
        const LameCylinderCoefficients<Scalar> lame(sp.youngsModulus(), sp.poissonRatio(), pressure_,
                                                    innerRadius_, this->gridDiscretization().bBoxMax()[radialIdx]);
        return {lame.A*pos[radialIdx] + lame.B/pos[radialIdx], 0.0};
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

    std::shared_ptr<CouplingManager> couplingManager_;
    Scalar mu_, pressure_, innerRadius_, bottom_, top_, eps_;
    std::vector<DirichletConstraintData> constraints_;
};

template<class TypeTag>
class AxisymmetricVolIsoAnnulusPressureProblem : public Experimental::ProblemWithSpatialParams<TypeTag>
{
    using ParentType = Experimental::ProblemWithSpatialParams<TypeTag>;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using GridGeometry = GetPropType<TypeTag, Properties::GridGeometry>;
    using GlobalPosition = typename GridGeometry::GridView::template Codim<0>::Entity::Geometry::GlobalCoordinate;
    using CouplingManager = GetPropType<TypeTag, Properties::CouplingManager>;

public:
    AxisymmetricVolIsoAnnulusPressureProblem(std::shared_ptr<const GridGeometry> gridGeometry,
                                             std::shared_ptr<CouplingManager> couplingManager)
    : ParentType(gridGeometry)
    , couplingManager_(couplingManager)
    {
        lambda_ = this->spatialParams().lameParamsAtPos(GlobalPosition(0.0)).lambda();
    }

    const CouplingManager& couplingManager() const
    { return *couplingManager_; }

    //! The pressure \f$ p_s = \lambda (J - 1) \f$ of the volumetric energy \f$ \frac{\lambda}{2}(J - 1)^2 \f$
    Scalar volumetricPressure(Scalar J) const
    { return lambda_*(J - 1.0); }

    Scalar exactPressure() const
    {
        const auto& sp = this->spatialParams();
        const auto& gridDisc = this->gridDiscretization();
        const LameCylinderCoefficients<Scalar> lame(sp.youngsModulus(), sp.poissonRatio(), getParam<Scalar>("Problem.Pressure"),
                                                    gridDisc.bBoxMin()[0], gridDisc.bBoxMax()[0]);
        return 2.0*lambda_*lame.A;
    }

private:
    std::shared_ptr<CouplingManager> couplingManager_;
    Scalar lambda_;
};

} // end namespace Dumux

namespace Dumux::Properties {

template<class TypeTag>
struct Problem<TypeTag, TTag::AxisymmetricVolIsoMomentum>
{ using type = AxisymmetricVolIsoAnnulusMomentumProblem<TypeTag>; };

template<class TypeTag>
struct Problem<TypeTag, TTag::AxisymmetricVolIsoPressure>
{ using type = AxisymmetricVolIsoAnnulusPressureProblem<TypeTag>; };

} // end namespace Dumux::Properties

#endif
