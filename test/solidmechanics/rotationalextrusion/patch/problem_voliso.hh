// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \brief Homogeneous axisymmetric patch test of the mixed displacement-pressure hyperelastic model in the meridian plane
 *        (x = R, y = Z), see README.md.
 *
 * The boundary conditions are those of the single-field patch test. The exact pressure is
 * \f$ p_s = \lambda (J - 1) \f$ with \f$ J = (1 + \varepsilon_R)^2 (1 + \varepsilon_Z) \f$, which contains the hoop stretch.
 */
#ifndef DUMUX_TEST_SOLIDMECHANICS_ROTATIONALEXTRUSION_PATCH_PROBLEM_VOLISO_HH
#define DUMUX_TEST_SOLIDMECHANICS_ROTATIONALEXTRUSION_PATCH_PROBLEM_VOLISO_HH

#include <cmath>
#include <memory>
#include <vector>

#include <dune/common/exceptions.hh>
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

template<class TypeTag>
class AxisymmetricVolIsoPatchMomentumProblem : public Experimental::ProblemWithSpatialParams<TypeTag>
{
    using ParentType = Experimental::ProblemWithSpatialParams<TypeTag>;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using GridGeometry = GetPropType<TypeTag, Properties::GridGeometry>;
    using GridView = typename GridGeometry::GridView;
    using GlobalPosition = typename GridView::template Codim<0>::Entity::Geometry::GlobalCoordinate;
    using PrimaryVariables = GetPropType<TypeTag, Properties::PrimaryVariables>;
    using GridIndexType = typename IndexTraits<GridView>::GridIndex;
    using CouplingManager = GetPropType<TypeTag, Properties::CouplingManager>;

    static constexpr int numEq = PrimaryVariables::size();
    static constexpr int radialIdx = 0;
    static constexpr int axialIdx = 1;
    using ConstraintInfo = DirichletConstraintInfo<numEq>;
    using ConstraintValues = Dune::FieldVector<Scalar, numEq>;
    using DirichletConstraintData = Dumux::DirichletConstraintData<ConstraintInfo, ConstraintValues, GridIndexType>;

public:
    AxisymmetricVolIsoPatchMomentumProblem(std::shared_ptr<const GridGeometry> gridGeometry,
                                           std::shared_ptr<CouplingManager> couplingManager)
    : ParentType(gridGeometry)
    , couplingManager_(couplingManager)
    {
        mu_ = this->spatialParams().lameParamsAtPos(GlobalPosition(0.0)).mu();
        radialStrain_ = getParam<Scalar>("Problem.RadialStrain");
        axialStrain_ = getParam<Scalar>("Problem.AxialStrain");

        const auto& bBoxMin = this->gridDiscretization().bBoxMin();
        eps_ = 1e-8*(this->gridDiscretization().bBoxMax()[radialIdx] - bBoxMin[radialIdx]);
        if (bBoxMin[radialIdx] > eps_)
            DUNE_THROW(Dune::InvalidStateException, "The patch has to start at the axis R = 0");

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
    template<class Tensor, class ElementDiscretization, class Position>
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

    const auto& constraints() const
    { return constraints_; }

    GlobalPosition exactDisplacement(const GlobalPosition& pos) const
    { return {radialStrain_*pos[radialIdx], axialStrain_*pos[axialIdx]}; }

    Scalar strainScale() const
    {
        using std::abs; using std::max;
        return max(abs(radialStrain_), abs(axialStrain_));
    }

private:
    bool onAxis_(const GlobalPosition& pos) const
    { return pos[radialIdx] < eps_; }

    void appendDirichletConstraints_()
    {
        appendBoundaryDirichletConstraints(
            constraints_, this->gridDiscretization(),
            [&](const auto&, const auto& boundaryFace, const auto&)
            {
                ConstraintInfo info;
                info.set(radialIdx, radialIdx);
                if (!onAxis_(boundaryFace.center()))
                    info.set(axialIdx, axialIdx);
                return info;
            },
            [&](const auto& elemDisc, const auto& localDof)
            {
                const auto u = exactDisplacement(ipData(elemDisc, localDof).global());
                PrimaryVariables values(0.0);
                values[radialIdx] = u[radialIdx];
                values[axialIdx] = u[axialIdx];
                return values;
            }
        );
    }

    std::shared_ptr<CouplingManager> couplingManager_;
    Scalar mu_, radialStrain_, axialStrain_, eps_;
    std::vector<DirichletConstraintData> constraints_;
};

template<class TypeTag>
class AxisymmetricVolIsoPatchPressureProblem : public Experimental::ProblemWithSpatialParams<TypeTag>
{
    using ParentType = Experimental::ProblemWithSpatialParams<TypeTag>;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using GridGeometry = GetPropType<TypeTag, Properties::GridGeometry>;
    using GlobalPosition = typename GridGeometry::GridView::template Codim<0>::Entity::Geometry::GlobalCoordinate;
    using CouplingManager = GetPropType<TypeTag, Properties::CouplingManager>;

public:
    AxisymmetricVolIsoPatchPressureProblem(std::shared_ptr<const GridGeometry> gridGeometry,
                                           std::shared_ptr<CouplingManager> couplingManager)
    : ParentType(gridGeometry)
    , couplingManager_(couplingManager)
    {
        lambda_ = this->spatialParams().lameParamsAtPos(GlobalPosition(0.0)).lambda();
        radialStrain_ = getParam<Scalar>("Problem.RadialStrain");
        axialStrain_ = getParam<Scalar>("Problem.AxialStrain");
    }

    const CouplingManager& couplingManager() const
    { return *couplingManager_; }

    //! The pressure \f$ p_s = \lambda (J - 1) \f$ of the volumetric energy \f$ \frac{\lambda}{2}(J - 1)^2 \f$
    Scalar volumetricPressure(Scalar J) const
    { return lambda_*(J - 1.0); }

    Scalar exactPressure() const
    { return volumetricPressure((1.0 + radialStrain_)*(1.0 + radialStrain_)*(1.0 + axialStrain_)); }

private:
    std::shared_ptr<CouplingManager> couplingManager_;
    Scalar lambda_, radialStrain_, axialStrain_;
};

} // end namespace Dumux

namespace Dumux::Properties {

template<class TypeTag>
struct Problem<TypeTag, TTag::AxisymmetricVolIsoMomentum>
{ using type = AxisymmetricVolIsoPatchMomentumProblem<TypeTag>; };

template<class TypeTag>
struct Problem<TypeTag, TTag::AxisymmetricVolIsoPressure>
{ using type = AxisymmetricVolIsoPatchPressureProblem<TypeTag>; };

} // end namespace Dumux::Properties

#endif
