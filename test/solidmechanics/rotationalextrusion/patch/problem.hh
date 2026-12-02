// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \brief Homogeneous axisymmetric patch test in the meridian plane (x = R, y = Z), see README.md.
 *
 * The exact displacement \f$ u_R = \varepsilon_R R \f$, \f$ u_Z = \varepsilon_Z Z \f$ is prescribed on all boundaries except
 * the axis, where only \f$ u_R = 0 \f$ holds. The deformation gradient is constant with \f$ F_{RR} = F_{\Theta\Theta} \f$,
 * so the stress is constant with \f$ P_{RR} = P_{\Theta\Theta} \f$ and the state is in equilibrium only with the hoop terms.
 */
#ifndef DUMUX_TEST_SOLIDMECHANICS_ROTATIONALEXTRUSION_PATCH_PROBLEM_HH
#define DUMUX_TEST_SOLIDMECHANICS_ROTATIONALEXTRUSION_PATCH_PROBLEM_HH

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

#include <test/solidmechanics/rotationalextrusion/properties.hh>

namespace Dumux {

template<class TypeTag>
class AxisymmetricPatchProblem : public Experimental::ProblemWithSpatialParams<TypeTag>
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
    AxisymmetricPatchProblem(std::shared_ptr<const GridGeometry> gridGeometry)
    : ParentType(gridGeometry)
    {
        const auto& lame = this->spatialParams().lameParamsAtPos(GlobalPosition(0.0));
        lambda_ = lame.lambda();
        mu_ = lame.mu();
        radialStrain_ = getParam<Scalar>("Problem.RadialStrain");
        axialStrain_ = getParam<Scalar>("Problem.AxialStrain");

        const auto& bBoxMin = this->gridDiscretization().bBoxMin();
        eps_ = 1e-8*(this->gridDiscretization().bBoxMax()[radialIdx] - bBoxMin[radialIdx]);
        if (bBoxMin[radialIdx] > eps_)
            DUNE_THROW(Dune::InvalidStateException, "The patch has to start at the axis R = 0");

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

    BoundaryTypes boundaryTypesAtPos(const GlobalPosition&) const
    { return BoundaryTypes(); }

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

    Scalar lambda_, mu_, radialStrain_, axialStrain_, eps_;
    std::vector<DirichletConstraintData> constraints_;
};

} // end namespace Dumux

namespace Dumux::Properties {

template<class TypeTag>
struct Problem<TypeTag, TTag::AxisymmetricSolidTest>
{ using type = AxisymmetricPatchProblem<TypeTag>; };

} // end namespace Dumux::Properties

#endif
