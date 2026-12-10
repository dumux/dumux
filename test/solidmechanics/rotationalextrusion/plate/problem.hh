// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \brief Clamped circular plate resolved through its thickness, the meridian rectangle \f$ [0, R_p] \times [-t/2, t/2] \f$
 *        (x = R, y = Z) compared with the Mindlin-Reissner plate, see README.md.
 *
 * The load F per area acts on the top face in \f$ -z \f$, the edge face \f$ R = R_p \f$ is clamped (\f$ \mathbf{u} = 0 \f$),
 * \f$ u_R = 0 \f$ holds on the axis, and the bottom face is traction-free.
 */
#ifndef DUMUX_TEST_SOLIDMECHANICS_ROTATIONALEXTRUSION_PLATE_PROBLEM_HH
#define DUMUX_TEST_SOLIDMECHANICS_ROTATIONALEXTRUSION_PLATE_PROBLEM_HH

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
class AxisymmetricPlateProblem : public Experimental::ProblemWithSpatialParams<TypeTag>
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
    AxisymmetricPlateProblem(std::shared_ptr<const GridGeometry> gridGeometry)
    : ParentType(gridGeometry)
    {
        youngsModulus_ = this->spatialParams().youngsModulus();
        poissonRatio_ = this->spatialParams().poissonRatio();
        const auto& lame = this->spatialParams().lameParamsAtPos(GlobalPosition(0.0));
        lambda_ = lame.lambda();
        mu_ = lame.mu();
        load_ = getParam<Scalar>("Problem.Force");

        const auto& bBoxMin = this->gridDiscretization().bBoxMin();
        const auto& bBoxMax = this->gridDiscretization().bBoxMax();
        radius_ = bBoxMax[radialIdx];
        bottom_ = bBoxMin[axialIdx];
        top_ = bBoxMax[axialIdx];
        eps_ = 1e-8*radius_;
        if (bBoxMin[radialIdx] > eps_)
            DUNE_THROW(Dune::InvalidStateException, "The plate has to start at the axis R = 0");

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
        if (onTopFace_(pos))
            values.setAllFluxBoundary();
        return values;
    }

    //! The boundary term \f$ \mathbf{g} = -\mathbf{P}\mathbf{N} \f$ of the load on the top face
    template<class ElementVariables, class FaceIpData>
    NumEqVector boundaryFlux(const ElementDiscretization&, const ElementVariables&, const FaceIpData& ipData) const
    {
        NumEqVector flux(0.0);
        if (onTopFace_(ipData.global()))
            flux[axialIdx] = load_;
        return flux;
    }

    const auto& constraints() const
    { return constraints_; }

    /*!
     * \brief The Mindlin-Reissner midplane deflection of the clamped plate (shear correction factor 5/6)
     * \f[ w(R) = -\frac{F R_p^4}{64 D} (1 - \xi^2) \left[ (1 - \xi^2) + \frac{8}{\kappa} \frac{t^2/R_p^2}{3(1-\nu)} \right],
     *     \quad \xi = R/R_p, \quad D = \frac{E t^3}{12 (1 - \nu^2)} \f]
     */
    Scalar plateDeflection(const Scalar R) const
    {
        const auto t = thickness();
        const auto nu = poissonRatio_;
        const auto D = youngsModulus_*t*t*t/(12.0*(1.0 - nu*nu));
        const auto kappa = 5.0/6.0;
        const auto xi = R/radius_;
        const auto xt = t/radius_;
        return -load_*radius_*radius_*radius_*radius_/(64.0*D)*(1.0 - xi*xi)
               *((1.0 - xi*xi) + 8.0*xt*xt/(3.0*kappa*(1.0 - nu)));
    }

    Scalar plateRadius() const
    { return radius_; }

    Scalar thickness() const
    { return top_ - bottom_; }

    Scalar midplane() const
    { return 0.5*(bottom_ + top_); }

private:
    bool onTopFace_(const GlobalPosition& pos) const
    { return pos[axialIdx] > top_ - eps_; }

    bool onAxis_(const GlobalPosition& pos) const
    { return pos[radialIdx] < eps_; }

    bool onEdgeFace_(const GlobalPosition& pos) const
    { return pos[radialIdx] > radius_ - eps_; }

    void appendDirichletConstraints_()
    {
        appendBoundaryDirichletConstraints(
            constraints_, this->gridDiscretization(),
            [&](const auto&, const auto& boundaryFace, const auto&)
            {
                ConstraintInfo info;
                const auto& pos = boundaryFace.center();
                if (onAxis_(pos))
                    info.set(radialIdx, radialIdx);
                else if (onEdgeFace_(pos))
                {
                    info.set(radialIdx, radialIdx);
                    info.set(axialIdx, axialIdx);
                }
                return info;
            },
            [](const auto&, const auto&)
            { return PrimaryVariables(0.0); }
        );
    }

    Scalar youngsModulus_, poissonRatio_, lambda_, mu_, load_;
    Scalar radius_, bottom_, top_, eps_;
    std::vector<DirichletConstraintData> constraints_;
};

} // end namespace Dumux

namespace Dumux::Properties {

template<class TypeTag>
struct Problem<TypeTag, TTag::AxisymmetricSolidTest>
{ using type = AxisymmetricPlateProblem<TypeTag>; };

} // end namespace Dumux::Properties

#endif
