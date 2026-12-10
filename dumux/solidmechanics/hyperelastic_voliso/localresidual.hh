// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \ingroup HyperelasticVolIso
 * \brief Local residuals for the volumetric-isochoric split hyperelastic mixed
 *        \f$ \mathbf{d} \f$–\f$ p_s \f$ model.
 *
 * Two local residual classes are provided:
 *
 * - `HyperelasticVolIsoMomentumLocalResidual`: Momentum equation
 *   \f[ -\nabla_X \cdot \mathbf{P} = \mathbf{f}, \quad
 *       \mathbf{P} = \mathbf{P}_\text{iso}(\mathbf{F}) + p_s J \mathbf{F}^{-\top}, \f]
 *   where the problem supplies the isochoric stress \f$ \mathbf{P}_\text{iso} \f$.
 *
 * - `HyperelasticVolIsoPressureLocalResidual`: Algebraic pressure constraint
 *   \f[ p_s^{\mathrm{eq}}(J) - p_s = 0 \f]
 *   where \f$ p_s^{\mathrm{eq}}(J) \f$ is supplied by `problem.volumetricPressure(J)`.
 */
#ifndef DUMUX_SOLIDMECHANICS_HYPERELASTIC_VOLISO_LOCAL_RESIDUAL_HH
#define DUMUX_SOLIDMECHANICS_HYPERELASTIC_VOLISO_LOCAL_RESIDUAL_HH

#include <type_traits>
#include <vector>

#include <dune/common/fmatrix.hh>
#include <dune/common/fvector.hh>

#include <dumux/common/properties.hh>
#include <dumux/common/numeqvector.hh>
#include <dumux/common/typetraits/localdofs_.hh>
#include <dumux/discretization/defaultlocaloperator.hh>
#include <dumux/discretization/extrusion.hh>
#include <dumux/discretization/cvfe/quadraturerules.hh>
#include <dumux/discretization/fem/interpolationpointdata.hh>

namespace Dumux {

/*!
 * \ingroup HyperelasticVolIso
 * \brief Momentum local residual for the mixed \f$ \mathbf{d} \f$–\f$ p_s \f$ hyperelastic model.
 *
 * Assembles \f$ -\nabla_X \cdot \mathbf{P} = \mathbf{f} \f$ with the first Piola–Kirchhoff stress
 * \f[ \mathbf{P} = \mathbf{P}_\text{iso}(\mathbf{F}) + p\, J\, \mathbf{F}^{-\top}. \f]
 * The problem supplies \f$ \mathbf{P}_\text{iso} \f$ through
 * `isochoricFirstPiolaKirchhoffStressTensor(F, elemDisc, ipGlobal)` and the body force
 * \f$ \mathbf{f} \f$ through `source`. The scalar \f$ p \f$ is `volumetricStressPressure`, here the
 * pressure \f$ p_s \f$ of the pressure subdomain; derived residuals may add further pressures.
 * The residual is quasi-static (no storage term).
 *
 * With a rotational extrusion of a 2D grid (`RotationalExtrusion<radAx>`, axisymmetric and torsion-free), the
 * grid is the meridian plane with the reference radius \f$ R \f$ as coordinate `radAx` and the axis at
 * \f$ R = 0 \f$. The deformation gradient is 3x3, with the hoop stretch \f$ F_{\Theta\Theta} = 1 + d_R/R \f$ as
 * entry (2, 2), the problem's isochoric stress receives this 3x3 \f$ \mathbf{F} \f$ and returns the 3x3 stress,
 * and \f$ J \f$ and \f$ \mathbf{F}^{-\top} \f$ of the volumetric stress are those of the 3x3 tensor. The hoop
 * stress \f$ P_{\Theta\Theta} \f$ enters the radial balance as a body force
 * \f$ -P_{\Theta\Theta}/R \, \mathbf{e}_R \f$ in the control volume integral and as
 * \f$ \int P_{\Theta\Theta} w_R / R \f$ in the Galerkin terms. No quadrature point may lie on the axis.
 */
template<class TypeTag>
class HyperelasticVolIsoMomentumLocalResidual : public DiscretizationDefaultLocalOperator<TypeTag>
{
    using ParentType = DiscretizationDefaultLocalOperator<TypeTag>;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using Problem = GetPropType<TypeTag, Properties::Problem>;
    using NumEqVector = Dumux::NumEqVector<GetPropType<TypeTag, Properties::PrimaryVariables>>;
    using GridDiscretization = GetPropType<TypeTag, Properties::GridGeometry>;
    using ElementDiscretization = typename GridDiscretization::LocalView;
    using GridView = typename GridDiscretization::GridView;
    using Indices = typename GetPropType<TypeTag, Properties::ModelTraits>::Indices;
    using Element = typename GridView::template Codim<0>::Entity;
    static constexpr int dim = GridView::dimension;

    using Extrusion = Extrusion_t<GridDiscretization>;
    static constexpr bool isAxisymmetric = dim == 2 && isRotationalExtrusion<Extrusion>;
    static_assert(dim == 2 || !isRotationalExtrusion<Extrusion>, "Rotational extrusion is only implemented for 2D grids");
    static_assert(!std::is_same_v<Extrusion, SphericalExtrusion>, "Spherical extrusion is not implemented");

    //! The deformation gradient and the stress: 3x3 for a rotational extrusion, the hoop entry is (2, 2)
    static constexpr int tensorSize = isAxisymmetric ? 3 : dim;
    using Tensor = Dune::FieldMatrix<Scalar, tensorSize, tensorSize>;

    using GridVariables = GetPropType<TypeTag, Properties::GridVariables>;
    using ElementVariables = typename GridVariables::GridVariablesCache::LocalView;

public:
    using ParentType::ParentType;
    using ElementResidualVector = typename ParentType::ElementResidualVector;

    NumEqVector storageIntegral(const ElementDiscretization&, const ElementVariables&,
                                const auto&, bool) const
    { return NumEqVector(0.0); }

    //! Body force over a control volume, minus the hoop stress term for a rotational extrusion
    template<class SubControlVolume>
    NumEqVector sourceIntegral(const ElementDiscretization& elemDisc,
                               const ElementVariables& elemVars,
                               const SubControlVolume& scv) const
    {
        NumEqVector source = ParentType::sourceIntegral(elemDisc, elemVars, scv);
        if constexpr (isAxisymmetric)
        {
            const auto& problem = this->asImp().problem();
            using LocalBasis = std::decay_t<decltype(elemDisc.feLocalBasis())>;
            using ShapeData = FEInterpolationPointData<typename Element::Geometry::GlobalCoordinate, LocalBasis>;
            for (const auto& qpData : CVFE::quadratureRule(elemDisc, scv))
            {
                const auto& ipData = qpData.ipData();
                const ShapeData shapeData(elemDisc.elementGeometry(), ipData.local(), ipData.global(), elemDisc.feLocalBasis());
                const auto F = deformationGradient_(elemDisc, elemVars, shapeData, ipData);
                const auto P = firstPiolaKirchhoffStressTensor_(problem, F, elemDisc, ipData);
                // Axisymmetric problems: the hoop stress P[2][2] acts as a body force in the radial direction (x or y)
                source[Indices::momentum(Extrusion::radialAxis)] -= qpData.weight()*P[2][2]/ipData.global()[Extrusion::radialAxis];
            }
        }
        return source;
    }

    //! FE contributions of stress divergence and body force (and the hoop stress for a rotational extrusion) for non-CV dofs (e.g. PQ2 hybrid)
    void addToElementFluxAndSourceResidual(ElementResidualVector& residual,
                                           const Problem& problem,
                                           const auto& element,
                                           const ElementDiscretization& elemDisc,
                                           const ElementVariables& elemVars) const
    {
        if constexpr (Dumux::Detail::LocalDofs::hasNonCVLocalDofsInterface<ElementDiscretization>())
        {
            if (nonCVLocalDofs(elemDisc).empty())
                return;

            for (const auto& qpData : CVFE::quadratureRule(elemDisc, element))
            {
                const auto& ipData = qpData.ipData();
                const auto& ipCache = cache(elemVars, ipData);

                const auto F = deformationGradient_(elemDisc, elemVars, ipCache, ipData);
                const auto P = firstPiolaKirchhoffStressTensor_(problem, F, elemDisc, ipData);
                const auto f = problem.source(elemDisc, elemVars, ipData);
                const auto& shapeValues = ipCache.shapeValues();

                for (const auto& nonCVdof : nonCVLocalDofs(elemDisc))
                {
                    const auto idx = nonCVdof.index();
                    for (int i = 0; i < dim; ++i)
                    {
                        for (int j = 0; j < dim; ++j)
                            residual[idx][Indices::momentum(i)] += P[i][j] * ipCache.gradN(idx)[j] * qpData.weight();
                        residual[idx][Indices::momentum(i)] -= f[Indices::momentum(i)] * shapeValues[idx][0] * qpData.weight();
                    }
                    // Axisymmetric problems: the hoop stress P[2][2] tested with w_R/R, the radial direction R is x or y
                    if constexpr (isAxisymmetric)
                        residual[idx][Indices::momentum(Extrusion::radialAxis)]
                            += P[2][2] * shapeValues[idx][0] / ipData.global()[Extrusion::radialAxis] * qpData.weight();
                }
            }
        }
    }

    //! Interior flux integral: \f$ -\int \mathbf{P} \cdot \mathbf{n} \, \mathrm{d}A \f$
    template<class SubControlVolumeFace>
    NumEqVector fluxIntegral(const ElementDiscretization& elemDisc,
                             const ElementVariables& elemVars,
                             const SubControlVolumeFace& scvf) const
    {
        const auto& problem = this->asImp().problem();
        const auto& n = scvf.unitOuterNormal();
        NumEqVector f(0.0);

        for (const auto& qpData : CVFE::quadratureRule(elemDisc, scvf))
        {
            const auto& ipData = qpData.ipData();
            const auto F = deformationGradient_(elemDisc, elemVars, cache(elemVars, ipData), ipData);
            const auto P = firstPiolaKirchhoffStressTensor_(problem, F, elemDisc, ipData);

            for (int i = 0; i < dim; ++i)
                for (int j = 0; j < dim; ++j)
                    f[Indices::momentum(i)] -= P[i][j] * n[j] * qpData.weight();
        }
        return f;
    }

    //! The scalar \f$ p \f$ of the volumetric stress \f$ p J \mathbf{F}^{-\top} \f$
    template<class IpData>
    Scalar volumetricStressPressure(const Problem& problem,
                                    const ElementDiscretization& elemDisc,
                                    const IpData& ipData) const
    { return problem.couplingManager().pressure(elemDisc, ipData); }

private:
    template<class ShapeData, class IpData>
    Tensor deformationGradient_(const ElementDiscretization& elemDisc,
                                const ElementVariables& elemVars,
                                const ShapeData& shapeData,
                                const IpData& ipData) const
    {
        Tensor F(0.0);
        for (const auto& localDof : localDofs(elemDisc))
        {
            const auto idx = localDof.index();
            for (int i = 0; i < dim; ++i)
                for (int j = 0; j < dim; ++j)
                    F[i][j] += elemVars[localDof].displacement(i)*shapeData.gradN(idx)[j];
            // Axisymmetric problems: the hoop stretch 1 + d_R/R is always F[2][2], the radial direction R is x or y
            if constexpr (isAxisymmetric)
                F[2][2] += shapeData.shapeValues()[idx][0]*elemVars[localDof].displacement(Extrusion::radialAxis);
        }
        if constexpr (isAxisymmetric)
            F[2][2] /= ipData.global()[Extrusion::radialAxis];
        for (int i = 0; i < tensorSize; ++i)
            F[i][i] += 1.0;
        return F;
    }

    template<class IpData>
    Tensor firstPiolaKirchhoffStressTensor_(const Problem& problem,
                                            const Tensor& F,
                                            const ElementDiscretization& elemDisc,
                                            const IpData& ipData) const
    {
        auto P = problem.isochoricFirstPiolaKirchhoffStressTensor(F, elemDisc, ipData.global());

        Tensor Finv(F);
        Finv.invert();
        const Scalar pJ = this->asImp().volumetricStressPressure(problem, elemDisc, ipData)*F.determinant();
        for (int i = 0; i < tensorSize; ++i)
            for (int j = 0; j < tensorSize; ++j)
                P[i][j] += pJ*Finv[j][i];

        return P;
    }
};

/*!
 * \ingroup HyperelasticVolIso
 * \brief Pressure local residual for the mixed \f$ \mathbf{d} \f$–\f$ p_s \f$ hyperelastic model.
 *
 * Enforces the algebraic pressure constraint
 * \f[ p_s^{\mathrm{eq}}(J) - p_s = 0 \f]
 * averaged over each SCV. The equilibrium pressure \f$ p_s^{\mathrm{eq}}(J) \f$
 * is supplied by the pressure problem via `problem.volumetricPressure(J)`.
 */
template<class TypeTag>
class HyperelasticVolIsoPressureLocalResidual : public DiscretizationDefaultLocalOperator<TypeTag>
{
    using ParentType = DiscretizationDefaultLocalOperator<TypeTag>;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using Problem = GetPropType<TypeTag, Properties::Problem>;
    using NumEqVector = Dumux::NumEqVector<GetPropType<TypeTag, Properties::PrimaryVariables>>;
    using GridDiscretization = GetPropType<TypeTag, Properties::GridGeometry>;
    using ElementDiscretization = typename GridDiscretization::LocalView;

    using GridVariables = GetPropType<TypeTag, Properties::GridVariables>;
    using ElementVariables = typename GridVariables::GridVariablesCache::LocalView;

public:
    using ParentType::ParentType;
    using ElementResidualVector = typename ParentType::ElementResidualVector;

    NumEqVector storageIntegral(const ElementDiscretization&, const ElementVariables&,
                                const auto&, bool) const
    { return NumEqVector(0.0); }

    NumEqVector fluxIntegral(const ElementDiscretization&, const ElementVariables&,
                             const auto&) const
    { return NumEqVector(0.0); }

    /*!
     * \brief Pressure constraint integrated over an SCV.
     *
     * Returns \f$ -(p_s^{\mathrm{eq}}(\bar J) - p_s) \f$ (negated because
     * `evalSource` subtracts the source, so the residual contribution is
     * \f$ p_s^{\mathrm{eq}} - p_s = 0 \f$ at equilibrium).
     */
    NumEqVector sourceIntegral(const ElementDiscretization& elemDisc,
                               const ElementVariables& elemVars,
                               const auto& scv) const
    {
        NumEqVector source(0.0);

        const auto& problem = this->asImp().problem();
        const auto& localBasis = elemDisc.gridDiscretization().feCache().get(elemDisc.element().type()).localBasis();
        std::vector< Dune::FieldVector<Scalar, 1> > shapeValues;

        for (const auto& qpData : CVFE::quadratureRule(elemDisc, scv, QuadratureRules::DuneQuadrature<3>{}))
        {
            const auto F = problem.couplingManager().deformationGradient(elemDisc, qpData.ipData());
            const Scalar J = F.determinant();
            const Scalar psEq = problem.volumetricPressure(J);

            localBasis.evaluateFunction(qpData.ipData().local(), shapeValues);
            Scalar ps = 0.0;
            for (const auto& localDof : localDofs(elemDisc))
                ps += elemVars[localDof].pressure() * shapeValues[localDof.index()][0];

            source[0] -= (psEq - ps) * qpData.weight();
        }

        return source;
    }

    /*!
     * \brief FE contributions for non-CV DOFs.
     */
    void addToElementFluxAndSourceResidual(ElementResidualVector& residual,
                                           const Problem& problem,
                                           const auto& element,
                                           const ElementDiscretization& elemDisc,
                                           const ElementVariables& elemVars) const
    {
        if constexpr (Dumux::Detail::LocalDofs::hasNonCVLocalDofsInterface<ElementDiscretization>())
        {
            if (nonCVLocalDofs(elemDisc).empty())
                return;

            const auto& problem = this->asImp().problem();
            const auto& localBasis = elemDisc.gridDiscretization().feCache().get(elemDisc.element().type()).localBasis();
            std::vector< Dune::FieldVector<Scalar, 1> > shapeValues;

            for (const auto& qpData : CVFE::quadratureRule(elemDisc, element, QuadratureRules::DuneQuadrature<3>{}))
            {
                const auto F = problem.couplingManager().deformationGradient(elemDisc, qpData.ipData());
                const Scalar J = F.determinant();
                const Scalar psEq = problem.volumetricPressure(J);

                localBasis.evaluateFunction(qpData.ipData().local(), shapeValues);
                Scalar ps = 0.0;
                for (const auto& localDof : localDofs(elemDisc))
                    ps += elemVars[localDof].pressure() * shapeValues[localDof.index()][0];

                for (const auto& nonCVdof : nonCVLocalDofs(elemDisc))
                {
                    const auto idx = nonCVdof.index();
                    residual[idx][0] -= (psEq - ps) * shapeValues[idx][0] * qpData.weight();
                }
            }

        }
    }

};

} // end namespace Dumux
#endif
