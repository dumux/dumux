// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \ingroup Plate
 * \brief Assembly of one sub-problem of a hybrid plate from its flux
 */
#ifndef DUMUX_PLATE_HYBRID_LOCAL_RESIDUAL_HH
#define DUMUX_PLATE_HYBRID_LOCAL_RESIDUAL_HH

#include <dumux/common/properties.hh>
#include <dumux/common/numeqvector.hh>
#include <dumux/common/typetraits/localdofs_.hh>
#include <dumux/assembly/cvfelocalresidual_.hh>
#include <dumux/discretization/concepts.hh>
#include <dumux/discretization/defaultlocaloperator.hh>
#include <dumux/discretization/cvfe/quadraturerules.hh>

namespace Dumux {

/*!
 * \ingroup Plate
 * \brief Assembly of one sub-problem of a hybrid plate from its flux
 *
 * Every equation of the plate is a balance \f$ \nabla\cdot\mathbf{j} = s \f$ with a flux
 * \f$ \mathbf{j} \f$ given by the implementation for each equation (a row of `flux`). Degrees
 * of freedom with a control volume get the balance over it, \f$ \int_{\partial V}\mathbf{j}\cdot\mathbf{n}
 * - \int_V s \f$; all others the Galerkin row \f$ -\int\mathbf{j}\cdot\nabla v + \int_\Gamma g\,v
 * - \int s\,v \f$. On boundary faces with a flux condition the normal flux is
 * \f$ g = g_0 + g_p \f$: the natural part \f$ g_0 \f$ of the model and \f$ g_p \f$ given by
 * the problem's `boundaryFlux`.
 *
 * The implementation provides `elementContext` (whatever its flux needs on one element),
 * `flux(context, ipData)` and `naturalBoundaryFlux(context, ipData)`. With
 * `static constexpr bool galerkinRows = true` every degree of freedom gets the Galerkin row
 * instead, on hybrid spaces only. One with a storage term
 * also provides `storageContext` and the rate of its stored quantity at a point,
 * `storageRate`; the storage rows integrate that rate like the source, over the control
 * volumes and against the basis functions of the other degrees of freedom.
 */
template<class TypeTag, class Implementation>
class PlateHybridLocalResidualBase
: public DiscretizationDefaultLocalOperator<TypeTag>
{
    using ParentType = DiscretizationDefaultLocalOperator<TypeTag>;
    using Problem = GetPropType<TypeTag, Properties::Problem>;
    using GridGeometry = GetPropType<TypeTag, Properties::GridGeometry>;
    using FVElementGeometry = typename GridGeometry::LocalView;
    using SubControlVolumeFace = typename FVElementGeometry::SubControlVolumeFace;
    using GridView = typename GridGeometry::GridView;
    using Element = typename GridView::template Codim<0>::Entity;
    using GridVariables = GetPropType<TypeTag, Properties::GridVariables>;
    using ElementVariables = typename GridVariables::GridVariablesCache::LocalView;
    using NumEqVector = Dumux::NumEqVector<GetPropType<TypeTag, Properties::PrimaryVariables>>;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;

    static constexpr int numEq = GetPropType<TypeTag, Properties::ModelTraits>::numEq();
    static constexpr bool isHybrid = Experimental::Concepts::HybridElementDiscretization<FVElementGeometry>;

public:
    using ParentType::ParentType;
    using ElementResidualVector = typename ParentType::ElementResidualVector;

    ElementResidualVector evalFluxAndSource(const Element& element,
                                            const FVElementGeometry& fvGeometry,
                                            const ElementVariables& elemVars) const
    {
        ElementResidualVector residual(Dumux::Detail::LocalDofs::numLocalDofs(fvGeometry));
        residual = 0.0;

        const auto& problem = this->problem();
        const auto context = asImp_().elementContext(element, fvGeometry, elemVars);

        if constexpr (galerkinRows_())
        {
            for (const auto& qp : CVFE::quadratureRule(fvGeometry, element))
            {
                const auto& ipData = qp.ipData();
                const auto& ipCache = cache(elemVars, ipData);
                const auto flux = asImp_().flux(context, ipData);
                const auto source = problem.source(fvGeometry, elemVars, ipData);
                for (const auto& localDof : localDofs(fvGeometry))
                {
                    const auto i = localDof.index();
                    NumEqVector fluxDotGradV(0.0);
                    flux.mv(ipCache.gradN(i), fluxDotGradV);
                    residual[i].axpy(-qp.weight(), fluxDotGradV);
                    residual[i].axpy(-qp.weight()*ipCache.shapeValues()[i][0], source);
                }
            }
            addGalerkinBoundaryFluxes_(residual, problem, fvGeometry, elemVars, context);
            return residual;
        }

        for (const auto& scv : scvs(fvGeometry))
            for (const auto& qp : CVFE::quadratureRule(fvGeometry, scv))
                residual[scv.localDofIndex()].axpy(-qp.weight(), problem.source(fvGeometry, elemVars, qp.ipData()));

        for (const auto& scvf : scvfs(fvGeometry))
        {
            if (scvf.boundary())
                continue;

            NumEqVector flux(0.0);
            for (const auto& qp : CVFE::quadratureRule(fvGeometry, scvf))
            {
                NumEqVector normalFlux(0.0);
                asImp_().flux(context, qp.ipData()).mv(scvf.unitOuterNormal(), normalFlux);
                flux.axpy(qp.weight(), normalFlux);
            }

            residual[fvGeometry.scv(scvf.insideScvIdx()).localDofIndex()] += flux;
            if constexpr (Experimental::Detail::hasScvfIsOverlapping<SubControlVolumeFace>())
            {
                if (!scvf.isOverlapping())
                    residual[fvGeometry.scv(scvf.outsideScvIdx()).localDofIndex()] -= flux;
            }
            else
                residual[fvGeometry.scv(scvf.outsideScvIdx()).localDofIndex()] -= flux;
        }

        if constexpr (isHybrid)
        {
            for (const auto& qp : CVFE::quadratureRule(fvGeometry, element))
            {
                const auto& ipData = qp.ipData();
                const auto& ipCache = cache(elemVars, ipData);
                const auto flux = asImp_().flux(context, ipData);
                const auto source = problem.source(fvGeometry, elemVars, ipData);
                for (const auto& localDof : nonCVLocalDofs(fvGeometry))
                {
                    const auto i = localDof.index();
                    NumEqVector fluxDotGradV(0.0);
                    flux.mv(ipCache.gradN(i), fluxDotGradV);
                    residual[i].axpy(-qp.weight(), fluxDotGradV);
                    residual[i].axpy(-qp.weight()*ipCache.shapeValues()[i][0], source);
                }
            }
        }

        addBoundaryFluxes_(residual, problem, fvGeometry, elemVars, context);
        return residual;
    }

    ElementResidualVector evalStorage(const Element& element,
                                      const FVElementGeometry& fvGeometry,
                                      const ElementVariables& prevElemVars,
                                      const ElementVariables& curElemVars) const
    {
        ElementResidualVector residual(Dumux::Detail::LocalDofs::numLocalDofs(fvGeometry));
        residual = 0.0;
        if constexpr (requires { asImp_().storageContext(element, fvGeometry, prevElemVars, curElemVars, Scalar{}); })
        {
            const auto context = asImp_().storageContext(element, fvGeometry, prevElemVars, curElemVars,
                                                         this->timeLoop().timeStepSize());
            for (const auto& scv : scvs(fvGeometry))
                for (const auto& qp : CVFE::quadratureRule(fvGeometry, scv))
                    residual[scv.localDofIndex()].axpy(qp.weight(), asImp_().storageRate(context, qp.ipData()));

            if constexpr (isHybrid)
            {
                for (const auto& qp : CVFE::quadratureRule(fvGeometry, element))
                {
                    const auto rate = asImp_().storageRate(context, qp.ipData());
                    const auto& shapeValues = cache(curElemVars, qp.ipData()).shapeValues();
                    for (const auto& localDof : nonCVLocalDofs(fvGeometry))
                        residual[localDof.index()].axpy(qp.weight()*shapeValues[localDof.index()][0], rate);
                }
            }
        }
        return residual;
    }

private:
    static constexpr bool galerkinRows_()
    {
        if constexpr (requires { Implementation::galerkinRows; })
            return Implementation::galerkinRows;
        else
            return false;
    }

    template<class Context>
    void addGalerkinBoundaryFluxes_(ElementResidualVector& residual,
                                    const Problem& problem,
                                    const FVElementGeometry& fvGeometry,
                                    const ElementVariables& elemVars,
                                    const Context& context) const
    {
        if (!fvGeometry.hasBoundaryFaces())
            return;

        for (const auto& boundaryFace : boundaryFaces(fvGeometry))
        {
            const auto bcTypes = problem.boundaryTypes(fvGeometry, boundaryFace);
            if (!bcTypes.hasFluxBoundary())
                continue;

            for (const auto& qp : CVFE::quadratureRule(fvGeometry, boundaryFace))
            {
                auto flux = asImp_().naturalBoundaryFlux(context, qp.ipData());
                flux += problem.boundaryFlux(fvGeometry, elemVars, qp.ipData());
                const auto& shapeValues = cache(elemVars, qp.ipData()).shapeValues();
                for (const auto& localDof : localDofs(fvGeometry))
                    for (int eqIdx = 0; eqIdx < numEq; ++eqIdx)
                        if (bcTypes.isFluxBoundary(eqIdx))
                            residual[localDof.index()][eqIdx] += qp.weight()*shapeValues[localDof.index()][0]*flux[eqIdx];
            }
        }
    }

    template<class Context>
    void addBoundaryFluxes_(ElementResidualVector& residual,
                            const Problem& problem,
                            const FVElementGeometry& fvGeometry,
                            const ElementVariables& elemVars,
                            const Context& context) const
    {
        if (!fvGeometry.hasBoundaryFaces())
            return;

        for (const auto& boundaryFace : boundaryFaces(fvGeometry))
        {
            const auto bcTypes = problem.boundaryTypes(fvGeometry, boundaryFace);
            if (!bcTypes.hasFluxBoundary())
                continue;

            const auto normalFlux = [&](const auto& ipData)
            {
                auto flux = asImp_().naturalBoundaryFlux(context, ipData);
                flux += problem.boundaryFlux(fvGeometry, elemVars, ipData);
                return flux;
            };

            for (const auto& scvf : scvfs(fvGeometry, boundaryFace))
            {
                const auto localDofIdx = fvGeometry.scv(scvf.insideScvIdx()).localDofIndex();
                for (const auto& qp : CVFE::quadratureRule(fvGeometry, scvf))
                {
                    const auto flux = normalFlux(qp.ipData());
                    for (int eqIdx = 0; eqIdx < numEq; ++eqIdx)
                        if (bcTypes.isFluxBoundary(eqIdx))
                            residual[localDofIdx][eqIdx] += qp.weight()*flux[eqIdx];
                }
            }

            if constexpr (isHybrid)
            {
                for (const auto& qp : CVFE::quadratureRule(fvGeometry, boundaryFace))
                {
                    const auto flux = normalFlux(qp.ipData());
                    const auto& shapeValues = cache(elemVars, qp.ipData()).shapeValues();
                    for (const auto& localDof : nonCVLocalDofs(fvGeometry))
                        for (int eqIdx = 0; eqIdx < numEq; ++eqIdx)
                            if (bcTypes.isFluxBoundary(eqIdx))
                                residual[localDof.index()][eqIdx] += qp.weight()*shapeValues[localDof.index()][0]*flux[eqIdx];
                }
            }
        }
    }

    const Implementation& asImp_() const
    { return *static_cast<const Implementation*>(this); }
};

} // end namespace Dumux

#endif
