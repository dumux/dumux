// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \ingroup PorousmediumflowModels
 * \brief Element-wise calculation of the residual for problems
 *        using the n-phase immiscible fully implicit models.
 */
#ifndef DUMUX_IMMISCIBLE_LOCAL_RESIDUAL__HH
#define DUMUX_IMMISCIBLE_LOCAL_RESIDUAL__HH

#include <string>
#include <vector>

#include <dumux/common/exceptions.hh>
#include <dumux/common/properties.hh>
#include <dumux/common/typetraits/griddiscretization.hh>
#include <dumux/common/parameters.hh>
#include <dumux/common/numeqvector.hh>
#include <dumux/common/typetraits/localdofs_.hh>
#include <dumux/discretization/extrusion.hh>
#include <dumux/flux/facetensoraverage.hh>
#include <dumux/flux/upwindscheme.hh>
#include <dumux/discretization/cvfe/quadraturerules.hh>
#include <dumux/discretization/defaultlocaloperator.hh>

namespace Dumux::Experimental {

/*!
 * \ingroup PorousmediumflowModels
 * \brief Element-wise calculation of the residual for problems
 *        using the n-phase immiscible fully implicit models.
 * \tparam TypeTag The TypeTag
 */
template<class TypeTag>
class ImmiscibleLocalResidual : public DiscretizationDefaultLocalOperator<TypeTag>
{
    using ParentType = DiscretizationDefaultLocalOperator<TypeTag>;

    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using Problem = GetPropType<TypeTag, Properties::Problem>;
    using Element = typename GetPropType<TypeTag, Properties::GridGeometry>::GridView::template Codim<0>::Entity;
    using NumEqVector = Dumux::NumEqVector<GetPropType<TypeTag, Properties::PrimaryVariables>>;
    using AdvectionType = GetPropType<TypeTag, Properties::AdvectionType>;
    using HeatConductionType = GetPropType<TypeTag, Properties::HeatConductionType>;

    using GridDiscretization = GetPropType<TypeTag, Properties::GridGeometry>;
    using ElementDiscretization = typename GridDiscretization::LocalView;
    using SubControlVolume = SubControlVolume_t<ElementDiscretization>;
    using SubControlVolumeFace = SubControlVolumeFace_t<ElementDiscretization>;
    using Extrusion = Extrusion_t<GridDiscretization>;

    using GridVariables = GetPropType<TypeTag, Properties::GridVariables>;
    using GridVariablesCache = typename GridVariables::GridVariablesCache;
    using ElementVariables = typename GridVariablesCache::LocalView;

    using ModelTraits = GetPropType<TypeTag, Properties::ModelTraits>;
    static constexpr int numPhases = ModelTraits::numFluidPhases();
    static constexpr int conti0EqIdx = ModelTraits::Indices::conti0EqIdx; //!< first index for the mass balance
    static constexpr bool enableEnergyBalance = ModelTraits::enableEnergyBalance();

public:
    using ElementResidualVector = typename ParentType::ElementResidualVector;
    using ParentType::ParentType;

    /*!
     * \brief Calculate the storage integral over a sub control volume
     *
     * \param elemDisc The element discretization
     * \param elemVars The variables for all local dofs of the element
     * \param scv The sub control volume
     * \param isPreviousTimeLevel If set to true, the storage term is evaluated on the previous time level
     */
    NumEqVector storageIntegral(const ElementDiscretization& elemDisc,
                                const ElementVariables& elemVars,
                                const SubControlVolume& scv,
                                bool isPreviousTimeLevel) const
    {
        const auto& vars = elemVars[scv];

        // partial time derivative of the phase mass, mass lumped
        NumEqVector storage(0.0);
        for (int phaseIdx = 0; phaseIdx < numPhases; ++phaseIdx)
            storage[conti0EqIdx + phaseIdx] = vars.porosity()
                                              * vars.density(phaseIdx)
                                              * vars.saturation(phaseIdx);

        if constexpr (enableEnergyBalance)
            storage[energyEqIdx_()] = energyStorage_(vars, scv.dofPosition());

        storage *= Extrusion::volume(elemDisc, scv) * vars.extrusionFactor();

        return storage;
    }

    /*!
     * \brief Calculate the mass and energy flux integral over a sub control volume face
     *
     * \param elemDisc The element discretization
     * \param elemVars The variables for all local dofs of the element
     * \param scvf The sub control volume face
     *
     * \note The permeability on the face is interpolated from the local dofs by default.
     *       With `Flux.ScvfPermeability = FaceTensorAverage`, it is the average of the
     *       values of the two sub control volumes sharing the face (see faceTensorAverage).
     *       `Flux.ScvfThermalConductivity` selects the effective thermal conductivity of the
     *       conductive heat flux in the same way.
     */
    NumEqVector fluxIntegral(const ElementDiscretization& elemDisc,
                             const ElementVariables& elemVars,
                             const SubControlVolumeFace& scvf) const
    {
        const auto& problem = this->asImp().problem();
        static const auto upwindWeight = getParamFromGroup<Scalar>(problem.paramGroup(), "Flux.UpwindWeight");
        static const bool useFaceTensorAverage
            = useFaceTensorAverage_(getParamFromGroup<std::string>(problem.paramGroup(), "Flux.ScvfPermeability", "Interpolation"));

        const auto& insideVars = elemVars[elemDisc.scv(scvf.insideScvIdx())];
        const auto& outsideVars = elemVars[elemDisc.scv(scvf.outsideScvIdx())];

        // The mobility is a control volume quantity here, so it is upwinded on the
        // integrated flux and the tensor carries the permeability alone.
        const auto permeability = [] (const auto& vars)
        {
            auto permeability = vars.permeability();
            permeability *= vars.extrusionFactor();
            return permeability;
        };

        // K (grad p - rho g) · n integrated over the face, per phase
        NumEqVector flux(0.0);
        const auto addFluxTerms = [&] (const auto& tensor)
        {
            for (const auto& qpData : Dumux::CVFE::quadratureRule(elemDisc, scvf))
            {
                const auto& faceIpData = qpData.ipData();
                const auto& ipCache = cache(elemVars, faceIpData);
                for (int phaseIdx = 0; phaseIdx < numPhases; ++phaseIdx)
                    flux[conti0EqIdx + phaseIdx] += qpData.weight()*(faceIpData.unitOuterNormal()*AdvectionType::fluxTerm(
                        problem, elemDisc.element(), elemDisc, elemVars, phaseIdx, faceIpData, ipCache, tensor
                    ));
            }
        };

        if (useFaceTensorAverage)
        {
            const auto K = faceTensorAverage(permeability(insideVars), permeability(outsideVars), scvf.unitOuterNormal());
            addFluxTerms([&] (const auto&, const auto&, const auto&) { return K; });
        }
        else
            addFluxTerms(permeability);

        // the phase mass flux, including the upwind term (mobility and density),
        // and the advective heat flux with the same upwind direction
        for (int phaseIdx = 0; phaseIdx < numPhases; ++phaseIdx)
        {
            const auto volumeFlux = flux[conti0EqIdx + phaseIdx];
            const auto upwindTerm = [phaseIdx] (const auto& vars)
                                    { return vars.density(phaseIdx)*vars.mobility(phaseIdx); };

            flux[conti0EqIdx + phaseIdx] *= Dumux::Detail::upwindSchemeMultiplier(
                insideVars, outsideVars, upwindTerm, volumeFlux, phaseIdx, upwindWeight
            );

            if constexpr (enableEnergyBalance)
            {
                const auto gravityPotential = scvf.ipGlobal()*problem.spatialParams().gravity(scvf.ipGlobal());
                const auto heatUpwindTerm = [phaseIdx, gravityPotential] (const auto& vars)
                { return vars.density(phaseIdx)*vars.mobility(phaseIdx)*(vars.enthalpy(phaseIdx) - gravityPotential); };

                flux[energyEqIdx_()] += volumeFlux*Dumux::Detail::upwindSchemeMultiplier(
                    insideVars, outsideVars, heatUpwindTerm, volumeFlux, phaseIdx, upwindWeight
                );
            }
        }

        if constexpr (enableEnergyBalance)
        {
            static const bool useConductivityFaceTensorAverage
                = useFaceTensorAverage_(getParamFromGroup<std::string>(problem.paramGroup(), "Flux.ScvfThermalConductivity", "Interpolation"));

            const auto addConductiveFlux = [&] (const auto& conductivity)
            {
                for (const auto& qpData : Dumux::CVFE::quadratureRule(elemDisc, scvf))
                {
                    const auto& faceIpData = qpData.ipData();
                    flux[energyEqIdx_()] += qpData.weight()*(faceIpData.unitOuterNormal()*HeatConductionType::fluxTerm(
                        problem, elemDisc.element(), elemDisc, elemVars, faceIpData, cache(elemVars, faceIpData), conductivity
                    ));
                }
            };

            if (useConductivityFaceTensorAverage)
            {
                const auto conductivity = faceTensorAverage(conductivity_(insideVars), conductivity_(outsideVars), scvf.unitOuterNormal());
                addConductiveFlux([&] (const auto&, const auto&, const auto&) { return conductivity; });
            }
            else
                addConductiveFlux(conductivity_);
        }

        return flux;
    }

    /*!
     * \brief Add the storage of the local dofs owning no control volume at one time level
     *
     * \note Those degrees of freedom carry a finite element residual instead of a balance
     *       over a control volume, so their storage term is the mass-lumped integral of the
     *       shape function against the stored mass. The time discretization is applied by
     *       the caller, as for storageIntegral().
     */
    void addToElementStorage(ElementResidualVector& storage,
                             const Problem& problem,
                             const Element& element,
                             const ElementDiscretization& elemDisc,
                             const ElementVariables& elemVars,
                             bool isPreviousTimeLevel) const
    {
        if constexpr (Dumux::Detail::LocalDofs::hasNonCVLocalDofsInterface<ElementDiscretization>())
        {
            if (nonCVLocalDofs(elemDisc).empty())
                return;

            // mass lumping leaves the integral of the shape function as the only weight
            std::vector<Scalar> integralShapeFunctions(Dumux::Detail::LocalDofs::numLocalDofs(elemDisc), 0.0);
            for (const auto& qpData : Dumux::CVFE::quadratureRule(elemDisc, element))
            {
                const auto& shapeValues = cache(elemVars, qpData.ipData()).shapeValues();
                for (const auto& localDof : nonCVLocalDofs(elemDisc))
                    integralShapeFunctions[localDof.index()] += qpData.weight()*shapeValues[localDof.index()][0];
            }

            for (const auto& localDof : nonCVLocalDofs(elemDisc))
            {
                const auto localDofIdx = localDof.index();
                const auto& vars = elemVars[localDof];

                for (int phaseIdx = 0; phaseIdx < numPhases; ++phaseIdx)
                    storage[localDofIdx][conti0EqIdx + phaseIdx]
                        += integralShapeFunctions[localDofIdx]*vars.porosity()*vars.density(phaseIdx)*vars.saturation(phaseIdx);

                if constexpr (enableEnergyBalance)
                    storage[localDofIdx][energyEqIdx_()]
                        += integralShapeFunctions[localDofIdx]*energyStorage_(vars, ipData(elemDisc, localDof).global());
            }
        }
    }

    /*!
     * \brief Add the flux and source contribution of the local dofs owning no control volume
     *
     * \note This is the weak form of the mass and energy balances tested with the shape function of the
     *       degree of freedom, \f$-\int \mathbf{F} \cdot \nabla N_i - \int N_i q\f$ with the mass or energy
     *       flux \f$\mathbf{F}\f$ and the source \f$q\f$.
     */
    void addToElementFluxAndSourceResidual(ElementResidualVector& residual,
                                           const Problem& problem,
                                           const Element& element,
                                           const ElementDiscretization& elemDisc,
                                           const ElementVariables& elemVars) const
    {
        if constexpr (Dumux::Detail::LocalDofs::hasNonCVLocalDofsInterface<ElementDiscretization>())
        {
            if (nonCVLocalDofs(elemDisc).empty())
                return;

            for (const auto& qpData : Dumux::CVFE::quadratureRule(elemDisc, element))
            {
                const auto& ipData = qpData.ipData();
                const auto& ipCache = cache(elemVars, ipData);
                const auto& shapeValues = ipCache.shapeValues();
                const auto source = problem.source(elemDisc, elemVars, ipData);

                for (int phaseIdx = 0; phaseIdx < numPhases; ++phaseIdx)
                {
                    // There is no face across which an upwind direction could be defined, so the
                    // mobility is part of the tensor and interpolated like every other coefficient.
                    const auto tensor = [phaseIdx] (const auto& vars)
                    {
                        auto permeability = vars.permeability();
                        permeability *= vars.extrusionFactor()
                                        * vars.density(phaseIdx) * vars.mobility(phaseIdx);
                        return permeability;
                    };

                    const auto fluxTerm = AdvectionType::fluxTerm(
                        problem, element, elemDisc, elemVars, phaseIdx, ipData, ipCache, tensor
                    );

                    const auto eqIdx = conti0EqIdx + phaseIdx;
                    for (const auto& localDof : nonCVLocalDofs(elemDisc))
                    {
                        const auto localDofIdx = localDof.index();
                        const auto flux = -(fluxTerm*ipCache.gradN(localDofIdx));
                        residual[localDofIdx][eqIdx]
                            += qpData.weight()*(flux - shapeValues[localDofIdx][0]*source[eqIdx]);
                    }

                    // the advective heat flux, with the enthalpy interpolated like the other coefficients
                    if constexpr (enableEnergyBalance)
                    {
                        const auto enthalpyTensor = [phaseIdx, &tensor] (const auto& vars)
                        {
                            auto t = tensor(vars);
                            t *= vars.enthalpy(phaseIdx);
                            return t;
                        };

                        auto heatFluxTerm = AdvectionType::fluxTerm(
                            problem, element, elemDisc, elemVars, phaseIdx, ipData, ipCache, enthalpyTensor
                        );
                        heatFluxTerm.axpy(-(ipData.global()*problem.spatialParams().gravity(ipData.global())), fluxTerm);

                        for (const auto& localDof : nonCVLocalDofs(elemDisc))
                            residual[localDof.index()][energyEqIdx_()] -= qpData.weight()*(heatFluxTerm*ipCache.gradN(localDof.index()));
                    }
                }

                if constexpr (enableEnergyBalance)
                {
                    const auto conductiveFluxTerm = HeatConductionType::fluxTerm(
                        problem, element, elemDisc, elemVars, ipData, ipCache, conductivity_
                    );

                    for (const auto& localDof : nonCVLocalDofs(elemDisc))
                    {
                        const auto localDofIdx = localDof.index();
                        residual[localDofIdx][energyEqIdx_()]
                            -= qpData.weight()*(conductiveFluxTerm*ipCache.gradN(localDofIdx)
                                                + shapeValues[localDofIdx][0]*source[energyEqIdx_()]);
                    }
                }
            }
        }
    }

private:
    static bool useFaceTensorAverage_(const std::string& method)
    {
        if (method == "Interpolation")
            return false;
        else if (method == "FaceTensorAverage")
            return true;
        else
            DUNE_THROW(ParameterException, "Unknown value " << method << " of Flux.ScvfPermeability or Flux.ScvfThermalConductivity"
                                            << ", use Interpolation or FaceTensorAverage");
    }

    static constexpr int energyEqIdx_()
    { return ModelTraits::Indices::energyEqIdx; }

    //! The effective thermal conductivity per local dof, including the extrusion
    static constexpr auto conductivity_ = [] (const auto& vars)
    {
        auto conductivity = vars.effectiveThermalConductivity();
        conductivity *= vars.extrusionFactor();
        return conductivity;
    };

    //! The internal energy of the fluid phases, including the gravity potential, and of the solid per volume
    template<class Variables, class GlobalPosition>
    Scalar energyStorage_(const Variables& vars, const GlobalPosition& x) const
    {
        const auto gravityPotential = x*this->asImp().problem().spatialParams().gravity(x);

        Scalar storage = vars.temperature()*vars.solidHeatCapacity()*vars.solidDensity()*(1.0 - vars.porosity());
        for (int phaseIdx = 0; phaseIdx < numPhases; ++phaseIdx)
            storage += vars.porosity()*vars.density(phaseIdx)*vars.saturation(phaseIdx)
                       *(vars.internalEnergy(phaseIdx) - gravityPotential);
        return storage;
    }
};

} // end namespace Dumux::Experimental

#endif
