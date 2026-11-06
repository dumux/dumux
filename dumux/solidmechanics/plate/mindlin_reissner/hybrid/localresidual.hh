// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \ingroup MindlinReissnerPlate
 * \brief Local residuals of the hybrid Mindlin-Reissner plate
 */
#ifndef DUMUX_MINDLIN_REISSNER_PLATE_HYBRID_LOCAL_RESIDUAL_HH
#define DUMUX_MINDLIN_REISSNER_PLATE_HYBRID_LOCAL_RESIDUAL_HH

#include <tuple>

#include <dune/common/fmatrix.hh>

#include <dumux/common/properties.hh>
#include <dumux/common/numeqvector.hh>
#include <dumux/discretization/concepts.hh>
#include <dumux/solidmechanics/plate/hybrid/elementinterpolant.hh>
#include <dumux/solidmechanics/plate/hybrid/localresidual.hh>

namespace Dumux {

/*!
 * \ingroup MindlinReissnerPlate
 * \brief Moment balance \f$ -\nabla\cdot(\mathbf{M}(\boldsymbol{\theta}) - \varphi\mathbf{I} - \psi\mathbf{J}) = \mathbf{0} \f$
 *
 * The natural boundary flux \f$ \varphi\mathbf{n} \f$ is the traction \f$ \mathbf{T}\mathbf{n} = -\varphi\mathbf{n} \f$
 * of a free edge, \f$ (\mathbf{M} - \psi\mathbf{J})\mathbf{n} = \mathbf{0} \f$.
 */
template<class TypeTag>
class MindlinReissnerHybridRotationLocalResidual
: public PlateHybridLocalResidualBase<TypeTag, MindlinReissnerHybridRotationLocalResidual<TypeTag>>
{
    using ParentType = PlateHybridLocalResidualBase<TypeTag, MindlinReissnerHybridRotationLocalResidual<TypeTag>>;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using GridGeometry = GetPropType<TypeTag, Properties::GridGeometry>;
    using PrimaryVariables = GetPropType<TypeTag, Properties::PrimaryVariables>;
    using NumEqVector = Dumux::NumEqVector<PrimaryVariables>;
    using CouplingManager = GetPropType<TypeTag, Properties::CouplingManager>;
    using Interpolant = PlateElementInterpolant<GridGeometry, PrimaryVariables>;
    static constexpr int dim = GridGeometry::GridView::dimensionworld;
    using Flux = Dune::FieldMatrix<Scalar, PrimaryVariables::dimension, dim>;

public:
    using ParentType::ParentType;

    template<class Element, class FVElementGeometry, class ElementVariables>
    auto elementContext(const Element& element, const FVElementGeometry& fvGeometry, const ElementVariables& elemVars) const
    {
        const auto& cm = this->problem().couplingManager();
        return std::make_tuple(Interpolant(fvGeometry, elemVars),
                               cm.interpolant(CouplingManager::curlPotentialIdx, element),
                               cm.interpolant(CouplingManager::deflectionIdx, element));
    }

    template<class Context, class IpData>
    Flux flux(const Context& context, const IpData& ipData) const
    {
        const auto& [rotation, curlPotential, deflection] = context;
        const auto& localPos = ipData.local();
        const auto& globalPos = ipData.global();
        const auto gradRotation = rotation.gradients(localPos);
        const auto psi = curlPotential.value(localPos)[0];
        const auto phi = deflection.value(localPos)[CouplingManager::shearGradPotentialIdx()];

        const auto& problem = this->problem();
        const auto nu = problem.poissonRatio(globalPos);
        const auto D = problem.D(globalPos);

        // the flux is -(M - Q) with Q = phi I + psi J
        Flux flux(0.0);
        flux[0][0] = D*(gradRotation[0][0] + nu*gradRotation[1][1]) + phi;
        flux[1][1] = D*(gradRotation[1][1] + nu*gradRotation[0][0]) + phi;
        flux[0][1] = D*(1.0 - nu)*0.5*(gradRotation[0][1] + gradRotation[1][0]) + psi;
        flux[1][0] = D*(1.0 - nu)*0.5*(gradRotation[0][1] + gradRotation[1][0]) - psi;
        return flux;
    }

    template<class Context, class IpData>
    NumEqVector naturalBoundaryFlux(const Context& context, const IpData& ipData) const
    {
        const auto& deflection = std::get<2>(context);
        const auto phi = deflection.value(ipData.local())[CouplingManager::shearGradPotentialIdx()];
        NumEqVector flux(0.0);
        flux.axpy(phi, ipData.unitOuterNormal());
        return flux;
    }
};

/*!
 * \ingroup MindlinReissnerPlate
 * \brief Curl equation \f$ -\nabla\cdot(\mathbf{J}\boldsymbol{\theta} - \varepsilon\nabla\psi) = 0 \f$ of the shear curl potential
 *
 * The shear compliance \f$ \varepsilon \f$ is the problem's `shearCompliance`, zero for the
 * Kirchhoff-Love plate, where \f$ \psi \f$ enters the moment balance only. The natural
 * boundary flux is \f$ (\mathbf{J}\boldsymbol{\theta})\cdot\mathbf{n} \f$, which imposes
 * \f$ \partial_n\psi = 0 \f$ for \f$ \varepsilon > 0 \f$.
 *
 * On hybrid spaces every degree of freedom of \f$ \psi \f$ gets a Galerkin row. The curl
 * equation is a compatibility condition, not a balance, and the control-volume rows of the
 * even-order space of \f$ \psi \f$ lose one order in \f$ L^2 \f$, which limits the rotations
 * and the deflection to second order once the mesh resolves the plate below its thickness.
 */
template<class TypeTag>
class MindlinReissnerHybridCurlPotentialLocalResidual
: public PlateHybridLocalResidualBase<TypeTag, MindlinReissnerHybridCurlPotentialLocalResidual<TypeTag>>
{
    using ParentType = PlateHybridLocalResidualBase<TypeTag, MindlinReissnerHybridCurlPotentialLocalResidual<TypeTag>>;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using GridGeometry = GetPropType<TypeTag, Properties::GridGeometry>;
    using PrimaryVariables = GetPropType<TypeTag, Properties::PrimaryVariables>;
    using NumEqVector = Dumux::NumEqVector<PrimaryVariables>;
    using CouplingManager = GetPropType<TypeTag, Properties::CouplingManager>;
    using Interpolant = PlateElementInterpolant<GridGeometry, PrimaryVariables>;
    static constexpr int dim = GridGeometry::GridView::dimensionworld;
    using Flux = Dune::FieldMatrix<Scalar, PrimaryVariables::dimension, dim>;

public:
    using ParentType::ParentType;

    template<class Element, class FVElementGeometry, class ElementVariables>
    auto elementContext(const Element& element, const FVElementGeometry& fvGeometry, const ElementVariables& elemVars) const
    {
        const auto& cm = this->problem().couplingManager();
        return std::make_tuple(Interpolant(fvGeometry, elemVars),
                               cm.interpolant(CouplingManager::rotationIdx, element));
    }

    static constexpr bool galerkinRows = Experimental::Concepts::HybridElementDiscretization<typename GridGeometry::LocalView>;

    template<class Context, class IpData>
    Flux flux(const Context& context, const IpData& ipData) const
    {
        const auto& [curlPotential, rotation] = context;
        const auto& localPos = ipData.local();
        const auto theta = rotation.value(localPos);
        const auto gradPsi = curlPotential.gradients(localPos)[0];
        const auto eps = this->problem().shearCompliance(ipData.global());
        Flux flux(0.0);
        flux[0][0] = theta[1] - eps*gradPsi[0];
        flux[0][1] = -theta[0] - eps*gradPsi[1];
        return flux;
    }

    template<class Context, class IpData>
    NumEqVector naturalBoundaryFlux(const Context& context, const IpData& ipData) const
    {
        const auto theta = std::get<1>(context).value(ipData.local());
        const auto& n = ipData.unitOuterNormal();
        NumEqVector flux(0.0);
        flux[0] = theta[1]*n[0] - theta[0]*n[1];
        return flux;
    }
};

/*!
 * \ingroup MindlinReissnerPlate
 * \brief Transverse balance \f$ \nabla\cdot\nabla\varphi = F \f$ and
 *        compatibility \f$ -\nabla\cdot(\nabla w - \boldsymbol{\theta} - \varepsilon\nabla\varphi) = 0 \f$
 *
 * The transverse balance is the row of \f$ w \f$, replaced when \f$ w \f$ is prescribed, and
 * the compatibility the row of \f$ \varphi \f$. The natural boundary flux is zero, a free edge.
 */
template<class TypeTag>
class MindlinReissnerHybridDeflectionLocalResidual
: public PlateHybridLocalResidualBase<TypeTag, MindlinReissnerHybridDeflectionLocalResidual<TypeTag>>
{
    using ParentType = PlateHybridLocalResidualBase<TypeTag, MindlinReissnerHybridDeflectionLocalResidual<TypeTag>>;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using GridGeometry = GetPropType<TypeTag, Properties::GridGeometry>;
    using PrimaryVariables = GetPropType<TypeTag, Properties::PrimaryVariables>;
    using NumEqVector = Dumux::NumEqVector<PrimaryVariables>;
    using CouplingManager = GetPropType<TypeTag, Properties::CouplingManager>;
    using Indices = typename GetPropType<TypeTag, Properties::ModelTraits>::Indices;
    using Interpolant = PlateElementInterpolant<GridGeometry, PrimaryVariables>;
    static constexpr int dim = GridGeometry::GridView::dimensionworld;
    using Flux = Dune::FieldMatrix<Scalar, PrimaryVariables::dimension, dim>;

public:
    using ParentType::ParentType;

    template<class Element, class FVElementGeometry, class ElementVariables>
    auto elementContext(const Element& element, const FVElementGeometry& fvGeometry, const ElementVariables& elemVars) const
    {
        const auto& cm = this->problem().couplingManager();
        return std::make_tuple(Interpolant(fvGeometry, elemVars),
                               cm.interpolant(CouplingManager::rotationIdx, element));
    }

    template<class Context, class IpData>
    Flux flux(const Context& context, const IpData& ipData) const
    {
        const auto& [deflection, rotation] = context;
        const auto& localPos = ipData.local();
        const auto gradients = deflection.gradients(localPos);
        const auto& gradPhi = gradients[Indices::shearGradPotentialIdx];
        const auto& gradW = gradients[Indices::verticalDeformationIdx];
        const auto theta = rotation.value(localPos);
        const auto eps = this->problem().shearCompliance(ipData.global());

        Flux flux(0.0);
        flux[Indices::transverseBalanceEqIdx] = gradPhi;
        for (int i = 0; i < dim; ++i)
            flux[Indices::compatibilityEqIdx][i] = theta[i] - gradW[i] + eps*gradPhi[i];
        return flux;
    }

    template<class Context, class IpData>
    NumEqVector naturalBoundaryFlux(const Context& context, const IpData& ipData) const
    { return NumEqVector(0.0); }
};

} // end namespace Dumux

#endif
