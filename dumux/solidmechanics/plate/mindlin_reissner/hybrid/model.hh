// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \ingroup MindlinReissnerPlate
 * \brief Mindlin-Reissner plate in three sub-problems for hybrid control-volume finite elements
 *
 * The potential form of @ref MindlinReissnerPlate,
 * \f{align}{
 *   \nabla\cdot\nabla\varphi &= F,\\
 *   -\nabla\cdot(\nabla w - \boldsymbol{\theta} - \varepsilon\nabla\varphi) &= 0,\\
 *   -\nabla\cdot(\mathbf{J}\boldsymbol{\theta} - \varepsilon\nabla\psi) &= 0,\\
 *   -\nabla\cdot(\mathbf{M}(\boldsymbol{\theta}) - \varphi\mathbf{I} - \psi\mathbf{J}) &= \mathbf{0},
 * \f}
 * with the shear compliance \f$ \varepsilon = (\kappa G t)^{-1} \f$, split into three
 * sub-problems on one grid so that each field can have its own space: the rotations
 * \f$ \boldsymbol{\theta} \f$, the shear curl potential \f$ \psi \f$, and the shear gradient
 * potential with the deflection \f$ (\varphi, w) \f$. With \f$ \varepsilon = 0 \f$ the system
 * is the Kirchhoff-Love plate. Any control-volume finite element space works for each
 * sub-problem: the box method, \f$ P_1 \f$ with bubble, or the hybrid spaces of order two and
 * three, in which the vertex degrees of freedom keep the balance over their control volume and
 * all others get Galerkin rows. Rotations and \f$ (\varphi, w) \f$ of order three with
 * \f$ \psi \f$ of order two, or rotations in \f$ P_1 \f$ with bubble with all others in
 * \f$ P_1 \f$, are stable pairs on simplices.
 *
 * The problems provide the bending stiffness `D(globalPos)`, `poissonRatio(globalPos)` and
 * `shearCompliance(globalPos)`, the load as the source of the transverse balance and
 * distributed couples as the sources of the moment balance.
 *
 * \par Boundary conditions
 * Each equation is the row of one primary variable, which replaces it when prescribed: the
 * moment balance the rows of \f$ \boldsymbol{\theta} \f$, the curl equation the row of
 * \f$ \psi \f$, the compatibility the row of \f$ \varphi \f$, the transverse balance the row of
 * \f$ w \f$. The problems give Dirichlet values as constraints and the boundary types per
 * boundary face; every equation not prescribed on a face carries its natural flux there, plus
 * the flux of the problem's `boundaryFlux`.
 */
#ifndef DUMUX_MINDLIN_REISSNER_PLATE_HYBRID_MODEL_HH
#define DUMUX_MINDLIN_REISSNER_PLATE_HYBRID_MODEL_HH

#include <dumux/common/properties.hh>
#include <dumux/common/properties/model.hh>
#include <dumux/discretization/cvfe/quadraturerules.hh>
#include <dumux/solidmechanics/plate/hybrid/gridgeometry.hh>
#include <dumux/solidmechanics/plate/hybrid/variables.hh>

#include "localresidual.hh"

namespace Dumux {

struct MindlinReissnerHybridRotationIndices
{
    static constexpr int rotation0Idx = 0;
    static constexpr int rotation1Idx = 1;
};

struct MindlinReissnerHybridCurlPotentialIndices
{
    static constexpr int shearCurlPotentialIdx = 0;
};

struct MindlinReissnerHybridDeflectionIndices
{
    static constexpr int shearGradPotentialIdx = 0;
    static constexpr int verticalDeformationIdx = 1;
    static constexpr int compatibilityEqIdx = shearGradPotentialIdx;
    static constexpr int transverseBalanceEqIdx = verticalDeformationIdx;
};

/*!
 * \ingroup MindlinReissnerPlate
 * \brief Quadrature of the hybrid Mindlin-Reissner plate
 *
 * Exact on affine elements for every flux term with fields up to order three: degree three on
 * the faces of the control volumes, five in the Galerkin rows, six against the boundary fluxes.
 */
template<class GridView>
using MindlinReissnerHybridQuadratureTraits = CVFE::DefaultQuadratureTraits<GridView,
    QuadratureRules::DuneQuadrature<4>, QuadratureRules::DuneQuadrature<4>,
    QuadratureRules::DuneQuadrature<6>, QuadratureRules::DuneQuadrature<6>,
    QuadratureRules::DuneQuadrature<6>>;

/*!
 * \ingroup MindlinReissnerPlate
 * \brief The hybrid grid geometry of order two or three with the quadrature of the plate
 */
template<class Scalar, class GridView, int order>
using MindlinReissnerHybridGridGeometry
    = PlateHybridGridGeometry<Scalar, GridView, order, MindlinReissnerHybridQuadratureTraits<GridView>>;

} // end namespace Dumux

namespace Dumux::Properties::TTag {
struct MindlinReissnerHybridRotation { using InheritsFrom = std::tuple<ModelProperties>; };
struct MindlinReissnerHybridCurlPotential { using InheritsFrom = std::tuple<ModelProperties>; };
struct MindlinReissnerHybridDeflection { using InheritsFrom = std::tuple<ModelProperties>; };
} // end namespace Dumux::Properties::TTag

namespace Dumux::Properties {

template<class TypeTag>
struct ModelTraits<TypeTag, TTag::MindlinReissnerHybridRotation>
{ using type = PlateHybridModelTraits<MindlinReissnerHybridRotationIndices, 2>; };

template<class TypeTag>
struct ModelTraits<TypeTag, TTag::MindlinReissnerHybridCurlPotential>
{ using type = PlateHybridModelTraits<MindlinReissnerHybridCurlPotentialIndices, 1>; };

template<class TypeTag>
struct ModelTraits<TypeTag, TTag::MindlinReissnerHybridDeflection>
{ using type = PlateHybridModelTraits<MindlinReissnerHybridDeflectionIndices, 2>; };

template<class TypeTag>
struct LocalResidual<TypeTag, TTag::MindlinReissnerHybridRotation>
{ using type = MindlinReissnerHybridRotationLocalResidual<TypeTag>; };

template<class TypeTag>
struct LocalResidual<TypeTag, TTag::MindlinReissnerHybridCurlPotential>
{ using type = MindlinReissnerHybridCurlPotentialLocalResidual<TypeTag>; };

template<class TypeTag>
struct LocalResidual<TypeTag, TTag::MindlinReissnerHybridDeflection>
{ using type = MindlinReissnerHybridDeflectionLocalResidual<TypeTag>; };

#define DUMUX_MINDLIN_REISSNER_HYBRID_VARIABLES(TTAG) \
template<class TypeTag> \
struct VolumeVariables<TypeTag, TTag::TTAG> \
{ \
    using PV = GetPropType<TypeTag, Properties::PrimaryVariables>; \
    using MT = GetPropType<TypeTag, Properties::ModelTraits>; \
    using type = PlateHybridVariables<PlateHybridVariablesTraits<PV, MT>>; \
}; \
template<class TypeTag> \
struct GridVariables<TypeTag, TTag::TTAG> \
{ using type = typename PlateHybridGridVariables<TypeTag>::type; };

DUMUX_MINDLIN_REISSNER_HYBRID_VARIABLES(MindlinReissnerHybridRotation)
DUMUX_MINDLIN_REISSNER_HYBRID_VARIABLES(MindlinReissnerHybridCurlPotential)
DUMUX_MINDLIN_REISSNER_HYBRID_VARIABLES(MindlinReissnerHybridDeflection)

#undef DUMUX_MINDLIN_REISSNER_HYBRID_VARIABLES

} // end namespace Dumux::Properties

#endif
