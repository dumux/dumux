// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \ingroup KirchhoffLovePlate
 * \brief Local residual for the Kirchhoff-Love model
 */
#ifndef DUMUX_KIRCHHOFF_LOVE_PLATE_LOCAL_RESIDUAL_HH
#define DUMUX_KIRCHHOFF_LOVE_PLATE_LOCAL_RESIDUAL_HH

#include <cstddef>
#include <type_traits>
#include <vector>

#include <dune/common/fvector.hh>
#include <dune/common/fmatrix.hh>
#include <dune/common/indices.hh>

#include <dumux/common/math.hh>
#include <dumux/common/properties.hh>
#include <dumux/common/numeqvector.hh>

#include <dumux/discretization/cvfe/quadraturerules.hh>
#include <dumux/discretization/defaultlocaloperator.hh>

namespace Dumux {

/*!
 * \ingroup KirchhoffLovePlate
 * \brief Moment resultant \f$ \mathbf{M} \f$ of the Kirchhoff-Love plate
 *
 * \f[
 *   \mathbf{M} = -D\left\{(1-\nu)\,\operatorname{sym}\nabla\boldsymbol{\theta}
 *                          + \nu\operatorname{tr}(\nabla\boldsymbol{\theta})\,\mathbf{I}\right\}
 * \f]
 *
 * \param gradRotations gradient of the rotations, `gradRotations[i][j]` \f$ = \partial_j \theta_i \f$
 * \param D the bending stiffness
 * \param poissonRatio the Poisson ratio \f$ \nu \f$
 */
template<class Scalar>
Dune::FieldMatrix<Scalar, 2, 2> kirchhoffLoveMomentResultant(const Dune::FieldMatrix<Scalar, 2, 2>& gradRotations,
                                                             Scalar D, Scalar poissonRatio)
{
    Dune::FieldMatrix<Scalar, 2, 2> M(0.0);
    M[0][0] = -D*(gradRotations[0][0] + poissonRatio*gradRotations[1][1]);
    M[1][1] = -D*(gradRotations[1][1] + poissonRatio*gradRotations[0][0]);
    M[0][1] = -D*(1.0-poissonRatio)*0.5*(gradRotations[0][1] + gradRotations[1][0]);
    M[1][0] = M[0][1];
    return M;
}

namespace Detail::Plate {

//! The values of the shape functions of a grid geometry on an element at a position, ordered as its local dofs
template<class GridGeometry, class Element, class GlobalPosition>
auto shapeValues(const GridGeometry& gridGeometry, const Element& element, const GlobalPosition& globalPos)
{
    const auto geometry = element.geometry();
    const auto& localBasis = gridGeometry.feCache().get(geometry.type()).localBasis();
    using ShapeValue = typename std::decay_t<decltype(localBasis)>::Traits::RangeType;
    std::vector<ShapeValue> values;
    localBasis.evaluateFunction(geometry.local(globalPos), values);
    return values;
}

//! The gradients of the shape functions of a grid geometry on an element at a position, ordered as its local dofs
template<class GridGeometry, class Element, class GlobalPosition>
auto shapeGradients(const GridGeometry& gridGeometry, const Element& element, const GlobalPosition& globalPos)
{
    const auto geometry = element.geometry();
    const auto localPos = geometry.local(globalPos);
    const auto& localBasis = gridGeometry.feCache().get(geometry.type()).localBasis();
    using ShapeJacobian = typename std::decay_t<decltype(localBasis)>::Traits::JacobianType;
    std::vector<ShapeJacobian> shapeJacobian;
    localBasis.evaluateJacobian(localPos, shapeJacobian);
    const auto jacInvT = geometry.jacobianInverseTransposed(localPos);
    std::vector<GlobalPosition> gradients(shapeJacobian.size());
    for (std::size_t i = 0; i < shapeJacobian.size(); ++i)
        jacInvT.mv(shapeJacobian[i][0], gradients[i]);
    return gradients;
}

/*!
 * \brief A function adding the derivative of a face flux to the matrix rows of the sub control
 *        volumes the face separates, called with the column dof, the equation, the primary
 *        variable and the derivative
 */
template<class Matrix, class FVElementGeometry, class SubControlVolumeFace>
auto faceFluxDerivativeAdder(Matrix& A, const FVElementGeometry& fvGeometry, const SubControlVolumeFace& scvf)
{
    const auto insideDofIdx = fvGeometry.scv(scvf.insideScvIdx()).dofIndex();
    const auto outsideDofIdx = fvGeometry.scv(scvf.outsideScvIdx()).dofIndex();
    bool addToOutside = true;
    if constexpr (requires { scvf.isOverlapping(); })
        addToOutside = !scvf.isOverlapping();

    return [&A, insideDofIdx, outsideDofIdx, addToOutside](std::size_t colDofIdx, int eqIdx, int pvIdx, auto derivative)
    {
        A[insideDofIdx][colDofIdx][eqIdx][pvIdx] += derivative;
        if (addToOutside)
            A[outsideDofIdx][colDofIdx][eqIdx][pvIdx] -= derivative;
    };
}

} // end namespace Detail::Plate

/*!
 * \ingroup KirchhoffLovePlate
 * \brief Local residual for the Kirchhoff-Love model (deformation and potentials)
 */
template<class TypeTag>
class KirchhoffLovePlateLocalResidualDeformation
: public DiscretizationDefaultLocalOperator<TypeTag>
{
    using ParentType = DiscretizationDefaultLocalOperator<TypeTag>;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using Problem = GetPropType<TypeTag, Properties::Problem>;
    using NumEqVector = Dumux::NumEqVector<GetPropType<TypeTag, Properties::PrimaryVariables>>;
    using VolumeVariables = GetPropType<TypeTag, Properties::VolumeVariables>;
    using ElementVolumeVariables = typename GetPropType<TypeTag, Properties::GridVolumeVariables>::LocalView;
    using ElementFluxVariablesCache = typename GetPropType<TypeTag, Properties::GridFluxVariablesCache>::LocalView;
    using GridGeometry = GetPropType<TypeTag, Properties::GridGeometry>;
    using FVElementGeometry = typename GridGeometry::LocalView;
    using SubControlVolume = typename GridGeometry::SubControlVolume;
    using SubControlVolumeFace = typename GridGeometry::SubControlVolumeFace;
    using GridView = typename GridGeometry::GridView;
    using Element = typename GridView::template Codim<0>::Entity;
    using ModelTraits = GetPropType<TypeTag, Properties::ModelTraits>;
    using Indices = typename ModelTraits::Indices;
    static constexpr int dimWorld = GridView::dimensionworld;
public:
    using ParentType::ParentType;
    using ElementResidualVector = typename ParentType::ElementResidualVector;

    /*!
     * \brief Evaluate the rate of change of all conserved quantities
     */
    NumEqVector computeStorage(const Problem& problem,
                               const SubControlVolume& scv,
                               const VolumeVariables& volVars) const
    {
        return NumEqVector(0.0);
    }

    /*!
     * \brief Evaluate the fluxes over a face of a sub control volume
     */
    NumEqVector computeFlux(const Problem& problem,
                            const Element& element,
                            const FVElementGeometry& fvGeometry,
                            const ElementVolumeVariables& elemVolVars,
                            const SubControlVolumeFace& scvf,
                            const ElementFluxVariablesCache& elemFluxVarsCache) const
    {
        if (scvf.boundary())
            DUNE_THROW(Dune::InvalidStateException, "Calling computeFlux for boundary scvf");

        // rotate with J = [0 1, -1 0]
        const auto tangent = [&](){
            auto tangent = scvf.unitOuterNormal();
            std::swap(tangent[0], tangent[1]);
            tangent[1] = -tangent[1];
            return tangent;
        }();

        NumEqVector flux(0.0);
        for (const auto& qp : CVFE::quadratureRule(fvGeometry, scvf))
        {
            const auto& fluxVarCache = elemFluxVarsCache[qp.ipData()];
            Dune::FieldVector<Scalar, dimWorld> gradShearGradPotential(0.0);
            Dune::FieldVector<Scalar, dimWorld> gradDeformation(0.0);
            for (const auto& localDof : localDofs(fvGeometry))
            {
                const auto& volVars = elemVolVars[localDof];
                const auto& gradN = fluxVarCache.gradN(localDof.index());
                gradShearGradPotential.axpy(volVars.shearGradPotential(), gradN);
                gradDeformation.axpy(volVars.verticalDeformation(), gradN);
            }

            const auto rotation = problem.couplingManager().rotation(fvGeometry, qp.ipData());

            flux[Indices::shearGradPotentialEqIdx]
                += vtmv(scvf.unitOuterNormal(), 1.0, gradShearGradPotential)*qp.weight();
            flux[Indices::deformationEqIdx]
                -= vtmv(scvf.unitOuterNormal(), 1.0, (gradDeformation-rotation))*qp.weight();
            flux[Indices::shearCurlPotentialEqIdx] -= vtmv(tangent, 1.0, rotation)*qp.weight();
        }
        return flux;
    }
};

/*!
 * \ingroup KirchhoffLovePlate
 * \brief Local residual for the Kirchhoff-Love model (rotations)
 */
template<class TypeTag>
class KirchhoffLovePlateLocalResidualRotation
: public DiscretizationDefaultLocalOperator<TypeTag>
{
    using ParentType = DiscretizationDefaultLocalOperator<TypeTag>;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using Problem = GetPropType<TypeTag, Properties::Problem>;
    using NumEqVector = Dumux::NumEqVector<GetPropType<TypeTag, Properties::PrimaryVariables>>;
    using VolumeVariables = GetPropType<TypeTag, Properties::VolumeVariables>;
    using ElementVolumeVariables = typename GetPropType<TypeTag, Properties::GridVolumeVariables>::LocalView;
    using ElementFluxVariablesCache = typename GetPropType<TypeTag, Properties::GridFluxVariablesCache>::LocalView;
    using GridGeometry = GetPropType<TypeTag, Properties::GridGeometry>;
    using FVElementGeometry = typename GridGeometry::LocalView;
    using SubControlVolume = typename GridGeometry::SubControlVolume;
    using SubControlVolumeFace = typename GridGeometry::SubControlVolumeFace;
    using GridView = typename GridGeometry::GridView;
    using Element = typename GridView::template Codim<0>::Entity;
    using ModelTraits = GetPropType<TypeTag, Properties::ModelTraits>;
    using Indices = typename ModelTraits::Indices;
    static constexpr int dimWorld = GridView::dimensionworld;
public:
    using ParentType::ParentType;
    using ElementResidualVector = typename ParentType::ElementResidualVector;

    /*!
     * \brief Evaluate the rate of change of all conserved quantities
     */
    NumEqVector computeStorage(const Problem& problem,
                               const SubControlVolume& scv,
                               const VolumeVariables& volVars) const
    {
        return NumEqVector(0.0);
    }

    /*!
     * \brief Evaluate the fluxes over a face of a sub control volume
     */
    NumEqVector computeFlux(const Problem& problem,
                            const Element& element,
                            const FVElementGeometry& fvGeometry,
                            const ElementVolumeVariables& elemVolVars,
                            const SubControlVolumeFace& scvf,
                            const ElementFluxVariablesCache& elemFluxVarsCache) const
    {
        if (scvf.boundary())
            DUNE_THROW(Dune::InvalidStateException, "Calling computeFlux for boundary scvf");

        const auto& cm = problem.couplingManager();

        NumEqVector flux(0.0);
        for (const auto& qp : CVFE::quadratureRule(fvGeometry, scvf))
        {
            const auto vars = cm.deformationAndPotentials(fvGeometry, qp.ipData());
            const auto psi = vars[cm.shearCurlPotentialIdx()];
            const auto phi = vars[cm.shearGradPotentialIdx()];

            Dune::FieldMatrix<Scalar, dimWorld, dimWorld> Q(0.0);
            Q[0][0] = phi; Q[0][1] = psi;
            Q[1][0] = -psi;
            Q[1][1] = phi;

            const auto& fluxVarCache = elemFluxVarsCache[qp.ipData()];
            Dune::FieldMatrix<Scalar, dimWorld, dimWorld> gradRotations(0.0);
            for (const auto& localDof : localDofs(fvGeometry))
            {
                const auto& volVars = elemVolVars[localDof];
                const auto& gradN = fluxVarCache.gradN(localDof.index());
                for (int dir = 0; dir < dimWorld; ++dir)
                    gradRotations[dir].axpy(volVars.rotation(dir), gradN);
            }

            const auto& globalPos = qp.ipData().global();
            auto M = kirchhoffLoveMomentResultant<Scalar>(
                gradRotations, problem.D(globalPos), problem.poissonRatio(globalPos)
            );
            M -= Q;

            NumEqVector contribution(0.0);
            M.mv(scvf.unitOuterNormal(), contribution);
            flux.axpy(-qp.weight(), contribution);
        }
        return flux;
    }

    /*!
     * \name Derivatives for the analytic Jacobian
     */
    // \{

    //! Add the derivative of the source, which depends on the rotations only if the problem says so
    template<class PartialDerivativeMatrix>
    void addSourceDerivatives(PartialDerivativeMatrix& partialDerivatives,
                              const Problem& problem,
                              const Element& element,
                              const FVElementGeometry& fvGeometry,
                              const VolumeVariables& curVolVars,
                              const SubControlVolume& scv) const
    { problem.addSourceDerivatives(partialDerivatives, element, fvGeometry, curVolVars, scv); }

    //! Add the derivative of a Neumann flux, which depends on the rotations only if the problem says so
    template<class PartialDerivativeMatrices>
    void addRobinFluxDerivatives(PartialDerivativeMatrices& derivativeMatrices,
                                 const Problem& problem,
                                 const Element& element,
                                 const FVElementGeometry& fvGeometry,
                                 const ElementVolumeVariables& curElemVolVars,
                                 const ElementFluxVariablesCache& elemFluxVarsCache,
                                 const SubControlVolumeFace& scvf) const
    {
        if constexpr (requires { problem.addRobinFluxDerivatives(derivativeMatrices, element, fvGeometry, curElemVolVars, elemFluxVarsCache, scvf); })
            problem.addRobinFluxDerivatives(derivativeMatrices, element, fvGeometry, curElemVolVars, elemFluxVarsCache, scvf);
    }

    //! Add the derivative of the flux over a face with respect to the rotations
    template<class JacobianMatrix>
    void addFluxDerivatives(JacobianMatrix& A,
                            const Problem& problem,
                            const Element& element,
                            const FVElementGeometry& fvGeometry,
                            const ElementVolumeVariables& curElemVolVars,
                            const ElementFluxVariablesCache& elemFluxVarsCache,
                            const SubControlVolumeFace& scvf) const
    {
        const auto add = Detail::Plate::faceFluxDerivativeAdder(A, fvGeometry, scvf);
        for (const auto& qp : CVFE::quadratureRule(fvGeometry, scvf))
        {
            const auto& fluxVarCache = elemFluxVarsCache[qp.ipData()];
            const auto& globalPos = qp.ipData().global();
            const auto D = problem.D(globalPos);
            const auto poissonRatio = problem.poissonRatio(globalPos);
            for (const auto& localDof : localDofs(fvGeometry))
            {
                for (int dir = 0; dir < dimWorld; ++dir)
                {
                    Dune::FieldMatrix<Scalar, dimWorld, dimWorld> gradRotations(0.0);
                    gradRotations[dir] = fluxVarCache.gradN(localDof.index());
                    NumEqVector contribution(0.0);
                    kirchhoffLoveMomentResultant<Scalar>(gradRotations, D, poissonRatio)
                        .mv(scvf.unitOuterNormal(), contribution);
                    for (int eqIdx = 0; eqIdx < dimWorld; ++eqIdx)
                        add(localDof.dofIndex(), eqIdx, dir, -qp.weight()*contribution[eqIdx]);
                }
            }
        }
    }

    //! Add the derivative of the flux over a face with respect to the potentials of the deformation problem
    template<std::size_t j, class JacobianBlock>
    void addFluxCouplingDerivatives(Dune::index_constant<j> domainJ,
                                    JacobianBlock& A,
                                    const Problem& problem,
                                    const Element& element,
                                    const FVElementGeometry& fvGeometry,
                                    const ElementVolumeVariables& curElemVolVars,
                                    const ElementFluxVariablesCache& elemFluxVarsCache,
                                    const SubControlVolumeFace& scvf) const
    {
        const auto& cm = problem.couplingManager();
        using CouplingManager = std::decay_t<decltype(cm)>;
        if constexpr (j == CouplingManager::deformationIdx)
        {
            const auto& stencil = cm.couplingStencil(CouplingManager::rotationIdx, element, domainJ);
            const auto& gridGeometryJ = cm.problem(domainJ).gridGeometry();
            const auto& normal = scvf.unitOuterNormal();
            const auto add = Detail::Plate::faceFluxDerivativeAdder(A, fvGeometry, scvf);
            for (const auto& qp : CVFE::quadratureRule(fvGeometry, scvf))
            {
                const auto shapeValues = Detail::Plate::shapeValues(gridGeometryJ, element, qp.ipData().global());
                for (std::size_t k = 0; k < stencil.size(); ++k)
                {
                    const auto value = qp.weight()*shapeValues[k][0];
                    add(stencil[k], 0, cm.shearGradPotentialIdx(), value*normal[0]);
                    add(stencil[k], 1, cm.shearGradPotentialIdx(), value*normal[1]);
                    add(stencil[k], 0, cm.shearCurlPotentialIdx(), value*normal[1]);
                    add(stencil[k], 1, cm.shearCurlPotentialIdx(), -value*normal[0]);
                }
            }
        }
    }

    // \}
};

} // end namespace Dumux

#endif
