// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \ingroup Assembly
 * \ingroup CVFEDiscretization
 * \brief An assembler for Jacobian and residual contribution per element (CVFE methods)
 */
#ifndef DUMUX_CVFE_LOCAL_ASSEMBLER__HH
#define DUMUX_CVFE_LOCAL_ASSEMBLER__HH

#include <cassert>
#include <type_traits>
#include <utility>

#include <dune/common/exceptions.hh>
#include <dune/common/hybridutilities.hh>
#include <dune/grid/common/gridenums.hh>
#include <dune/istl/matrix.hh>

#include <dumux/common/properties.hh>
#include <dumux/common/parameters.hh>
#include <dumux/common/numericdifferentiation.hh>
#include <dumux/common/multimapperview.hh>
#include <dumux/common/typetraits/localdofs_.hh>

#include <dumux/assembly/numericepsilon.hh>
#include <dumux/assembly/diffmethod.hh>
#include <dumux/assembly/localassemblerbase.hh>
#include <dumux/assembly/partialreassembler.hh>
#include <dumux/assembly/entitycolor.hh>

#include <dumux/discretization/cvfe/elementsolution.hh>
#include <dumux/discretization/cvfe/localdof.hh>

#include "cvfevolvarsdeflectionpolicy_.hh"

#include <dumux/experimental/timestepping/implicitsolve.hh>

namespace Dumux::Experimental {

#ifndef DOXYGEN
namespace Detail::CVFE {

struct NoOperator
{
    template<class... Args>
    constexpr void operator()(Args&&...) const {}
};

template<class X, class Y>
using Impl = std::conditional_t<!std::is_same_v<X, void>, X, Y>;

} // end namespace Detail
#endif // DOXYGEN

/*!
 * \ingroup Assembly
 * \ingroup CVFEDiscretization
 * \brief A base class for all local CVFE assemblers
 * \tparam TypeTag The TypeTag
 * \tparam Assembler The assembler type
 * \tparam Implementation The actual implementation
 * \tparam implicit Specifies whether the time discretization is implicit or not (i.e. explicit)
 */
template<class TypeTag, class Assembler, class Implementation, bool implicit>
class CVFELocalAssemblerBase : public LocalAssemblerBase<TypeTag, Assembler, Implementation, implicit>
{
    using ParentType = LocalAssemblerBase<TypeTag, Assembler, Implementation, implicit>;
    using JacobianMatrix = GetPropType<TypeTag, Properties::JacobianMatrix>;
    using GridVariables = GetPropType<TypeTag, Properties::GridVariables>;
    using GridDiscretization =  GetPropType<TypeTag, Properties::GridGeometry>;

    static constexpr int numEq = GetPropType<TypeTag, Properties::ModelTraits>::numEq();
    static constexpr int dim = GridDiscretization::GridView::dimension;

public:

    using ParentType::ParentType;
    using LocalResidual = typename ParentType::LocalResidual;
    using ElementResidualVector = typename LocalResidual::ElementResidualVector;

    void bindLocalViews()
    {
        ParentType::bindLocalViews();
    }

    /*!
     * \brief Computes the derivatives with respect to the given element and adds them
     *        to the global matrix. The element residual is written into the right hand side.
     */
    template <class ResidualVector, class PartialReassembler = DefaultPartialReassembler, class CouplingFunction = Detail::CVFE::NoOperator>
    void assembleJacobianAndResidual(JacobianMatrix& jac, ResidualVector& res, GridVariables& gridVariables,
                                     const PartialReassembler* partialReassembler = nullptr,
                                     const CouplingFunction& maybeAssembleCouplingBlocks = {})
    {
        this->asImp_().bindLocalViews();
        const auto eIdxGlobal = this->asImp_().problem().gridDiscretization().elementMapper().index(this->element());
        if (partialReassembler
            && partialReassembler->elementColor(eIdxGlobal) == EntityColor::green)
        {
            const auto residual = this->asImp_().evalLocalResidual(); // forward to the internal implementation

            for (const auto& localDof : localDofs(this->elemDisc()))
                res[localDof.dofIndex()] += residual[localDof.index()];

            // assemble the coupling blocks for coupled models (does nothing if not coupled)
            maybeAssembleCouplingBlocks(residual);
        }
        else if (!this->elementIsGhost())
        {
            const auto residual = this->asImp_().assembleJacobianAndResidualImpl(jac, gridVariables, partialReassembler); // forward to the internal implementation

            for (const auto& localDof : localDofs(this->elemDisc()))
                res[localDof.dofIndex()] += residual[localDof.index()];

            // assemble the coupling blocks for coupled models (does nothing if not coupled)
            maybeAssembleCouplingBlocks(residual);
        }
        else
        {
            // Treatment of ghost elements
            assert(this->elementIsGhost());

            // handle dofs per codimension
            const auto& gridDiscretization = this->asImp_().problem().gridDiscretization();
            Dune::Hybrid::forEach(std::make_integer_sequence<int, dim+1>{}, [&](auto d)
            {
                constexpr int codim = dim - d;
                const auto& localCoeffs = gridDiscretization.feCache().get(this->element().type()).localCoefficients();
                for (int idx = 0; idx < localCoeffs.size(); ++idx)
                {
                    const auto& localKey = localCoeffs.localKey(idx);

                    // skip if we are not handling this codim right now
                    if (localKey.codim() != codim)
                        continue;

                    // do not change the non-ghost entities
                    auto entity = this->element().template subEntity<codim>(localKey.subEntity());
                    if (entity.partitionType() == Dune::InteriorEntity || entity.partitionType() == Dune::BorderEntity)
                        continue;

                    // Set identity rows for ALL DOFs of this ghost entity.
                    // Entities with multiple DOFs (e.g. PQ3 edge interior DOFs with 2 per edge)
                    // require iterating over all DOF indices via asMultiMapper(dofMapper()).indices(entity).
                    using BlockType = typename JacobianMatrix::block_type;
                    for (const auto dofIndex : asMultiMapper(gridDiscretization.dofMapper()).indices(entity))
                    {
                        BlockType &J = jac[dofIndex][dofIndex];
                        for (int j = 0; j < BlockType::rows; ++j)
                            J[j][j] = 1.0;
                        res[dofIndex] = 0;
                    }
                }
            });
        }
    }

    /*!
     * \brief Assembles Jacobian and residual of an implicit solve of a time integration method
     *
     * \param jac            The Jacobian matrix to add to
     * \param res            The residual to add the weighted contribution to
     * \param gridVariables  The grid variables for this subdomain
     * \param weights        The weights of the inertia, storage and spatial operators
     * \param constrainedDofs Vector tracking which dofs have Dirichlet constraints
     * \param maybeAssembleCouplingBlocks Optional functor for coupling Jacobian blocks
     */
    template<class ResidualVector, class Scalar, class CouplingFunction = Detail::CVFE::NoOperator>
    void assembleJacobianAndResidual(JacobianMatrix& jac, ResidualVector& res, GridVariables& gridVariables,
                                     const OperatorWeights<Scalar>& weights,
                                     ResidualVector& constrainedDofs,
                                     const CouplingFunction& maybeAssembleCouplingBlocks = {})
    {
        this->asImp_().bindLocalViews();

        const auto sWeight = weights.spatial;
        const auto tWeight = weights.storage;

        if (!this->elementIsGhost())
        {
            const auto spatialResidual = this->evalLocalFluxAndSourceResidual(this->curElemVars());
            const auto storageResidual = this->localResidual().evalStorageCurrentLevel(
                this->element(), this->elemDisc(), this->curElemVars());

            ElementResidualVector origResidual(spatialResidual.size());
            origResidual = 0.0;
            for (const auto& localDof : localDofs(this->elemDisc()))
            {
                const auto li = localDof.index();
                origResidual[li] += spatialResidual[li]*sWeight + storageResidual[li]*tWeight;
            }

            if (weights.inertia != 0.0)
            {
                const auto inertiaResidual = this->localResidual().evalInertia(
                    this->element(), this->elemDisc(), this->curElemVars());
                for (const auto& localDof : localDofs(this->elemDisc()))
                    origResidual[localDof.index()] += inertiaResidual[localDof.index()]*weights.inertia;
            }

            for (const auto& localDof : localDofs(this->elemDisc()))
                res[localDof.dofIndex()] += origResidual[localDof.index()];

            // assemble the Jacobian differentiated w.r.t. the weighted residual
            this->asImp_().assembleJacobianAndResidualImpl(jac, gridVariables, weights);

            maybeAssembleCouplingBlocks(origResidual);
        }
    }

    /*!
     * \brief Add the unweighted operators of this element to the requested global vectors (no Jacobian)
     */
    template<class ResidualVector>
    void assembleOperators(OperatorEvaluations<ResidualVector> evaluations)
    {
        this->asImp_().bindLocalViews();

        if (this->elementIsGhost())
            return;

        const auto addToGlobal = [&](ResidualVector& global, const auto& local)
        {
            for (const auto& localDof : localDofs(this->elemDisc()))
                global[localDof.dofIndex()] += local[localDof.index()];
        };

        if (evaluations.spatial)
            addToGlobal(*evaluations.spatial, this->evalLocalFluxAndSourceResidual(this->curElemVars()));
        if (evaluations.storage)
            addToGlobal(*evaluations.storage, this->localResidual().evalStorageCurrentLevel(this->element(), this->elemDisc(), this->curElemVars()));
        if (evaluations.inertia)
            addToGlobal(*evaluations.inertia, this->localResidual().evalInertia(this->element(), this->elemDisc(), this->curElemVars()));
    }

    /*!
     * \brief Computes the derivatives with respect to the given element and adds them
     *        to the global matrix.
     */
    void assembleJacobian(JacobianMatrix& jac, GridVariables& gridVariables)
    {
        this->asImp_().bindLocalViews();
        this->asImp_().assembleJacobianAndResidualImpl(jac, gridVariables); // forward to the internal implementation
    }

    /*!
     * \brief Assemble the residual only
     */
    template <class ResidualVector>
    void assembleResidual(ResidualVector& res)
    {
        this->asImp_().bindLocalViews();
        const auto residual = this->evalLocalResidual();

        for (const auto& localDof : localDofs(this->elemDisc()))
            res[localDof.dofIndex()] += residual[localDof.index()];
    }

    /*!
     * \brief Update the coupling context for coupled models.
     * \note This does nothing per default (not a coupled model).
     */
    template<class... Args>
    void maybeUpdateCouplingContext(Args&&...) {}

    /*!
     * \brief Update the additional domain derivatives for coupled models.
     * \note This does nothing per default (not a coupled model).
     */
    template<class... Args>
    void maybeEvalAdditionalDomainDerivatives(Args&&...) {}

};

/*!
 * \ingroup Assembly
 * \ingroup CVFEDiscretization
 * \brief An assembler for Jacobian and residual contribution per element (CVFE methods)
 * \tparam TypeTag The TypeTag
 * \tparam diffMethod The differentiation method used to compute derivatives of the residual
 * \tparam implicit Specifies whether the time discretization is implicit or not (i.e. explicit)
 * \tparam Implementation via CRTP
 */
template<class TypeTag, class Assembler, DiffMethod diffMethod = DiffMethod::numeric, bool implicit = true, class Implementation = void>
class CVFELocalAssembler;

/*!
 * \ingroup Assembly
 * \ingroup CVFEDiscretization
 * \brief Control volume finite element local assembler using numeric differentiation and implicit time discretization
 */
template<class TypeTag, class Assembler, class Implementation>
class CVFELocalAssembler<TypeTag, Assembler, DiffMethod::numeric, /*implicit=*/true, Implementation>
: public CVFELocalAssemblerBase<TypeTag, Assembler,
                                Detail::CVFE::Impl<Implementation, CVFELocalAssembler<TypeTag, Assembler, DiffMethod::numeric, true, Implementation>>,
                                true>
{
    using ThisType = CVFELocalAssembler<TypeTag, Assembler, DiffMethod::numeric, true, Implementation>;
    using ParentType = CVFELocalAssemblerBase<TypeTag, Assembler, Detail::CVFE::Impl<Implementation, ThisType>, true>;
    using PrimaryVariable = typename GetPropType<TypeTag, Properties::PrimaryVariables>::value_type;
    using GridVariables = GetPropType<TypeTag, Properties::GridVariables>;
    using JacobianMatrix = GetPropType<TypeTag, Properties::JacobianMatrix>;

    static constexpr int numEq = GetPropType<TypeTag, Properties::ModelTraits>::numEq();
    static constexpr int dim = GetPropType<TypeTag, Properties::GridGeometry>::GridView::dimension;

public:

    using LocalResidual = typename ParentType::LocalResidual;
    using ElementResidualVector = typename LocalResidual::ElementResidualVector;
    using ParentType::ParentType;

    /*!
     * \brief Computes the derivatives with respect to the given element and adds them
     *        to the global matrix.
     *
     * \return The element residual at the current solution.
     */
    template <class PartialReassembler = DefaultPartialReassembler>
    ElementResidualVector assembleJacobianAndResidualImpl(JacobianMatrix& A, GridVariables& gridVariables,
                                                          const PartialReassembler* partialReassembler = nullptr)
    {
        // get some aliases for convenience
        const auto& element = this->element();
        const auto& elemDisc = this->elemDisc();
        const auto& curSol = this->asImp_().curSol();

        auto&& curElemVars = this->curElemVars();

        // get the vector of the actual element residuals
        const auto origResiduals = this->evalLocalResidual();

        //////////////////////////////////////////////////////////////////////////////////////////////////
        //                                                                                              //
        // Calculate derivatives of all dofs in stencil with respect to the dofs in the element. In the //
        // neighboring elements we do so by computing the derivatives of the fluxes which depend on the //
        // actual element. In the actual element we evaluate the derivative of the entire residual.     //
        //                                                                                              //
        //////////////////////////////////////////////////////////////////////////////////////////////////

        // if all variables in the stencil have to be updated or if it's enough to only update the
        // variables whose associated dof has been deflected
        static const bool updateAllVars = getParamFromGroup<bool>(
            this->asImp_().problem().paramGroup(), "Assembly.VarsDependOnAllElementDofs", false
        );

        // create the element solution
        const auto& gridDiscretization = elemDisc.gridDiscretization();
        auto elemSol = elementSolution(element, curSol, gridDiscretization);

        // create the vector storing the partial derivatives
        ElementResidualVector partialDerivs(Dumux::Detail::LocalDofs::numLocalDofs(elemDisc));

        auto deflectionPolicy = Dumux::Detail::CVFE::makeVariablesDeflectionPolicy(
            gridVariables.curGridVars(),
            curElemVars,
            elemDisc,
            updateAllVars
        );

        auto assembleDerivative = [&, this](const auto& localDof)
        {
            // dof index and corresponding actual privars
            const auto dofIdx = localDof.dofIndex();
            const auto localIdx = localDof.index();
            deflectionPolicy.store(localDof);

            // calculate derivatives w.r.t to the privars at the dof at hand
            for (int pvIdx = 0; pvIdx < numEq; pvIdx++)
            {
                partialDerivs = 0.0;

                auto evalResiduals = [&](PrimaryVariable priVar)
                {
                    // update the variables and compute element residual
                    elemSol[localIdx][pvIdx] = priVar;
                    deflectionPolicy.update(elemSol, localDof, this->asImp_().problem());
                    this->asImp_().maybeUpdateCouplingContext(localDof, elemSol, pvIdx);
                    return this->evalLocalResidual();
                };

                // derive the residuals numerically
                static const NumericEpsilon<PrimaryVariable, numEq> eps_{this->asImp_().problem().paramGroup()};
                static const int numDiffMethod = getParamFromGroup<int>(this->asImp_().problem().paramGroup(), "Assembly.NumericDifferenceMethod");
                NumericDifferentiation::partialDerivative(evalResiduals, elemSol[localIdx][pvIdx], partialDerivs, origResiduals,
                                                          eps_(elemSol[localIdx][pvIdx], pvIdx), numDiffMethod);

                // update the global stiffness matrix with the current partial derivatives
                for (const auto& localDofJ : localDofs(elemDisc))
                {
                    // don't add derivatives for green dofs
                    if (!partialReassembler
                        || partialReassembler->dofColor(localDofJ.dofIndex()) != EntityColor::green)
                    {
                        for (int eqIdx = 0; eqIdx < numEq; eqIdx++)
                        {
                            // A[i][col][eqIdx][pvIdx] is the rate of change of
                            // the residual of equation 'eqIdx' at dof 'i'
                            // depending on the primary variable 'pvIdx' at dof
                            // 'col'.
                            A[localDofJ.dofIndex()][dofIdx][eqIdx][pvIdx] += partialDerivs[localDofJ.index()][eqIdx];
                        }
                    }
                }

                // restore the original state of the localDof's variables
                deflectionPolicy.restore(localDof);

                // restore the original element solution
                elemSol[localIdx][pvIdx] = curSol[localDof.dofIndex()][pvIdx];
                this->asImp_().maybeUpdateCouplingContext(localDof, elemSol, pvIdx);
            }
        };

        // calculation of the derivatives
        for (const auto& localDof : localDofs(elemDisc))
            assembleDerivative(localDof);

        // evaluate additional derivatives that might arise from the coupling (no-op if not coupled)
        this->asImp_().maybeEvalAdditionalDomainDerivatives(origResiduals, A, gridVariables);

        return origResiduals;
    }

    /*!
     * \brief Computes the Jacobian of the weighted residual of an implicit solve of a time integration method
     *
     * Differentiates `weights.inertia * inertia(u) + weights.storage * storage(u) + weights.spatial * (flux+source)(u)`
     * w.r.t. dof values.
     */
    template<class Scalar>
    ElementResidualVector assembleJacobianAndResidualImpl(JacobianMatrix& A, GridVariables& gridVariables,
                                                           const OperatorWeights<Scalar>& weights)
    {
        const auto& element = this->element();
        const auto& elemDisc = this->elemDisc();
        const auto& curSol = this->asImp_().curSol();

        auto&& curElemVars = this->curElemVars();

        const auto origResiduals = this->evalLocalResidualForStage(curElemVars, weights);

        static const bool updateAllVars = getParamFromGroup<bool>(
            this->asImp_().problem().paramGroup(), "Assembly.VarsDependOnAllElementDofs", false
        );

        auto elemSol = elementSolution(element, curSol, elemDisc.gridDiscretization());
        ElementResidualVector partialDerivs(Dumux::Detail::LocalDofs::numLocalDofs(elemDisc));

        auto deflectionPolicy = Dumux::Detail::CVFE::makeVariablesDeflectionPolicy(
            gridVariables.curGridVars(), curElemVars, elemDisc, updateAllVars
        );

        auto assembleDerivative = [&, this](const auto& localDof)
        {
            const auto dofIdx = localDof.dofIndex();
            const auto localIdx = localDof.index();
            deflectionPolicy.store(localDof);

            for (int pvIdx = 0; pvIdx < numEq; pvIdx++)
            {
                partialDerivs = 0.0;

                auto evalResiduals = [&](PrimaryVariable priVar)
                {
                    elemSol[localIdx][pvIdx] = priVar;
                    deflectionPolicy.update(elemSol, localDof, this->asImp_().problem());
                    this->asImp_().maybeUpdateCouplingContext(localDof, elemSol, pvIdx);
                    return this->evalLocalResidualForStage(curElemVars, weights);
                };

                static const NumericEpsilon<PrimaryVariable, numEq> eps_{this->asImp_().problem().paramGroup()};
                static const int numDiffMethod = getParamFromGroup<int>(this->asImp_().problem().paramGroup(), "Assembly.NumericDifferenceMethod");
                NumericDifferentiation::partialDerivative(evalResiduals, elemSol[localIdx][pvIdx], partialDerivs, origResiduals,
                                                          eps_(elemSol[localIdx][pvIdx], pvIdx), numDiffMethod);

                for (const auto& localDofJ : localDofs(elemDisc))
                    for (int eqIdx = 0; eqIdx < numEq; eqIdx++)
                        A[localDofJ.dofIndex()][dofIdx][eqIdx][pvIdx] += partialDerivs[localDofJ.index()][eqIdx];

                deflectionPolicy.restore(localDof);
                elemSol[localIdx][pvIdx] = curSol[localDof.dofIndex()][pvIdx];
                this->asImp_().maybeUpdateCouplingContext(localDof, elemSol, pvIdx);
            }
        };

        for (const auto& localDof : localDofs(elemDisc))
            assembleDerivative(localDof);

        this->asImp_().maybeEvalAdditionalDomainDerivatives(origResiduals, A, gridVariables);

        return origResiduals;
    }

}; // implicit CVFEAssembler with numeric Jacobian

/*!
 * \ingroup Assembly
 * \ingroup CVFEDiscretization
 * \brief Control volume finite element local assembler using analytic differentiation and implicit time discretization
 */
template<class TypeTag, class Assembler, class Implementation>
class CVFELocalAssembler<TypeTag, Assembler, DiffMethod::analytic, /*implicit=*/true, Implementation>
: public CVFELocalAssemblerBase<TypeTag, Assembler,
                                Detail::CVFE::Impl<Implementation, CVFELocalAssembler<TypeTag, Assembler, DiffMethod::analytic, true, Implementation>>,
                                true>
{
    using ThisType = CVFELocalAssembler<TypeTag, Assembler, DiffMethod::analytic, true, Implementation>;
    using ParentType = CVFELocalAssemblerBase<TypeTag, Assembler, Detail::CVFE::Impl<Implementation, ThisType>, true>;
    using GridVariables = GetPropType<TypeTag, Properties::GridVariables>;
    using JacobianMatrix = GetPropType<TypeTag, Properties::JacobianMatrix>;
    using Problem = GetPropType<TypeTag, Properties::Problem>;

public:

    using LocalResidual = typename ParentType::LocalResidual;
    using ElementResidualVector = typename LocalResidual::ElementResidualVector;
    //! the dense element Jacobian the local residual fills, indexed by local dof index
    using ElementJacobianMatrix = Dune::Matrix<typename JacobianMatrix::block_type>;
    using ParentType::ParentType;

    /*!
     * \brief Computes the derivatives with respect to the given element and adds them
     *        to the global matrix.
     *
     * \return The element residual at the current solution.
     */
    template <class PartialReassembler = DefaultPartialReassembler>
    ElementResidualVector assembleJacobianAndResidualImpl(JacobianMatrix& A, GridVariables& gridVariables,
                                                          const PartialReassembler* partialReassembler = nullptr)
    {
        const auto& elemDisc = this->elemDisc();
        const auto& problem = this->asImp_().problem();

        // get the vector of the actual element residuals
        const auto origResiduals = this->evalLocalResidual();

        // The local residual knows the derivative of every term it assembles.
        auto& elemJac = zeroedElementMatrix_<0>(Dumux::Detail::LocalDofs::numLocalDofs(elemDisc));
        this->localResidual().addFluxAndSourceJacobian(
            elemJac, problem, this->element(), elemDisc, this->curElemVars()
        );

        if (!this->assembler().isStationaryProblem())
            addWeighted_(elemJac, 1.0/this->localResidual().timeLoop().timeStepSize(), [&](auto& storageJac)
            {
                this->localResidual().addStorageJacobian(
                    storageJac, problem, this->element(), elemDisc, this->curElemVars()
                );
            });

        scatter_(A, elemJac, partialReassembler);

        // evaluate additional derivatives that might arise from the coupling (no-op if not coupled)
        this->asImp_().maybeEvalAdditionalDomainDerivatives(origResiduals, A, gridVariables);

        return origResiduals;
    }

    /*!
     * \brief Computes the Jacobian of the weighted residual of an implicit solve of a time integration method
     *
     * Adds `weights.inertia * dI/du + weights.storage * dM/du + weights.spatial * d(flux+source)/du`
     * from the derivatives the local residual provides.
     */
    template<class Scalar>
    ElementResidualVector assembleJacobianAndResidualImpl(JacobianMatrix& A, GridVariables& gridVariables,
                                                          const OperatorWeights<Scalar>& weights)
    {
        const auto& element = this->element();
        const auto& elemDisc = this->elemDisc();
        const auto& problem = this->asImp_().problem();
        const auto& elemVars = this->curElemVars();
        const auto& localResidual = this->localResidual();

        const auto origResiduals = this->evalLocalResidualForStage(elemVars, weights);

        auto& elemJac = zeroedElementMatrix_<0>(Dumux::Detail::LocalDofs::numLocalDofs(elemDisc));
        if (weights.spatial != 0.0)
            addWeighted_(elemJac, weights.spatial, [&](auto& jac)
            { localResidual.addFluxAndSourceJacobian(jac, problem, element, elemDisc, elemVars); });

        if (weights.storage != 0.0)
            addWeighted_(elemJac, weights.storage, [&](auto& jac)
            { localResidual.addStorageJacobian(jac, problem, element, elemDisc, elemVars); });

        if constexpr (Experimental::Detail::TimeStepping::enablesInertia<Problem>())
            if (weights.inertia != 0.0)
                addWeighted_(elemJac, weights.inertia, [&](auto& jac)
                { localResidual.addInertiaJacobian(jac, problem, element, elemDisc, elemVars); });

        scatter_(A, elemJac);

        this->asImp_().maybeEvalAdditionalDomainDerivatives(origResiduals, A, gridVariables);

        return origResiduals;
    }

private:
    /*!
     * \brief A zeroed dense element block, scattered once, which keeps the quadrature loops from
     *        searching sparse rows
     * \note Per thread because it grows with the square of the local basis and can outgrow a
     *       worker's stack (pq3 in 3D: 64 local dofs).
     */
    template<int slot>
    static ElementJacobianMatrix& zeroedElementMatrix_(std::size_t numLocalDofs)
    {
        static thread_local ElementJacobianMatrix matrix;
        if (matrix.N() != numLocalDofs || matrix.M() != numLocalDofs)
            matrix.setSize(numLocalDofs, numLocalDofs);
        matrix = 0.0;
        return matrix;
    }

    //! Add weight times the derivatives that addDerivatives adds to a zeroed block
    template<class Scalar, class AddDerivatives>
    static void addWeighted_(ElementJacobianMatrix& elemJac, const Scalar weight, AddDerivatives&& addDerivatives)
    {
        auto& termJac = zeroedElementMatrix_<1>(elemJac.N());
        addDerivatives(termJac);
        for (std::size_t i = 0; i < elemJac.N(); ++i)
            for (std::size_t j = 0; j < elemJac.M(); ++j)
                elemJac[i][j].axpy(weight, termJac[i][j]);
    }

    template <class PartialReassembler = DefaultPartialReassembler>
    void scatter_(JacobianMatrix& A, const ElementJacobianMatrix& elemJac,
                  const PartialReassembler* partialReassembler = nullptr) const
    {
        const auto& elemDisc = this->elemDisc();
        for (const auto& localDofI : localDofs(elemDisc))
        {
            // don't add derivatives for green dofs, as the numeric assembler does
            if (partialReassembler
                && partialReassembler->dofColor(localDofI.dofIndex()) == EntityColor::green)
                continue;

            auto& row = A[localDofI.dofIndex()];
            for (const auto& localDofJ : localDofs(elemDisc))
                row[localDofJ.dofIndex()] += elemJac[localDofI.index()][localDofJ.index()];
        }
    }

}; // implicit CVFEAssembler with analytic Jacobian

} // end namespace Dumux

#endif
