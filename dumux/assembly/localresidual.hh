// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \ingroup Assembly
 * \brief The element-wise residual for grid-based discretization schemes
 */
#ifndef DUMUX_BASE_LOCAL_RESIDUAL_HH
#define DUMUX_BASE_LOCAL_RESIDUAL_HH

#include <cassert>
#include <type_traits>
#include <vector>

#include <dune/common/exceptions.hh>

#include <dumux/common/typetraits/localdofs_.hh>
#include <dumux/common/properties.hh>
#include <dumux/common/timeloop.hh>
#include <dumux/common/reservedblockvector.hh>
#include <dumux/common/numeqvector.hh>
#include <dumux/common/pointsources.hh>
#include <dumux/discretization/extrusion.hh>
#include <dumux/discretization/cvfe/quadraturerules.hh>
#include <dumux/discretization/concepts.hh>
#include <dumux/experimental/timestepping/implicitsolve.hh>

namespace Dumux::Experimental {

/*!
 * \ingroup Assembly
 * \brief The element-wise residual for grid-based discretization schemes
 * \note This class defines the interface used by the assembler using
 *       static polymorphism. Implementations are specialized for a certain discretization scheme
 */
template<class TypeTag>
class LocalResidual
{
    using Implementation = GetPropType<TypeTag, Properties::LocalResidual>;
    using Problem = GetPropType<TypeTag, Properties::Problem>;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using GridView = typename GetPropType<TypeTag, Properties::GridGeometry>::GridView;
    using Element = typename GridView::template Codim<0>::Entity;
    using ElementDiscretization = typename GetPropType<TypeTag, Properties::GridGeometry>::LocalView;
    using GridVariables = GetPropType<TypeTag, Properties::GridVariables>;
    using GridDiscretization = GetPropType<TypeTag, Properties::GridGeometry>;
    using Extrusion = Extrusion_t<GridDiscretization>;
    using NumEqVector = Dumux::NumEqVector<GetPropType<TypeTag, Properties::PrimaryVariables>>;
    using GridVariablesCache = typename GridVariables::GridVariablesCache;
    using ElementVariables = typename GridVariablesCache::LocalView;
    using TimeLoop = TimeLoopBase<Scalar>;

public:
    //! the container storing all element residuals
    using ElementResidualVector = ReservedBlockVector<NumEqVector, Dumux::Detail::LocalDofs::maxNumLocalDofs<ElementDiscretization>()>;

    //! the constructor
    LocalResidual(const Problem* problem,
                  const TimeLoop* timeLoop = nullptr)
    : problem_(problem)
    , timeLoop_(timeLoop)
    {}

    /*!
     * \name Main interface
     * \note Methods used by the assembler to compute derivatives and residual
     */
    // \{

    /*!
     * \brief Evaluate the raw (undivided) storage at the current time level.
     *
     * \param element The DUNE Codim<0> entity for which the residual
     *                ought to be calculated
     * \param elemDisc The element discretization
     * \param elemVars The variables for all local dofs of the element
     */
    ElementResidualVector evalStorageCurrentLevel(const Element& element,
                                                   const ElementDiscretization& elemDisc,
                                                   const ElementVariables& elemVars) const
    {
        checkStorageHook_();

        ElementResidualVector storage(Dumux::Detail::LocalDofs::numLocalDofs(elemDisc));

        if constexpr (Concepts::FVElementDiscretization<ElementDiscretization>)
            for (const auto& scv : scvs(elemDisc))
                storage[scv.localDofIndex()] =
                    this->asImp().storageIntegral(elemDisc, elemVars, scv, /*isPreviousTimeLevel=*/false);

        // allow models to contribute additional storage terms (e.g. hybrid CVFE/FE)
        this->asImp().addToElementStorage(storage, this->problem(), element, elemDisc, elemVars, /*isPreviousTimeLevel=*/false);

        return storage;
    }

    /*!
     * \brief Evaluate the inertia operator, the term with the second time derivative
     * \note The inertia operator is zero unless the problem enables it with
     *       `static constexpr bool enableInertia()`. Models then implement
     *       `inertiaIntegral(elemDisc, elemVars, scv)` for control-volume schemes and
     *       may add contributions of other degrees of freedom in addToElementInertia().
     *
     * \param element The element
     * \param elemDisc The element discretization
     * \param elemVars The variables for all local dofs of the element
     */
    ElementResidualVector evalInertia(const Element& element,
                                      const ElementDiscretization& elemDisc,
                                      const ElementVariables& elemVars) const
    {
        ElementResidualVector inertia(Dumux::Detail::LocalDofs::numLocalDofs(elemDisc));
        inertia = 0.0;

        if constexpr (Detail::TimeStepping::enablesInertia<Problem>())
        {
            if constexpr (Concepts::FVElementDiscretization<ElementDiscretization>)
            {
                using Scv = typename ElementDiscretization::SubControlVolume;
                static_assert(requires (const Implementation& impl, const ElementDiscretization& ed,
                                        const ElementVariables& ev, const Scv& scv)
                              { impl.inertiaIntegral(ed, ev, scv); },
                    "The problem enables inertia, so the local residual has to implement inertiaIntegral(elemDisc, elemVars, scv)");

                for (const auto& scv : scvs(elemDisc))
                    inertia[scv.localDofIndex()] += this->asImp().inertiaIntegral(elemDisc, elemVars, scv);
            }

            this->asImp().addToElementInertia(inertia, this->problem(), element, elemDisc, elemVars);
        }

        return inertia;
    }

    ElementResidualVector evalStorage(const Element& element,
                                      const ElementDiscretization& elemDisc,
                                      const ElementVariables& prevElemVars,
                                      const ElementVariables& curElemVars) const
    {
        assert(!this->isStationary() && "no time loop set for storage term evaluation");

        // initialize the residual vector for all local dofs in this element
        ElementResidualVector residual(Dumux::Detail::LocalDofs::numLocalDofs(elemDisc));

        // evaluate the volume terms (storage + source terms)
        // forward to the local residual specialized for the discretization methods
        if constexpr (Concepts::FVElementDiscretization<ElementDiscretization>)
        {
            for (const auto& scv : scvs(elemDisc))
                this->asImp().evalStorage(residual, this->problem(), element, elemDisc, prevElemVars, curElemVars, scv);
        }

        // allow for additional contributions (e.g. hybrid CVFE / FE schemes)
        // discretized in time in the same way as the scv storage terms
        checkStorageHook_();
        ElementResidualVector additionalStorage(residual.size());
        ElementResidualVector additionalPrevStorage(residual.size());
        this->asImp().addToElementStorage(additionalStorage, this->problem(), element, elemDisc, curElemVars, /*isPreviousTimeLevel=*/false);
        this->asImp().addToElementStorage(additionalPrevStorage, this->problem(), element, elemDisc, prevElemVars, /*isPreviousTimeLevel=*/true);
        additionalStorage -= additionalPrevStorage;
        additionalStorage /= timeLoop_->timeStepSize();
        residual += additionalStorage;

        return residual;
    }

    /*!
     * \brief Compute the flux and source
     *
     * \param element The DUNE Codim<0> entity for which the residual
     *                ought to be calculated
     * \param elemDisc The element discretization
     * \param elemVars The variables for all local dofs of the element at the current time level
     */
    ElementResidualVector evalFluxAndSource(const Element& element,
                                            const ElementDiscretization& elemDisc,
                                            const ElementVariables& elemVars) const
    {
        // initialize the residual vector for all local dofs in this element
        ElementResidualVector residual(Dumux::Detail::LocalDofs::numLocalDofs(elemDisc));

        if constexpr (Concepts::FVElementDiscretization<ElementDiscretization>)
        {
            // evaluate the volume terms (storage + source terms)
            // forward to the local residual specialized for the discretization methods
            for (const auto& scv : scvs(elemDisc))
                this->asImp().evalSource(residual, this->problem(), element, elemDisc, elemVars, scv);

            // forward to the local residual specialized for the discretization methods
            // TODO: Provide scvfs range only over interior scvfs
            for (auto&& scvf : scvfs(elemDisc))
                if(!scvf.boundary())
                    this->asImp().evalFlux(residual, this->problem(), element, elemDisc, elemVars, scvf);
        }

        // allow for additional contributions (e.g. hybrid CVFE / FE schemes)
        this->asImp().addToElementFluxAndSourceResidual(residual, this->problem(), element, elemDisc, elemVars);

        // point sources of local dofs without control volume
        this->addPointSourcesOfNonCVLocalDofs(residual, this->problem(), elemDisc, elemVars);

        // add boundary flux contributions
        this->asImp().addBoundaryFluxIntegral(residual, this->problem(), elemDisc, elemVars);

        return residual;
    }

    /*!
     * \brief Add additional storage contributions at one time level (e.g. hybrid CVFE or FE schemes)
     * \note This is the storage itself, not its time derivative. The time discretization is applied
     *       by the caller, as for storageIntegral().
     *
     * \param storage The element storage vector to add to
     * \param problem The problem
     * \param element The element
     * \param elemDisc The element discretization
     * \param elemVars The variables for all local dofs of the element at the given time level
     * \param isPreviousTimeLevel If the variables belong to the previous time level
     */
    void addToElementStorage(ElementResidualVector& storage,
                             const Problem& problem,
                             const Element& element,
                             const ElementDiscretization& elemDisc,
                             const ElementVariables& elemVars,
                             bool isPreviousTimeLevel) const
    {}

    /*!
     * \brief Add inertia contributions of degrees of freedom without control volume (e.g. hybrid CVFE or FE schemes)
     *
     * \param inertia The element inertia vector to add to
     * \param problem The problem
     * \param element The element
     * \param elemDisc The element discretization
     * \param elemVars The variables for all local dofs of the element
     */
    void addToElementInertia(ElementResidualVector& inertia,
                             const Problem& problem,
                             const Element& element,
                             const ElementDiscretization& elemDisc,
                             const ElementVariables& elemVars) const
    {}

    //! add additional flux and source contributions (e.g. hybrid CVFE or FE schemes)
    void addToElementFluxAndSourceResidual(ElementResidualVector& residual,
                                           const Problem& problem,
                                           const Element& element,
                                           const ElementDiscretization& elemDisc,
                                           const ElementVariables& curElemVars) const
    {}

    /*!
     * \brief Add the point sources to the local dofs without control volume
     *
     * The point source integrated against the basis function of the local dof (Galerkin
     * integral of a delta distribution) is the point source multiplied by the value of
     * the basis function at its position. For finite element discretizations this applies to
     * all local dofs. The point sources of the local dofs with control volume are part of
     * the source integral of the control volume.
     *
     * \param residual The element residual vector to add to
     * \param problem The problem providing the point sources
     * \param elemDisc The element discretization
     * \param elemVars The variables for all local dofs of the element
     */
    void addPointSourcesOfNonCVLocalDofs(ElementResidualVector& residual,
                                         const Problem& problem,
                                         const ElementDiscretization& elemDisc,
                                         const ElementVariables& elemVars) const
    {
        if constexpr (Dumux::Detail::LocalDofs::hasNonCVLocalDofsInterface<ElementDiscretization>()
                      && requires { problem.pointSources(); })
        {
            const auto& pointSources = problem.pointSources();
            if constexpr (!std::is_same_v<std::decay_t<decltype(pointSources)>, EmptyPointSources>)
            {
                if (pointSources.empty())
                    return;

                const auto& localBasis = elemDisc.feLocalBasis();
                using ShapeValue = typename std::decay_t<decltype(localBasis)>::Traits::RangeType;
                thread_local std::vector<ShapeValue> shapeValues;
                for (const auto& context : pointSources.contexts(elemDisc, elemDisc.element()))
                {
                    const auto source = pointSources.eval(elemDisc, elemVars, context);
                    localBasis.evaluateFunction(context.localPosition(), shapeValues);
                    for (const auto& localDof : nonCVLocalDofs(elemDisc))
                        residual[localDof.index()].axpy(-shapeValues[localDof.index()][0], source);
                }
            }
        }
    }

    //! add boundary flux contributions
    void addBoundaryFluxIntegral(ElementResidualVector& residual,
                                 const Problem& problem,
                                 const ElementDiscretization& elemDisc,
                                 const ElementVariables& elemVars) const
    {
        if(!elemDisc.hasBoundaryFaces())
            return;

        for (const auto& boundaryFace : boundaryFaces(elemDisc))
        {
            const auto& bcTypes = problem.boundaryTypes(elemDisc, boundaryFace);
            if(!bcTypes.hasFluxBoundary())
                continue;

            if constexpr (Concepts::HybridElementDiscretization<ElementDiscretization>
                       || Concepts::FEElementDiscretization<ElementDiscretization>)
                problem.addFEBoundaryFluxIntegral(residual, elemDisc, elemVars, boundaryFace, bcTypes);

            if constexpr (Concepts::FVElementDiscretization<ElementDiscretization>)
                for(const auto& scvf : scvfs(elemDisc, boundaryFace))
                    problem.addFVBoundaryFluxIntegral(residual, elemDisc, elemVars, scvf, bcTypes);
        }
    }

    // \}

    /*!
     * \name Model specific interface
     * \note The following methods are the model specific implementations of the local residual
     */
    // \{

    /*!
     * \brief Calculate the source term integral of the equation
     *
     * \param elemDisc The element discretization
     * \param elemVars The variables associated with the element stencil
     * \param scv The sub-control volume over which we integrate the source term
     * \param isPreviousTimeLevel If set to true, the storage integral term is evaluated on the previous time level.
     * \note has to be implemented by the model specific residual class
     *
     */
    template<class SubControlVolume>
    NumEqVector storageIntegral(const ElementDiscretization& elemDisc,
                                const ElementVariables& elemVars,
                                const SubControlVolume& scv,
                                bool isPreviousTimeLevel) const
    {
        DUNE_THROW(Dune::NotImplemented, "This model does not implement a storageIntegral method!");
    }

    /*!
     * \brief Calculate the source term integral of the equation
     *
     * \param elemDisc The element discretization
     * \param elemVars The variables associated with the element stencil
     * \param scv The sub-control volume over which we integrate the source term
     * \note This is the default implementation for all models as sources are computed
     *       in the user interface of the problem
     *
     */
    template<class SubControlVolume>
    NumEqVector sourceIntegral(const ElementDiscretization& elemDisc,
                               const ElementVariables& elemVars,
                               const SubControlVolume& scv) const
    {
        NumEqVector source(0.0);

        const auto& problem = this->asImp().problem();
        for (const auto& qpData : Dumux::CVFE::quadratureRule(elemDisc, scv))
            source += qpData.weight() * problem.source(elemDisc, elemVars, qpData.ipData());

        source *= elemVars[scv].extrusionFactor();

        // add contribution from possible point sources
        const auto& pointSources = problem.pointSources();
        if (!pointSources.empty())
            for (const auto& context : pointSources.contexts(elemDisc, scv))
            {
                auto psValues = pointSources.eval(elemDisc, elemVars, context);
                source += psValues;
            }

        return source;
    }

    /*!
     * \brief Calculate the flux integral of the equation
     *
     * \param elemDisc The element discretization
     * \param elemVars The variables associated with the element stencil
     * \param scvf The sub-control volume over which we integrate the flux
     *
     * \note has to be implemented by the model specific residual class
     *
     */
    template<class SubControlVolumeFace>
    NumEqVector fluxIntegral(const ElementDiscretization& elemDisc,
                             const ElementVariables& elemVars,
                             const SubControlVolumeFace& scvf) const
    {
        DUNE_THROW(Dune::NotImplemented, "This model does not implement a fluxIntegral method!");
    }

    /*!
     * \brief Add the analytic derivatives of the storage term to the element Jacobian
     *
     * \param elemJac The element Jacobian, indexed by *local* dof index
     * \param problem The problem to solve
     * \param element The DUNE Codim<0> entity the derivatives are computed for
     * \param elemDisc The element discretization
     * \param elemVars The variables for all local dofs of the element at the current time level
     *
     * Add \f$ \partial/\partial u_j \f$ of the storage at the current time level, everything
     * \ref evalStorageCurrentLevel contributes, into \c elemJac[i][j][eqIdx][pvIdx], for every
     * pair of local dofs \f$ (i,j) \f$ of this element. This is the derivative of the storage
     * itself: the assembler applies the time discretization, e.g. the division by the time step
     * size of the implicit Euler method or the weight of the storage operator of an implicit solve.
     *
     * \note only called for instationary problems
     * \note has to be implemented by the model specific residual class to use DiffMethod::analytic
     */
    template<class ElementJacobianMatrix>
    void addStorageJacobian(ElementJacobianMatrix& elemJac,
                            const Problem& problem,
                            const Element& element,
                            const ElementDiscretization& elemDisc,
                            const ElementVariables& elemVars) const
    {
        DUNE_THROW(Dune::NotImplemented,
                   "This model does not implement an addStorageJacobian method, which "
                   "DiffMethod::analytic requires for an instationary problem. "
                   "Use DiffMethod::numeric instead.");
    }

    /*!
     * \brief Add the analytic derivatives of the inertia operator to the element Jacobian
     *
     * \param elemJac The element Jacobian, indexed by *local* dof index
     * \param problem The problem to solve
     * \param element The DUNE Codim<0> entity the derivatives are computed for
     * \param elemDisc The element discretization
     * \param elemVars The variables for all local dofs of the element
     *
     * Add \f$ \partial/\partial u_j \f$ of everything \ref evalInertia contributes into
     * \c elemJac[i][j][eqIdx][pvIdx], for every pair of local dofs \f$ (i,j) \f$ of this element.
     * The assembler applies the weight of the inertia operator.
     *
     * \note only called for problems that enable inertia
     * \note has to be implemented by the model specific residual class to use DiffMethod::analytic
     */
    template<class ElementJacobianMatrix>
    void addInertiaJacobian(ElementJacobianMatrix& elemJac,
                            const Problem& problem,
                            const Element& element,
                            const ElementDiscretization& elemDisc,
                            const ElementVariables& elemVars) const
    {
        DUNE_THROW(Dune::NotImplemented,
                   "This model does not implement an addInertiaJacobian method, which "
                   "DiffMethod::analytic requires for a problem with inertia. "
                   "Use DiffMethod::numeric instead.");
    }

    /*!
     * \brief Add the analytic derivatives of the flux and source terms to the element Jacobian
     *
     * \param elemJac The element Jacobian, indexed by *local* dof index
     * \param problem The problem to solve
     * \param element The DUNE Codim<0> entity the derivatives are computed for
     * \param elemDisc The element discretization
     * \param elemVars The variables for all local dofs of the element at the current time level
     *
     * Add \f$ \partial/\partial u_j \f$ of everything \ref evalFluxAndSource contributes into
     * \c elemJac[i][j][eqIdx][pvIdx]: the fluxes, the negated sources, the boundary flux integrals
     * and the element integrals a hybrid scheme adds for its Galerkin-tested local dofs. The
     * assembler zeroes \c elemJac before the call and scatters it afterwards, so only add to it.
     * The derivatives of the storage term belong in \ref addStorageJacobian.
     *
     * \note has to be implemented by the model specific residual class to use DiffMethod::analytic
     */
    template<class ElementJacobianMatrix>
    void addFluxAndSourceJacobian(ElementJacobianMatrix& elemJac,
                                  const Problem& problem,
                                  const Element& element,
                                  const ElementDiscretization& elemDisc,
                                  const ElementVariables& elemVars) const
    {
        DUNE_THROW(Dune::NotImplemented,
                   "This model does not implement an addFluxAndSourceJacobian method, which "
                   "DiffMethod::analytic requires. Use DiffMethod::numeric instead.");
    }

    // \}

    /*!
     * \name Discretization specific interface
     * \note The following methods are the discretization specific wrapper methods
     */
    // \{

    /*!
     * \brief Compute the storage local residual, i.e. the deviation of the
     *        storage term from zero for instationary problems.
     *
     * \param residual The residual vector to fill
     * \param problem The problem to solve
     * \param element The DUNE Codim<0> entity for which the residual
     *                ought to be calculated
     * \param elemDisc The element discretization
     * \param prevElemVars The variables for all local dofs of the element at the previous time level
     * \param curElemVars The variables for all local dofs of the element at the current  time level
     * \param scv The sub control volume the storage term is integrated over
     */
    template<class SubControlVolume>
    void evalStorage(ElementResidualVector& residual,
                     const Problem& problem,
                     const Element& element,
                     const ElementDiscretization& elemDisc,
                     const ElementVariables& prevElemVars,
                     const ElementVariables& curElemVars,
                     const SubControlVolume& scv) const
    {
        // mass balance within the element. this is the
        // \f$\frac{\partial S}{\partial t}\f$ term if using implicit or explicit
        // euler as time discretization.
        //
        // TODO: We might need a more explicit way for
        // doing the time discretization...

        //! Compute storage with the model specific storage residual
        NumEqVector prevStorage = this->asImp().storageIntegral(elemDisc, prevElemVars, scv, /*previous time level?*/true);
        NumEqVector storage = this->asImp().storageIntegral(elemDisc, curElemVars, scv, /*previous time level?*/false);

        storage -= prevStorage;
        storage /= timeLoop_->timeStepSize();

        residual[scv.localDofIndex()] += storage;
    }

    /*!
     * \brief Compute the source local residual, i.e. the deviation of the
     *        source term from zero.
     *
     * \param residual The residual vector to fill
     * \param problem The problem to solve
     * \param element The DUNE Codim<0> entity for which the residual
     *                ought to be calculated
     * \param elemDisc The element discretization
     * \param curElemVars The variables for all local dofs of the element at the current time level
     * \param scv The sub control volume the source term is integrated over
     */
    template<class SubControlVolume>
    void evalSource(ElementResidualVector& residual,
                    const Problem& problem,
                    const Element& element,
                    const ElementDiscretization& elemDisc,
                    const ElementVariables& curElemVars,
                    const SubControlVolume& scv) const
    {
        //! Compute source with the model specific residual
        NumEqVector source = this->asImp().sourceIntegral(elemDisc, curElemVars, scv);
        //! subtract source from local rate (sign convention in user interface)
        residual[scv.localDofIndex()] -= source;
    }

    /*!
     * \brief Compute the fluxes of the local residual
     * \param residual The residual vector to fill
     * \param problem The problem to solve
     * \param element The DUNE Codim<0> entity for which the residual
     *                ought to be calculated
     * \param elemDisc The element discretization
     * \param elemVars The variables for all local dofs of the element at the current time level
     * \param scvf The sub control volume face the flux term is integrated over
     */
    template<class SubControlVolumeFace>
    void evalFlux(ElementResidualVector& residual,
                  const Problem& problem,
                  const Element& element,
                  const ElementDiscretization& elemDisc,
                  const ElementVariables& elemVars,
                  const SubControlVolumeFace& scvf) const {}

    /*!
     * \brief Compute the fluxes of the local residual
     *
     * \param problem The problem to solve
     * \param element The DUNE Codim<0> entity for which the residual
     *                ought to be calculated
     * \param elemDisc The element discretization
     * \param elemVars The variables for all local dofs of the element at the current time level
     * \param scvf The sub control volume face the flux term is integrated over
     */
    template<class SubControlVolumeFace>
    NumEqVector evalFlux(const Problem& problem,
                         const Element& element,
                         const ElementDiscretization& elemDisc,
                         const ElementVariables& elemVars,
                         const SubControlVolumeFace& scvf) const
    {
        return asImp().evalFlux(problem, element, elemDisc, elemVars, scvf);
    }

    //\}

    /*!
     * \name Interfaces accessed by local residual implementations
     */
    // \{

    //! the problem
    const Problem& problem() const
    { return *problem_; }

    //! the time loop for instationary problems
    //! calling this for stationary leads to undefined behaviour
    const TimeLoop& timeLoop() const
    { return *timeLoop_; }

    //! returns true if the residual is stationary
    bool isStationary() const
    { return !timeLoop_; }

    // \}

protected:
    Implementation& asImp()
    { return *static_cast<Implementation*>(this); }

    const Implementation& asImp() const
    { return *static_cast<const Implementation*>(this); }

private:
    static constexpr void checkStorageHook_()
    {
        static_assert(!requires { &Implementation::addToElementStorageResidual; },
            "addToElementStorageResidual(prevElemVars, curElemVars) is not called anymore. "
            "Implement addToElementStorage(..., elemVars, isPreviousTimeLevel) returning the storage at one time level.");
    }

    const Problem* problem_; //!< the problem we are assembling this residual for
    const TimeLoop* timeLoop_; //!< the time loop for instationary problems
};

} // end namespace Dumux::Experimental

#endif
