// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \ingroup NavierStokesModel
 * \copydoc Dumux::NavierStokesMomentumFluxCVFE
 */
#ifndef DUMUX_NAVIERSTOKES_MOMENTUM_CVFE_FLUXVARIABLES_HH
#define DUMUX_NAVIERSTOKES_MOMENTUM_CVFE_FLUXVARIABLES_HH

#include <concepts>

#include <dune/common/fmatrix.hh>
#include <dune/istl/scaledidmatrix.hh>

#include <dumux/common/math.hh>
#include <dumux/common/exceptions.hh>
#include <dumux/common/parameters.hh>
#include <dumux/common/concepts/ipdata_.hh>

#include <dumux/discretization/cvfe/localdof.hh>

#include <dumux/discretization/extrusion.hh>

namespace Dumux::Detail {

/*!
 * \ingroup NavierStokesModel
 * \brief The divergence of the velocity at an interpolation point. In the meridian plane of an axisymmetric
 *        problem, it contains the hoop strain rate \f$ u_r/r \f$ in addition to the trace of the velocity gradient.
 *
 * \param velocityGradient The velocity gradient at the interpolation point
 * \param velocity The velocity at the interpolation point
 * \param globalPos The position of the interpolation point, which must not lie on the rotation axis
 */
template<class GridDiscretization, class Tensor, class Velocity, class GlobalPosition>
auto navierStokesVelocityDivergence(const Tensor& velocityGradient,
                                    const Velocity& velocity,
                                    const GlobalPosition& globalPos)
{
    auto divergence = trace(velocityGradient);

    using Extrusion = Extrusion_t<GridDiscretization>;
    if constexpr (GridDiscretization::GridView::dimension == 2 && isRotationalExtrusion<Extrusion>)
        divergence += velocity[Extrusion::radialAxis]/globalPos[Extrusion::radialAxis];

    return divergence;
}

} // end namespace Dumux::Detail

namespace Dumux {

/*!
 * \ingroup NavierStokesModel
 * \brief Context for computing fluxes
 *
 * \tparam Problem the problem type to solve
 * \tparam ElementDiscretization the element geometry type
 * \tparam ElementVariables the element variables type
 * \tparam ElementFluxVariablesCache the element flux variables cache type
 */
template<class Problem,
         class ElementDiscretization,
         class ElementVariables,
         class ElementFluxVariablesCache>
class NavierStokesMomentumFluxContext
{
    using Element = typename ElementDiscretization::Element;
    using SubControlVolumeFace = typename ElementDiscretization::SubControlVolumeFace;
public:

    //! Initialize the flux variables storing some temporary pointers
    NavierStokesMomentumFluxContext(
        const Problem& problem,
        const ElementDiscretization& elemDisc,
        const ElementVariables& elemVars,
        const ElementFluxVariablesCache& elemFluxVarsCache,
        const SubControlVolumeFace& scvf
    )
    : problem_(problem)
    , elemDisc_(elemDisc)
    , elemVars_(elemVars)
    , elemFluxVarsCache_(elemFluxVarsCache)
    , scvf_(scvf)
    {}

    const Problem& problem() const
    { return problem_; }

    const Element& element() const
    { return elemDisc_.element(); }

    const SubControlVolumeFace& scvFace() const
    { return scvf_; }

    const ElementDiscretization& elemDisc() const
    { return elemDisc_; }

    const ElementVariables& elemVars() const
    { return elemVars_; }

    const ElementFluxVariablesCache& elemFluxVarsCache() const
    { return elemFluxVarsCache_; }

private:
    const Problem& problem_;
    const ElementDiscretization& elemDisc_;
    const ElementVariables& elemVars_;
    const ElementFluxVariablesCache& elemFluxVarsCache_;
    const SubControlVolumeFace& scvf_;
};

/*!
 * \ingroup NavierStokesModel
 * \brief The flux variables class for the Navier-Stokes model using control-volume finite element schemes
 */
template<class GridGeometry, class NumEqVector>
class NavierStokesMomentumFluxCVFE
{
    using GridView = typename GridGeometry::GridView;
    using Element = typename GridView::template Codim<0>::Entity;
    using Scalar = typename NumEqVector::value_type;

    using Extrusion = Extrusion_t<GridGeometry>;

    static constexpr int dim = GridView::dimension;
    static constexpr int dimWorld = GridView::dimensionworld;

    using Tensor = Dune::FieldMatrix<Scalar, dim, dimWorld>;
    static_assert(NumEqVector::dimension == dimWorld, "Wrong dimension of velocity vector");

public:
    /*!
     * \brief Returns the advective momentum flux
     *
     * By default, the momentum density is upwinded, with the density at the dof of each side.
     * With `Flux.UpwindMomentumDensity = false`, the density at the interpolation point multiplies
     * the upwinded velocity instead.
     */
    template<class Context>
    NumEqVector advectiveMomentumFlux(const Context& context) const
    {
        if (!context.problem().enableInertiaTerms())
            return NumEqVector(0.0);

        const auto& elemDisc = context.elemDisc();
        const auto& elemVars = context.elemVars();
        const auto& scvf = context.scvFace();
        const auto& fluxVarCache = context.elemFluxVarsCache()[scvf];
        const auto& shapeValues = fluxVarCache.shapeValues();

        // interpolate velocity at scvf
        NumEqVector v(0.0);
        for (const auto& localDof : localDofs(elemDisc))
            v.axpy(shapeValues[localDof.index()][0], elemVars[localDof.index()].velocity());

        const auto vn = v*scvf.unitOuterNormal();
        const auto& insideScv = elemDisc.scv(scvf.insideScvIdx());
        const auto& outsideScv = elemDisc.scv(scvf.outsideScvIdx());
        const auto& insideVars = elemVars[insideScv];
        const auto& outsideVars = elemVars[outsideScv];
        static const auto upwindWeight = getParamFromGroup<Scalar>(context.problem().paramGroup(), "Flux.UpwindWeight");
        static const bool upwindMomentumDensity
            = getParamFromGroup<bool>(context.problem().paramGroup(), "Flux.UpwindMomentumDensity", true);

        NumEqVector advectiveTermIntegrand;
        if (upwindMomentumDensity)
        {
            const NumEqVector insideMomentum = context.problem().density(context.element(), elemDisc, ipData(elemDisc, insideScv))*insideVars.velocity();
            const NumEqVector outsideMomentum = context.problem().density(context.element(), elemDisc, ipData(elemDisc, outsideScv))*outsideVars.velocity();
            const auto& upwindMomentum = vn > 0 ? insideMomentum : outsideMomentum;
            const auto& downwindMomentum = vn > 0 ? outsideMomentum : insideMomentum;
            advectiveTermIntegrand = vn * (upwindWeight * upwindMomentum + (1.0-upwindWeight)*downwindMomentum);
        }
        else
        {
            const Scalar density = context.problem().density(context.element(), elemDisc, fluxVarCache.ipData());
            const auto& upwindVelocity = vn > 0 ? insideVars.velocity() : outsideVars.velocity();
            const auto& downwindVelocity = vn > 0 ? outsideVars.velocity() : insideVars.velocity();
            advectiveTermIntegrand = density*vn * (upwindWeight * upwindVelocity + (1.0-upwindWeight)*downwindVelocity);
        }

        return advectiveTermIntegrand * Extrusion::area(elemDisc, scvf) * insideVars.extrusionFactor();
    }

    /*!
     * \brief Returns the diffusive momentum flux due to viscous forces
     */
    template<class Context>
    NumEqVector diffusiveMomentumFlux(const Context& context) const
    {
        const auto& element = context.element();
        const auto& elemDisc = context.elemDisc();
        const auto& elemVars = context.elemVars();
        const auto& scvf = context.scvFace();
        const auto& fluxVarCache = context.elemFluxVarsCache()[scvf];

        // interpolate velocity gradient at scvf
        Tensor gradV(0.0);
        for (const auto& localDof : localDofs(elemDisc))
        {
            const auto& vars = elemVars[localDof];
            for (int dir = 0; dir < dim; ++dir)
                gradV[dir].axpy(vars.velocity(dir), fluxVarCache.gradN(localDof.index()));
        }

        // get viscosity from the problem
        const auto mu = context.problem().effectiveViscosity(element, elemDisc, fluxVarCache.ipData());

        static const bool enableUnsymmetrizedVelocityGradient
            = getParamFromGroup<bool>(context.problem().paramGroup(), "FreeFlow.EnableUnsymmetrizedVelocityGradient", false);

        // compute -mu*gradV*n*dA
        NumEqVector diffusiveFlux = enableUnsymmetrizedVelocityGradient ?
                mv(gradV, scvf.unitOuterNormal())
                : mv(gradV + getTransposed(gradV),scvf.unitOuterNormal());

        diffusiveFlux *= -mu;

        static const bool enableDilatationTerm = getParamFromGroup<bool>(context.problem().paramGroup(), "FreeFlow.EnableDilatationTerm", false);
        if (enableDilatationTerm)
        {
            NumEqVector v(0.0);
            for (const auto& localDof : localDofs(elemDisc))
                v.axpy(fluxVarCache.shapeValues()[localDof.index()][0], elemVars[localDof.index()].velocity());

            const auto divergence = Detail::navierStokesVelocityDivergence<GridGeometry>(gradV, v, fluxVarCache.ipData().global());
            diffusiveFlux += 2.0/3.0 * mu * divergence * scvf.unitOuterNormal();
        }

        diffusiveFlux *= Extrusion::area(elemDisc, scvf) * elemVars[elemDisc.scv(scvf.insideScvIdx())].extrusionFactor();
        return diffusiveFlux;
    }

    template<class Context>
    NumEqVector pressureContribution(const Context& context) const
    {
        const auto& element = context.element();
        const auto& elemDisc = context.elemDisc();
        const auto& elemVars = context.elemVars();
        const auto& scvf = context.scvFace();
        const auto& fluxVarCache = context.elemFluxVarsCache()[scvf];

        // The pressure force needs to take the extruded scvf area into account
        const auto pressure = context.problem().pressure(element, elemDisc, fluxVarCache.ipData());

        // The pressure contribution calculated above might have a much larger numerical value compared to the viscous or inertial forces.
        // This may lead to numerical inaccuracies due to loss of significance (cancellation) for the final residual value.
        // In the end, we are only interested in a pressure gradient between the two relevant faces so we can
        // subtract a constant reference value from the actual pressure contribution.
        const auto referencePressure = context.problem().referencePressure();

        NumEqVector pn(scvf.unitOuterNormal());
        pn *= (pressure-referencePressure)*Extrusion::area(elemDisc, scvf)*elemVars[elemDisc.scv(scvf.insideScvIdx())].extrusionFactor();

        return pn;
    }
};

} // end namespace Dumux

namespace Dumux::Experimental {

/*!
 * \ingroup NavierStokesModel
 * \brief Momentum flux of the Navier-Stokes equations for control-volume finite element schemes,
 *        evaluated at an interpolation point
 *
 * \tparam Scalar the scalar type for scalar physical quantities
 * \tparam GridDiscretization the grid discretization
 */
template<class Scalar, class GridDiscretization>
class CVFENavierStokesMomentumFluxAtIp
{
    using GridView = typename GridDiscretization::GridView;
    using Element = typename GridView::template Codim<0>::Entity;
    using GlobalPosition = typename Element::Geometry::GlobalCoordinate;
    using ElementDiscretization = typename GridDiscretization::LocalView;
    using Extrusion = Extrusion_t<GridDiscretization>;

    static constexpr int dimWorld = GridView::dimensionworld;

public:
    //! If the grid is the meridian plane of an axisymmetric (torsion-free) problem
    static constexpr bool isAxisymmetric = GridView::dimension == 2 && isRotationalExtrusion<Extrusion>;

    using Tensor = Dune::FieldMatrix<Scalar, dimWorld, dimWorld>;
    using PressureTensor = Dune::ScaledIdentityMatrix<Scalar, dimWorld>;

    /*!
     * \brief Returns the velocity at an interpolation point
     *
     * \param elemDisc The element discretization
     * \param elemVars The variables for all local dofs of the element
     * \param ipData The interpolation point data
     */
    template<class ElementVariables, Concept::IpData IpData>
    static GlobalPosition velocity(const ElementDiscretization& elemDisc,
                                   const ElementVariables& elemVars,
                                   const IpData& ipData)
    { return velocity(elemDisc, elemVars, cache(elemVars, ipData)); }

    /*!
     * \brief Returns the velocity at an interpolation point
     *
     * \param elemDisc The element discretization
     * \param elemVars The variables for all local dofs of the element
     * \param ipCache The interpolation point cache
     */
    template<class ElementVariables, class IpCache>
    static GlobalPosition velocity(const ElementDiscretization& elemDisc,
                                   const ElementVariables& elemVars,
                                   const IpCache& ipCache)
    {
        const auto& shapeValues = ipCache.shapeValues();

        GlobalPosition velocity(0.0);
        for (const auto& localDof : localDofs(elemDisc))
            velocity.axpy(shapeValues[localDof.index()][0], elemVars[localDof.index()].velocity());

        return velocity;
    }

    /*!
     * \brief Returns the velocity gradient at an interpolation point
     *
     * \param elemDisc The element discretization
     * \param elemVars The variables for all local dofs of the element
     * \param ipData The interpolation point data
     */
    template<class ElementVariables, Concept::IpData IpData>
    static Tensor velocityGradient(const ElementDiscretization& elemDisc,
                                   const ElementVariables& elemVars,
                                   const IpData& ipData)
    { return velocityGradient(elemDisc, elemVars, cache(elemVars, ipData)); }

    /*!
     * \brief Returns the velocity gradient at an interpolation point
     *
     * \param elemDisc The element discretization
     * \param elemVars The variables for all local dofs of the element
     * \param ipCache The interpolation point cache
     */
    template<class ElementVariables, class IpCache>
    static Tensor velocityGradient(const ElementDiscretization& elemDisc,
                                   const ElementVariables& elemVars,
                                   const IpCache& ipCache)
    {
        Tensor gradV(0.0);
        for (const auto& localDof : localDofs(elemDisc))
        {
            const auto& vars = elemVars[localDof.index()];
            for (int dir = 0; dir < dimWorld; ++dir)
                gradV[dir].axpy(vars.velocity(dir), ipCache.gradN(localDof.index()));
        }

        return gradV;
    }

    /*!
     * \brief Returns the diffusive part of the flux tensor at an interpolation point
     *
     * \param problem The problem
     * \param element The element
     * \param elemDisc The element discretization
     * \param elemVars The variables for all local dofs of the element
     * \param ipData The interpolation point data
     */
    template<class Problem, class ElementVariables, Concept::IpData IpData>
    static Tensor diffusiveFluxTerm(const Problem& problem,
                                    const Element& element,
                                    const ElementDiscretization& elemDisc,
                                    const ElementVariables& elemVars,
                                    const IpData& ipData)
    { return diffusiveFluxTerm(problem, element, elemDisc, elemVars, ipData, cache(elemVars, ipData)); }

    /*!
     * \brief Returns the diffusive part of the flux tensor at an interpolation point
     *
     * \param problem The problem
     * \param element The element
     * \param elemDisc The element discretization
     * \param elemVars The variables for all local dofs of the element
     * \param ipData The interpolation point data
     * \param ipCache The interpolation point cache
     */
    template<class Problem, class ElementVariables, Concept::IpData IpData, class IpCache>
    static Tensor diffusiveFluxTerm(const Problem& problem,
                                    const Element& element,
                                    const ElementDiscretization& elemDisc,
                                    const ElementVariables& elemVars,
                                    const IpData& ipData,
                                    const IpCache& ipCache)
    {
        static const bool enableUnsymmetrizedVelocityGradient
            = getParamFromGroup<bool>(problem.paramGroup(), "FreeFlow.EnableUnsymmetrizedVelocityGradient", false);
        static const bool enableDilatationTerm
            = getParamFromGroup<bool>(problem.paramGroup(), "FreeFlow.EnableDilatationTerm", false);

        const auto gradV = velocityGradient(elemDisc, elemVars, ipCache);
        const Scalar mu = problem.effectiveViscosity(element, elemDisc, ipData);

        Tensor fluxTerm = enableUnsymmetrizedVelocityGradient ? gradV : gradV + getTransposed(gradV);
        fluxTerm *= -mu;

        if (enableDilatationTerm)
        {
            const Scalar dilatation = 2.0/3.0 * mu * Dumux::Detail::navierStokesVelocityDivergence<GridDiscretization>(
                gradV, velocity(elemDisc, elemVars, ipCache), ipData.global()
            );
            for (int dir = 0; dir < dimWorld; ++dir)
                fluxTerm[dir][dir] += dilatation;
        }

        return fluxTerm;
    }

    /*!
     * \brief Returns the pressure part of the flux tensor at an interpolation point
     *
     * \param problem The problem
     * \param element The element
     * \param elemDisc The element discretization
     * \param ipData The interpolation point data
     */
    template<class Problem, Concept::IpData IpData>
    static PressureTensor pressureFluxTerm(const Problem& problem,
                                           const Element& element,
                                           const ElementDiscretization& elemDisc,
                                           const IpData& ipData)
    { return PressureTensor(problem.pressure(element, elemDisc, ipData) - problem.referencePressure()); }

    /*!
     * \brief Returns the advective part of the flux tensor at an interpolation point
     *
     * \param elemDisc The element discretization
     * \param elemVars The variables for all local dofs of the element
     * \param ipData The interpolation point data
     * \param transportedMomentum The transported momentum
     * \param transportingVelocity The transporting velocity
     */
    template<class ElementVariables, Concept::IpData IpData,
             class TransportedMomentum, class TransportingVelocity>
        requires std::invocable<TransportedMomentum, const ElementDiscretization&, const ElementVariables&, const IpData&>
              && std::invocable<TransportingVelocity, const ElementDiscretization&, const ElementVariables&, const IpData&>
    static Tensor advectiveFluxTerm(const ElementDiscretization& elemDisc,
                                    const ElementVariables& elemVars,
                                    const IpData& ipData,
                                    const TransportedMomentum& transportedMomentum,
                                    const TransportingVelocity& transportingVelocity)
    {
        const GlobalPosition momentum = transportedMomentum(elemDisc, elemVars, ipData);
        const GlobalPosition velocity = transportingVelocity(elemDisc, elemVars, ipData);

        Tensor fluxTerm(0.0);
        for (int i = 0; i < dimWorld; ++i)
            fluxTerm[i].axpy(momentum[i], velocity);

        return fluxTerm;
    }

    /*!
     * \brief Returns the additional source term of the radial momentum balance of axisymmetric problems
     *        at an interpolation point, see \cite Ferziger2020 (Chapter 9.9, Eq. (9.81))
     *
     * The divergence of the momentum flux in cylindrical coordinates contains the hoop component of the stress
     * divided by the radius \f$ r \f$, which yields the source term \f$ (p - p_\mathrm{ref})/r - 2\mu u_r/r^2 \f$
     * (\f$ \mu u_r/r^2 \f$ for the unsymmetrized velocity gradient), and with the dilatation term additionally
     * \f$ \frac{2}{3}\mu(\nabla\cdot\mathbf{u})/r \f$.
     *
     * \param problem The problem
     * \param element The element
     * \param elemDisc The element discretization
     * \param ipData The interpolation point data
     * \param velocity The velocity at the interpolation point
     * \param velocityGradient The velocity gradient at the interpolation point
     * \note The interpolation point must not lie on the rotation axis.
     */
    template<class Problem, Concept::IpData IpData>
        requires (isAxisymmetric)
    static Scalar axisymmetricRadialSourceTerm(const Problem& problem,
                                               const Element& element,
                                               const ElementDiscretization& elemDisc,
                                               const IpData& ipData,
                                               const GlobalPosition& velocity,
                                               const Tensor& velocityGradient)
    {
        static const bool enableUnsymmetrizedVelocityGradient
            = getParamFromGroup<bool>(problem.paramGroup(), "FreeFlow.EnableUnsymmetrizedVelocityGradient", false);
        static const bool enableDilatationTerm
            = getParamFromGroup<bool>(problem.paramGroup(), "FreeFlow.EnableDilatationTerm", false);
        const Scalar hoopStressFactor = enableUnsymmetrizedVelocityGradient ? 1.0 : 2.0;

        const Scalar r = ipData.global()[Extrusion::radialAxis];
        Scalar viscousHoopStress = hoopStressFactor*velocity[Extrusion::radialAxis]/r;
        if (enableDilatationTerm)
            viscousHoopStress -= 2.0/3.0*Dumux::Detail::navierStokesVelocityDivergence<GridDiscretization>(
                velocityGradient, velocity, ipData.global()
            );
        viscousHoopStress *= problem.effectiveViscosity(element, elemDisc, ipData);

        return (problem.pressure(element, elemDisc, ipData) - problem.referencePressure() - viscousHoopStress)/r;
    }
};

} // end namespace Dumux::Experimental

#endif
