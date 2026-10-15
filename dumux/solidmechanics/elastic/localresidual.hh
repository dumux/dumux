// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \ingroup Elastic
 * \brief Element-wise calculation of the local residual for problems
 *        using the elastic model considering linear elasticity.
 */
#ifndef DUMUX_SOLIDMECHANICS_ELASTIC_LOCAL_RESIDUAL_HH
#define DUMUX_SOLIDMECHANICS_ELASTIC_LOCAL_RESIDUAL_HH

#include <ranges>
#include <type_traits>

#include <dune/common/fvector.hh>
#include <dune/common/fmatrix.hh>

#include <dumux/common/parameters.hh>
#include <dumux/common/properties.hh>
#include <dumux/common/numeqvector.hh>
#include <dumux/common/typetraits/localdofs_.hh>
#include <dumux/discretization/defaultlocaloperator.hh>
#include <dumux/discretization/extrusion.hh>
#include <dumux/discretization/cvfe/quadraturerules.hh>
#include <dumux/discretization/fem/interpolationpointdata.hh>

namespace Dumux {

/*!
 * \ingroup Elastic
 * \brief Element-wise calculation of the local residual for problems
 *        using the elastic model considering linear elasticity.
 *
 * Two assembly interfaces are supported, chosen by the grid variables. With
 * `FVGridVariables` (`FVAssembler`), the residual uses the volume variables, the stress type and
 * the problem's `neumann`/`dirichlet` interface. With `Experimental::GridVariables`
 * (`Experimental::Assembler`), it is written in terms of local degrees of freedom: degrees of
 * freedom with a control volume are tested with its indicator function, all others with their
 * basis function. The problem then provides the body force as `source(elemDisc, elemVars, ipData)`,
 * boundary terms as `boundaryFlux(elemDisc, elemVars, ipData)` and Dirichlet conditions as
 * constraints, and the spatial parameters provide `lameParams(elemDisc, ipData)`. Problems that
 * enable inertia (`static constexpr bool enableInertia()`) solve elastodynamics with the inertia
 * term \f$ \rho_s \mathbf{u} \f$ (time integration with a second-order time stepper), and the
 * spatial parameters then also provide `solidDensity(elemDisc, ipData)`.
 *
 * With a rotational extrusion of a 2D grid (`RotationalExtrusion<radAx>`, axisymmetric and torsion-free), the
 * grid is the meridian plane with the radius \f$ R \f$ as coordinate `radAx` and the axis at \f$ R = 0 \f$.
 * The extrusion contributes the factor \f$ 2\pi R \f$ to all quadrature weights, and the hoop strain
 * \f$ \varepsilon_{\Theta\Theta} = u_R/R \f$ enters the stress,
 * \f[ \boldsymbol{\sigma} = \lambda (\nabla \cdot \mathbf{u} + u_R/R) \mathbf{I} + 2\mu \boldsymbol{\varepsilon}, \quad
 *     \sigma_{\Theta\Theta} = \lambda (\nabla \cdot \mathbf{u} + u_R/R) + 2\mu u_R/R, \f]
 * and the radial momentum balance has the additional term \f$ \sigma_{\Theta\Theta}/R \f$,
 * \f[ -\frac{1}{R} \frac{\partial (R \sigma_{RR})}{\partial R} - \frac{\partial \sigma_{RZ}}{\partial Z}
 *     + \frac{\sigma_{\Theta\Theta}}{R} = f_R. \f]
 * It is added as a body force \f$ -\sigma_{\Theta\Theta}/R \, \mathbf{e}_R \f$ to the control volume integral and as
 * \f$ \int \sigma_{\Theta\Theta} w_R / R \f$ to the Galerkin terms. No quadrature point may lie on the axis.
 * This is only implemented for the assembly with local degrees of freedom.
 */
template<class TypeTag>
class ElasticLocalResidual
: public DiscretizationDefaultLocalOperator<TypeTag>
{
    using GridGeometry = GetPropType<TypeTag, Properties::GridGeometry>;
    using ParentType = DiscretizationDefaultLocalOperator<TypeTag>;

    using GridView = typename GridGeometry::GridView;
    using Element = typename GridView::template Codim<0>::Entity;

    using Problem = GetPropType<TypeTag, Properties::Problem>;
    using Indices = typename GetPropType<TypeTag, Properties::ModelTraits>::Indices;
    using FVElementGeometry = typename GridGeometry::LocalView;
    using NumEqVector = Dumux::NumEqVector<GetPropType<TypeTag, Properties::PrimaryVariables>>;

    // class assembling the stress tensor
    using StressType = GetPropType<TypeTag, Properties::StressType>;

    static constexpr int dim = GridView::dimension;
    static constexpr int dimWorld = GridView::dimensionworld;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using Tensor = Dune::FieldMatrix<Scalar, dim, dimWorld>;

    using Extrusion = Extrusion_t<GridGeometry>;
    static constexpr bool isAxisymmetric = dim == 2 && isRotationalExtrusion<Extrusion>;
    static_assert(dim == 2 || !isRotationalExtrusion<Extrusion>, "Rotational extrusion is only implemented for 2D grids");
    static_assert(!std::is_same_v<Extrusion, SphericalExtrusion>, "Spherical extrusion is not implemented");

    //! The in-plane stress and, for a rotational extrusion, the hoop stress at an interpolation point
    struct Stress
    {
        Tensor inPlane;
        Scalar hoop = 0.0;
    };

public:
    using ParentType::ParentType;

    /*!
     * \brief For the elastic model the storage term is zero since
     *        we neglect inertia forces.
     *
     * \param problem The problem
     * \param scv The sub control volume
     * \param volVars The current or previous volVars
     */
    template<class SubControlVolume, class VolumeVariables>
    NumEqVector computeStorage(const Problem& problem,
                               const SubControlVolume& scv,
                               const VolumeVariables& volVars) const
    {
        return NumEqVector(0.0);
    }

    /*!
     * \brief The inertia term \f$ \rho_s \mathbf{u} \f$, whose second time derivative is the
     *        acceleration term \f$ \rho_s \partial^2 \mathbf{u}/\partial t^2 \f$ (mass lumped)
     * \note Used by the assemblers of time integration methods if the problem enables inertia
     *       with `static constexpr bool enableInertia()`.
     */
    template<class SubControlVolume, class VolumeVariables>
    NumEqVector computeInertia(const Problem& problem,
                               const Element& element,
                               const SubControlVolume& scv,
                               const VolumeVariables& volVars) const
    {
        NumEqVector inertia(0.0);
        for (int dir = 0; dir < dim; ++dir)
            inertia[Indices::momentum(dir)] = volVars.solidDensity()*volVars.displacement(dir);
        return inertia;
    }

    /*!
     * \brief Evaluates the force in all grid directions acting
     *        on a face of a sub-control volume.
     *
     * \param problem The problem
     * \param element The current element.
     * \param fvGeometry The finite-volume geometry
     * \param elemVolVars The volume variables of the current element
     * \param scvf The sub control volume face to compute the flux on
     * \param elemFluxVarsCache The cache related to flux computation
     */
    template<class ElementVolumeVariables, class SubControlVolumeFace, class ElementFluxVariablesCache>
    NumEqVector computeFlux(const Problem& problem,
                            const Element& element,
                            const FVElementGeometry& fvGeometry,
                            const ElementVolumeVariables& elemVolVars,
                            const SubControlVolumeFace& scvf,
                            const ElementFluxVariablesCache& elemFluxVarsCache) const
    {
        static_assert(!isAxisymmetric, "Rotational extrusion is only implemented for the assembly with local degrees of freedom");

        // obtain force on the face from stress type
        return StressType::force(problem, element, fvGeometry, elemVolVars, scvf, elemFluxVarsCache);
    }

    /*!
     * \brief Calculate the source term of the equation
     *
     * \param problem The problem to solve
     * \param element The DUNE Codim<0> entity for which the residual
     *                ought to be calculated
     * \param fvGeometry The finite-volume geometry of the element
     * \param elemVolVars The volume variables associated with the element stencil
     * \param scv The sub-control volume over which we integrate the source term
     * \note This is the default implementation for geomechanical models adding to
     *       the user defined sources the source stemming from the gravitational acceleration.
     *
     */
    template<class ElementVolumeVariables, class SubControlVolume>
    NumEqVector computeSource(const Problem& problem,
                              const Element& element,
                              const FVElementGeometry& fvGeometry,
                              const ElementVolumeVariables& elemVolVars,
                              const SubControlVolume &scv) const
    {
        NumEqVector source(0.0);

        // add contributions from volume flux sources
        source += problem.source(element, fvGeometry, elemVolVars, scv);

        // add contribution from possible point sources
        source += problem.scvPointSources(element, fvGeometry, elemVolVars, scv);

        // maybe add gravitational acceleration
        static const bool gravity = getParamFromGroup<bool>(problem.paramGroup(), "Problem.EnableGravity");
        if (gravity)
        {
            const auto& g = problem.spatialParams().gravity(scv.center());
            for (int dir = 0; dir < GridView::dimensionworld; ++dir)
                source[Indices::momentum(dir)] += elemVolVars[scv].solidDensity()*g[dir];
        }

        return source;
    }
    //! The storage term of a first time derivative is zero (assembly with local degrees of freedom)
    template<class ElementDiscretization, class ElementVariables, class Scv>
    NumEqVector storageIntegral(const ElementDiscretization&, const ElementVariables&, const Scv&, bool) const
    { return NumEqVector(0.0); }

    /*!
     * \brief The inertia \f$ \int \rho_s \mathbf{u} \f$ over a control volume, mass lumped (assembly with local degrees of freedom)
     * \note Used if the problem enables inertia with `static constexpr bool enableInertia()`. The spatial
     *       parameters provide the solid density.
     */
    template<class ElementDiscretization, class ElementVariables, class Scv>
    NumEqVector inertiaIntegral(const ElementDiscretization& elemDisc,
                                const ElementVariables& elemVars,
                                const Scv& scv) const
    {
        const auto& problem = this->asImp().problem();
        const auto& vars = elemVars[scv];
        const auto density = problem.spatialParams().solidDensity(elemDisc, ipData(elemDisc, scv));
        NumEqVector inertia(0.0);
        for (int dir = 0; dir < dim; ++dir)
            inertia[Indices::momentum(dir)] = density*vars.displacement(dir);
        inertia *= Extrusion_t<GridGeometry>::volume(elemDisc, scv)*vars.extrusionFactor();
        return inertia;
    }

    /*!
     * \brief The inertia \f$ \int \rho_s \mathbf{u} \cdot \mathbf{w} \f$ of the degrees of freedom
     *        without control volume, with the consistent mass (assembly with local degrees of freedom)
     */
    template<class ElementResidualVector, class ElementDiscretization, class ElementVariables>
    void addToElementInertia(ElementResidualVector& inertia,
                             const Problem& problem,
                             const Element& element,
                             const ElementDiscretization& elemDisc,
                             const ElementVariables& elemVars) const
    {
        if constexpr (Detail::LocalDofs::hasNonCVLocalDofsInterface<ElementDiscretization>())
        {
            if (std::ranges::empty(nonCVLocalDofs(elemDisc)))
                return;

            for (const auto& qpData : CVFE::quadratureRule(elemDisc, element))
            {
                const auto& ipData = qpData.ipData();
                const auto& shapeValues = cache(elemVars, ipData).shapeValues();
                Dune::FieldVector<Scalar, dim> u(0.0);
                for (const auto& localDof : localDofs(elemDisc))
                    for (int dir = 0; dir < dim; ++dir)
                        u[dir] += shapeValues[localDof.index()][0]*elemVars[localDof].displacement(dir);

                const auto density = problem.spatialParams().solidDensity(elemDisc, ipData);
                for (const auto& localDof : nonCVLocalDofs(elemDisc))
                    for (int dir = 0; dir < dim; ++dir)
                        inertia[localDof.index()][Indices::momentum(dir)]
                            += qpData.weight()*density*shapeValues[localDof.index()][0]*u[dir];
            }
        }
    }

    //! The body force \f$ \int \mathbf{f} \f$ over a control volume (assembly with local degrees of freedom)
    template<class ElementDiscretization, class ElementVariables, class Scv>
    NumEqVector sourceIntegral(const ElementDiscretization& elemDisc,
                               const ElementVariables& elemVars,
                               const Scv& scv) const
    {
        const auto& problem = this->asImp().problem();
        NumEqVector source(0.0);
        for (const auto& qpData : CVFE::quadratureRule(elemDisc, scv))
        {
            const auto& ipData = qpData.ipData();
            source.axpy(qpData.weight(), problem.source(elemDisc, elemVars, ipData));
            // Axisymmetric problems: the hoop stress acts as a body force in the radial direction (x or y)
            if constexpr (isAxisymmetric)
            {
                using LocalBasis = std::decay_t<decltype(elemDisc.feLocalBasis())>;
                using ShapeData = FEInterpolationPointData<typename Element::Geometry::GlobalCoordinate, LocalBasis>;
                const ShapeData shapeData(elemDisc.elementGeometry(), ipData.local(), ipData.global(), elemDisc.feLocalBasis());
                const auto stress = stress_(problem, elemDisc, elemVars, shapeData, ipData);
                source[Indices::momentum(Extrusion::radialAxis)] -= qpData.weight()*stress.hoop/ipData.global()[Extrusion::radialAxis];
            }
        }
        source *= elemVars[scv].extrusionFactor();

        const auto& pointSources = problem.pointSources();
        if (!pointSources.empty())
            for (const auto& context : pointSources.contexts(elemDisc, scv))
                source += pointSources.eval(elemDisc, elemVars, context);

        return source;
    }

    //! The stress flux \f$ -\int \boldsymbol{\sigma}\mathbf{n} \f$ over a control volume face (assembly with local degrees of freedom)
    template<class ElementDiscretization, class ElementVariables, class Scvf>
    NumEqVector fluxIntegral(const ElementDiscretization& elemDisc,
                             const ElementVariables& elemVars,
                             const Scvf& scvf) const
    {
        const auto& problem = this->asImp().problem();
        NumEqVector flux(0.0);
        for (const auto& qpData : CVFE::quadratureRule(elemDisc, scvf))
        {
            const auto& ipData = qpData.ipData();
            const auto sigma = stress_(problem, elemDisc, elemVars, cache(elemVars, ipData), ipData).inPlane;
            for (int dir = 0; dir < dim; ++dir)
                flux[Indices::momentum(dir)] -= qpData.weight()*(sigma[dir]*scvf.unitOuterNormal());
        }
        flux *= elemVars[elemDisc.scv(scvf.insideScvIdx())].extrusionFactor();
        return flux;
    }

    /*!
     * \brief The Galerkin terms \f$ \int \boldsymbol{\sigma} : \nabla \mathbf{w} - \mathbf{f} \cdot \mathbf{w} \f$
     *        (plus \f$ \int \sigma_{\Theta\Theta} w_R / R \f$ for a rotational extrusion)
     *        of the degrees of freedom without control volume (assembly with local degrees of freedom)
     */
    template<class ElementResidualVector, class ElementDiscretization, class ElementVariables>
    void addToElementFluxAndSourceResidual(ElementResidualVector& residual,
                                           const Problem& problem,
                                           const Element& element,
                                           const ElementDiscretization& elemDisc,
                                           const ElementVariables& elemVars) const
    {
        if constexpr (Detail::LocalDofs::hasNonCVLocalDofsInterface<ElementDiscretization>())
        {
            if (std::ranges::empty(nonCVLocalDofs(elemDisc)))
                return;

            for (const auto& qpData : CVFE::quadratureRule(elemDisc, element))
            {
                const auto& ipData = qpData.ipData();
                const auto& ipCache = cache(elemVars, ipData);
                const auto stress = stress_(problem, elemDisc, elemVars, ipCache, ipData);
                const auto& sigma = stress.inPlane;
                const auto bodyForce = problem.source(elemDisc, elemVars, ipData);
                const auto& shapeValues = ipCache.shapeValues();
                for (const auto& localDof : nonCVLocalDofs(elemDisc))
                {
                    const auto idx = localDof.index();
                    for (int dir = 0; dir < dim; ++dir)
                    {
                        const auto eqIdx = Indices::momentum(dir);
                        residual[idx][eqIdx] += qpData.weight()*(sigma[dir]*ipCache.gradN(idx)
                                                                 - shapeValues[idx][0]*bodyForce[eqIdx]);
                    }
                    // Axisymmetric problems: the hoop stress tested with w_R/R, the radial direction R is x or y
                    if constexpr (isAxisymmetric)
                        residual[idx][Indices::momentum(Extrusion::radialAxis)]
                            += qpData.weight()*stress.hoop*shapeValues[idx][0]/ipData.global()[Extrusion::radialAxis];
                }
            }
        }
    }

private:
    /*!
     * \brief The stress \f$ \boldsymbol{\sigma} = \lambda \operatorname{tr}(\boldsymbol{\varepsilon}) \mathbf{I} + 2\mu \boldsymbol{\varepsilon} \f$
     *        at an interpolation point, with the hoop strain \f$ u_R/R \f$ in the trace and the hoop stress for a
     *        rotational extrusion
     */
    template<class ElementDiscretization, class ElementVariables, class ShapeData, class IpData>
    Stress stress_(const Problem& problem,
                   const ElementDiscretization& elemDisc,
                   const ElementVariables& elemVars,
                   const ShapeData& shapeData,
                   const IpData& ipData) const
    {
        Tensor gradU(0.0);
        Scalar hoopStrain = 0.0;
        for (const auto& localDof : localDofs(elemDisc))
        {
            for (int dir = 0; dir < dim; ++dir)
                gradU[dir].axpy(elemVars[localDof].displacement(dir), shapeData.gradN(localDof.index()));
            // Axisymmetric problems: the hoop strain u_R/R, the radial direction R is x or y
            if constexpr (isAxisymmetric)
                hoopStrain += shapeData.shapeValues()[localDof.index()][0]*elemVars[localDof].displacement(Extrusion::radialAxis);
        }
        if constexpr (isAxisymmetric)
            hoopStrain /= ipData.global()[Extrusion::radialAxis];

        const auto& lame = problem.spatialParams().lameParams(elemDisc, ipData);
        Stress stress;
        Scalar trace = hoopStrain;
        for (int i = 0; i < dim; ++i)
            trace += gradU[i][i];
        for (int i = 0; i < dim; ++i)
        {
            for (int j = 0; j < dimWorld; ++j)
                stress.inPlane[i][j] = lame.mu()*(gradU[i][j] + gradU[j][i]);
            stress.inPlane[i][i] += lame.lambda()*trace;
        }
        if constexpr (isAxisymmetric)
            stress.hoop = lame.lambda()*trace + 2.0*lame.mu()*hoopStrain;
        return stress;
    }
};

} // end namespace Dumux

#endif
