// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \ingroup EmbeddedCoupling
 * \brief Reconstruction of the soil water pressure at the root-soil interface for the kernel coupling
 */
#ifndef DUMUX_MULTIDOMAIN_EMBEDDED_ROOTSOIL_RECONSTRUCTION_HH
#define DUMUX_MULTIDOMAIN_EMBEDDED_ROOTSOIL_RECONSTRUCTION_HH

#include <array>
#include <cmath>
#include <cstddef>
#include <memory>
#include <utility>
#include <vector>

#include <dumux/common/math.hh>
#include <dumux/common/integrate.hh>
#include <dumux/nonlinear/findscalarroot.hh>

namespace Dumux {

/*!
 * \ingroup EmbeddedCoupling
 * \brief The Kirchhoff transformation \f$ \psi(p) = \int_0^p k_r(p') \, \text{d}p' \f$ of the water pressure,
 *        tabulated and linearly interpolated
 * \note Outside of the table range, the transformation and its inverse return the values at the bounds.
 */
template<class Scalar>
class KirchhoffTransformation
{
public:
    /*!
     * \param kr the relative permeability as a function of the water pressure
     * \param pMin the smallest pressure of the table
     * \param pMax the largest pressure of the table
     * \param numIntervals the number of table intervals
     */
    template<class RelativePermeability>
    KirchhoffTransformation(const RelativePermeability& kr, Scalar pMin, Scalar pMax, std::size_t numIntervals)
    : p_(numIntervals + 1)
    , psi_(numIntervals + 1)
    {
        const Scalar pStep = (pMax - pMin)/numIntervals;
        for (std::size_t i = 0; i <= numIntervals; ++i)
            p_[i] = pMin + i*pStep;

        // integrating interval by interval keeps the quadrature error local where kr is not smooth,
        // e.g. at the air entry pressure
        psi_[0] = integrateScalarFunction(kr, Scalar(0.0), p_[0], Scalar(1e-15));
        for (std::size_t i = 1; i <= numIntervals; ++i)
            psi_[i] = psi_[i-1] + integrateScalarFunction(kr, p_[i-1], p_[i], Scalar(1e-15));
    }

    //! The transformed pressure \f$ \psi(p) \f$
    Scalar transformed(Scalar p) const
    { return interpolate<InterpolationPolicy::LinearTable>(p, p_, psi_); }

    //! The pressure \f$ p(\psi) \f$
    Scalar inverse(Scalar psi) const
    { return interpolate<InterpolationPolicy::LinearTable>(psi, psi_, p_); }

    Scalar pressureMin() const
    { return p_.front(); }

    Scalar pressureMax() const
    { return p_.back(); }

private:
    std::vector<Scalar> p_, psi_;
};

/*!
 * \ingroup EmbeddedCoupling
 * \brief Reconstruction of the soil water pressure at the root-soil interface for the kernel coupling
 *        of Koch, Wu, Schneider (2022), https://doi.org/10.1016/j.jcp.2021.110823
 *
 * The interface pressure \f$ \bar{p}_s \f$ solves
 * \f[
 *     \psi(p_0) - \psi(\bar{p}_s) = \frac{\mu}{2 \pi K} S \, 2 \pi R K_r (\bar{p}_s - p_r),
 * \f]
 * where \f$ p_0 \f$ is the soil pressure at the soil degree of freedom, \f$ p_r \f$ the root pressure,
 * \f$ R \f$ the root radius, \f$ K_r \f$ the radial conductivity, \f$ K \f$ the soil permeability and
 * \f$ \mu \f$ the viscosity. The shape factor \f$ S \f$ is that of the radially symmetric steady-state
 * solution around the root for a kernel of radius \f$ \rho \f$, evaluated at the distance \f$ \delta \f$
 * of the soil degree of freedom from the root:
 * \f$ S = \ln(\rho/R) - 1/2 + \delta^2/(2\rho^2) \f$ inside the kernel support (\f$ \delta < \rho \f$)
 * and \f$ S = \ln(\delta/R) \f$ outside.
 *
 * \note The soil is homogeneous: one permeability and one Kirchhoff transformation.
 * \note With the cache enabled, the class is not thread-safe.
 */
template<class Scalar>
class RootSoilReconstruction
{
    struct SourceCache
    {
        SourceCache()
        { p0_.fill(1e20); pRoot_.fill(1e20); q_.fill(0.0); }

        template<class F>
        Scalar operator() (Scalar p0, Scalar pRoot, const F& f)
        {
            using std::abs;
            for (std::size_t i = 0; i < size; ++i)
                if (abs(p0-p0_[i]) < 1e-14 && abs(pRoot-pRoot_[i]) < 1e-14)
                    return q_[i];

            const auto q = f(p0, pRoot);
            p0_[writePos_] = p0;
            pRoot_[writePos_] = pRoot;
            q_[writePos_] = q;
            writePos_ = (writePos_ + 1) % size;
            return q;
        }

    private:
        // the unperturbed state and one deflection of each of the two pressures
        static constexpr std::size_t size = 3;
        std::array<Scalar, size> q_, p0_, pRoot_;
        std::size_t writePos_ = 0;
    };

public:
    /*!
     * \param transformation the Kirchhoff transformation of the soil
     * \param permeability the intrinsic permeability of the soil
     * \param relativeTolerance the relative tolerance of the interface pressure
     */
    RootSoilReconstruction(std::shared_ptr<const KirchhoffTransformation<Scalar>> transformation,
                           Scalar permeability,
                           Scalar relativeTolerance = 1e-4)
    : transformation_(std::move(transformation))
    , permeability_(permeability)
    , relativeTolerance_(relativeTolerance)
    {}

    /*!
     * \brief The soil water pressure at the root-soil interface
     * \param p0 the soil pressure at the soil degree of freedom
     * \param pRoot the root pressure
     * \param rootRadius the root radius
     * \param kernelRadius the radius of the kernel support
     * \param delta the distance of the soil degree of freedom from the root
     * \param Kr the radial conductivity of the root
     * \param viscosity the viscosity
     * \note The interface pressure lies between the soil and the root pressure, also outside of the table range.
     */
    Scalar interfacePressure(Scalar p0, Scalar pRoot,
                             Scalar rootRadius, Scalar kernelRadius, Scalar delta,
                             Scalar Kr, Scalar viscosity) const
    {
        if (p0 == pRoot || Kr == 0.0)
            return p0;

        using std::log; using std::min; using std::max;
        const auto& tf = *transformation_;
        const auto psi0 = tf.transformed(p0);
        const auto shapeFactor = delta < kernelRadius
            ? log(kernelRadius/rootRadius) - 0.5 + 0.5*delta*delta/(kernelRadius*kernelRadius)
            : log(delta/rootRadius);
        const auto sourceFactor = shapeFactor*viscosity/(2.0*M_PI*permeability_);

        const auto residual = [&](const Scalar psBar){
            const auto sourceTerm = sourceFactor*2.0*M_PI*rootRadius*Kr*(psBar - pRoot);
            return psi0 - tf.transformed(psBar) - sourceTerm;
        };

        // the residual decreases strictly and changes its sign between the root and the soil pressure,
        // but is zero at the root pressure where psi is constant between the two
        if (residual(pRoot) == 0.0)
            return pRoot;

        return findScalarRootBrent(min(p0, pRoot), max(p0, pRoot), residual, relativeTolerance_, 20000);
    }

    /*!
     * \brief The mass exchange per root length in kg/(s m), positive for flow from the root into the soil
     * \note The arguments are those of interfacePressure and the density.
     */
    Scalar source(Scalar p0, Scalar pRoot,
                  Scalar rootRadius, Scalar kernelRadius, Scalar delta,
                  Scalar Kr, Scalar density, Scalar viscosity) const
    {
        if (Kr == 0.0)
            return 0.0;

        const auto psBar = interfacePressure(p0, pRoot, rootRadius, kernelRadius, delta, Kr, viscosity);
        return -2.0*M_PI*rootRadius*Kr*(psBar - pRoot)*density;
    }

    /*!
     * \brief The mass exchange per root length of the point source sourceId in kg/(s m)
     * \note With the cache enabled, the last values of the point source are reused for the same pressures,
     *       so all other arguments have to be the same in every call for a point source.
     */
    Scalar source(std::size_t sourceId, Scalar p0, Scalar pRoot,
                  Scalar rootRadius, Scalar kernelRadius, Scalar delta,
                  Scalar Kr, Scalar density, Scalar viscosity) const
    {
        const auto computeSource = [&](Scalar p0_, Scalar pRoot_)
        { return source(p0_, pRoot_, rootRadius, kernelRadius, delta, Kr, density, viscosity); };

        if (!cacheEnabled_)
            return computeSource(p0, pRoot);

        if (sourceCache_.size() <= sourceId)
            sourceCache_.resize(sourceId + 1);
        return sourceCache_[sourceId](p0, pRoot, computeSource);
    }

    //! Reuse the sources of the point sources for unchanged pressures (removes all cached values)
    void enableCache()
    {
        cacheEnabled_ = true;
        sourceCache_.clear();
    }

    const KirchhoffTransformation<Scalar>& transformation() const
    { return *transformation_; }

private:
    std::shared_ptr<const KirchhoffTransformation<Scalar>> transformation_;
    Scalar permeability_;
    Scalar relativeTolerance_;

    bool cacheEnabled_ = false;
    mutable std::vector<SourceCache> sourceCache_;
};

} // end namespace Dumux

#endif
