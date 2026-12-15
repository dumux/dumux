// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \brief Test of the Kirchhoff transformation and the root-soil interface reconstruction
 *
 * For the exponential relative permeability \f$ k_r = \exp(a (p - p_a)) \f$, the Kirchhoff transformation is
 * \f$ \psi(p) = (\exp(a (p - p_a)) - \exp(-a p_a))/a \f$, which the table interpolates with second order.
 * For \f$ k_r = 1 \f$, the transformation is the identity and the interface pressure is
 * \f$ \bar{p}_s = (p_0 + c p_r)/(1 + c) \f$ with \f$ c = S \mu R K_r / K \f$.
 */
#include <config.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <memory>
#include <string>
#include <utility>

#include <dune/common/exceptions.hh>

#include <dumux/multidomain/embedded/rootsoilreconstruction.hh>

namespace Dumux {

void checkClose(double value, double reference, double tolerance, const std::string& name)
{
    using std::abs;
    if (!(abs(value - reference) <= tolerance))
        DUNE_THROW(Dune::InvalidStateException, name << ": " << value << " differs from " << reference
                    << " by " << abs(value - reference) << " > " << tolerance);
}

double maxInterpolationError(const KirchhoffTransformation<double>& transformation,
                             double a, double pAir, double pMin, double pMax)
{
    using std::exp; using std::abs; using std::max;
    double maxError = 0.0;
    constexpr int numPoints = 10007;
    for (int i = 0; i <= numPoints; ++i)
    {
        const double p = pMin + (pMax - pMin)*i/numPoints;
        const double exact = (exp(a*(p - pAir)) - exp(-a*pAir))/a;
        maxError = max(maxError, abs(transformation.transformed(p) - exact));
    }
    return maxError;
}

void testKirchhoffTransformation()
{
    const double pMin = -1.0e6, pMax = 1.0e5;
    // the round-off of the cumulative table scales with its largest values
    const double roundOff = 1e-12*std::abs(pMin);

    const auto identity = KirchhoffTransformation<double>([](double){ return 1.0; }, pMin, pMax, 110);
    for (const double p : {-1.0e6, -3.3e5, -1.234e3, 0.0, 5.0e4, 1.0e5})
    {
        checkClose(identity.transformed(p), p, 1e-9*std::abs(p) + roundOff, "identity transformation");
        checkClose(identity.inverse(p), p, 1e-9*std::abs(p) + roundOff, "identity inverse");
    }
    checkClose(identity.transformed(2.0*pMax), pMax, 1e-9*pMax, "transformation above the table");
    checkClose(identity.transformed(2.0*pMin), pMin, -1e-9*pMin, "transformation below the table");

    const double a = 1.0e-5, pAir = 1.0e5;
    const auto kr = [=](double p){ return std::exp(a*(p - pAir)); };
    const auto coarse = KirchhoffTransformation<double>(kr, pMin, pMax, 1100);
    const auto fine = KirchhoffTransformation<double>(kr, pMin, pMax, 2200);
    const double h = (pMax - pMin)/1100;
    const double errorCoarse = maxInterpolationError(coarse, a, pAir, pMin, pMax);
    const double errorFine = maxInterpolationError(fine, a, pAir, pMin, pMax);
    std::cout << "Kirchhoff table interpolation error: " << errorCoarse << " (h = " << h << "), "
              << errorFine << " (h = " << 0.5*h << ")" << std::endl;

    // linear interpolation error bound h^2/8 max|psi''| with psi'' = a kr <= a
    if (errorCoarse > h*h/8.0*a*(1.0 + 1e-6))
        DUNE_THROW(Dune::InvalidStateException, "Interpolation error " << errorCoarse << " above the bound " << h*h/8.0*a);
    const double rate = std::log2(errorCoarse/errorFine);
    if (rate < 1.9 || rate > 2.1)
        DUNE_THROW(Dune::InvalidStateException, "Interpolation error converges with order " << rate << " instead of 2");

    for (const double p : {0.9e5, 0.5e5, 0.0, -1.0e5, -5.0e5, -9.9e5})
        checkClose(coarse.inverse(coarse.transformed(p)), p, 1e-9*std::abs(p) + roundOff, "inverse of the transformation");
}

// van Genuchten-Mualem relative permeability with n < 2, which has an infinite slope at the air pressure
void testKirchhoffTransformationSaturated()
{
    const double alpha = 2.0e-4, n = 1.41, m = 1.0 - 1.0/n, pAir = 1.0e5;
    const auto kr = [=](double p)
    {
        using std::pow;
        if (p >= pAir)
            return 1.0;
        const double swe = pow(pow(alpha*(pAir - p), n) + 1.0, -m);
        const double r = 1.0 - pow(1.0 - pow(swe, 1.0/m), m);
        return pow(swe, 0.5)*r*r;
    };

    const double pMin = -2.0e6, pMax = 1.0e6;
    const std::size_t numIntervals = 100000;
    const double h = (pMax - pMin)/numIntervals;
    const auto transformation = KirchhoffTransformation<double>(kr, pMin, pMax, numIntervals);

    // the secant slope of each table interval is the mean of the monotone kr over the interval
    double maxViolation = 0.0;
    for (std::size_t i = 0; i < numIntervals; ++i)
    {
        const double p = pMin + i*h;
        const double slope = (transformation.transformed(p + h) - transformation.transformed(p))/h;
        maxViolation = std::max({maxViolation, kr(p) - slope, slope - kr(p + h)});
    }
    std::cout << "Kirchhoff table slope outside of the range of kr by up to " << maxViolation << std::endl;
    if (maxViolation > 1e-8)
        DUNE_THROW(Dune::InvalidStateException, "Table slope outside of the range of kr by " << maxViolation);

    for (const double p : {1.5e5, 2.0e5, 3.0e5, 1.0e6})
        checkClose(transformation.transformed(p) - transformation.transformed(pAir), p - pAir, 1e-9*(p - pAir),
                   "transformation above the air pressure");
}

void testInterfacePressure()
{
    const double pMin = -1.0e6, pMax = 1.0e5;
    auto identity = std::make_shared<KirchhoffTransformation<double>>([](double){ return 1.0; }, pMin, pMax, 110);

    const double permeability = 1.0e-12, viscosity = 1.0e-3, density = 1.0e3;
    const double rootRadius = 1.0e-3, kernelRadius = 5.0e-3;
    auto reconstruction = RootSoilReconstruction<double>(identity, permeability, 1e-12);

    const auto shapeFactor = [&](double delta)
    {
        return delta < kernelRadius
            ? std::log(kernelRadius/rootRadius) - 0.5 + 0.5*delta*delta/(kernelRadius*kernelRadius)
            : std::log(delta/rootRadius);
    };

    for (const double delta : {0.0, 2.0e-3, 1.0e-2})
    {
        for (const double Kr : {1.0e-7, 1.0e-6, 1.0e-3})
        {
            for (const auto& [p0, pRoot] : {std::pair{-1.0e5, -8.0e5}, std::pair{-6.0e5, -1.0e5}})
            {
                const double c = shapeFactor(delta)*viscosity*rootRadius*Kr/permeability;
                const double exact = (p0 + c*pRoot)/(1.0 + c);
                const double psBar = reconstruction.interfacePressure(p0, pRoot, rootRadius, kernelRadius, delta, Kr, viscosity);
                checkClose(psBar, exact, 1e-9*std::abs(exact), "interface pressure");

                const double source = reconstruction.source(p0, pRoot, rootRadius, kernelRadius, delta, Kr, density, viscosity);
                if (pRoot < p0 && !(source < 0.0 && pRoot < psBar && psBar < p0))
                    DUNE_THROW(Dune::InvalidStateException, "Uptake with source " << source << " and interface pressure " << psBar);
                if (pRoot > p0 && !(source > 0.0 && p0 < psBar && psBar < pRoot))
                    DUNE_THROW(Dune::InvalidStateException, "Release with source " << source << " and interface pressure " << psBar);
            }
        }
    }

    // the identity transformation clamped to the table gives a closed form also for pressures outside of the table
    const auto clamped = [&](double p){ return std::clamp(p, pMin, pMax); };
    for (const auto& [p0, pRoot] : {std::pair{-5.0e5, -3.0e6}, std::pair{-1.5e6, -3.0e6}, std::pair{0.0, 3.0e5}})
    {
        for (const double Kr : {1.0e-7, 1.0e-6})
        {
            const double c = shapeFactor(0.0)*viscosity*rootRadius*Kr/permeability;
            const double psi0 = clamped(p0);
            const double unclamped = (psi0 + c*pRoot)/(1.0 + c);
            const double exact = pRoot + (psi0 - clamped(unclamped))/c;
            const double psBar = reconstruction.interfacePressure(p0, pRoot, rootRadius, kernelRadius, 0.0, Kr, viscosity);
            checkClose(psBar, exact, 1e-9*std::abs(exact), "interface pressure outside of the table");
        }
    }

    const double Kr = 1.0e-6, p0 = -1.0e5, pRoot = -8.0e5;
    const double psBarInside = reconstruction.interfacePressure(p0, pRoot, rootRadius, kernelRadius, kernelRadius*(1.0 - 1e-10), Kr, viscosity);
    const double psBarOutside = reconstruction.interfacePressure(p0, pRoot, rootRadius, kernelRadius, kernelRadius*(1.0 + 1e-10), Kr, viscosity);
    checkClose(psBarInside, psBarOutside, 1e-6*std::abs(psBarOutside), "interface pressure at the kernel radius");

    if (reconstruction.source(1.0e6, pRoot, rootRadius, kernelRadius, 2.0e-3, 0.0, density, viscosity) != 0.0)
        DUNE_THROW(Dune::InvalidStateException, "Source for zero radial conductivity is not zero");

    const double uncached = reconstruction.source(p0, pRoot, rootRadius, kernelRadius, 2.0e-3, Kr, density, viscosity);
    const double uncachedShifted = reconstruction.source(p0 + 1.0, pRoot, rootRadius, kernelRadius, 2.0e-3, Kr, density, viscosity);
    reconstruction.enableCache();
    for (int i = 0; i < 2; ++i)
    {
        if (reconstruction.source(7, p0, pRoot, rootRadius, kernelRadius, 2.0e-3, Kr, density, viscosity) != uncached)
            DUNE_THROW(Dune::InvalidStateException, "Cached source differs from the source");
        if (reconstruction.source(7, p0 + 1.0, pRoot, rootRadius, kernelRadius, 2.0e-3, Kr, density, viscosity) != uncachedShifted)
            DUNE_THROW(Dune::InvalidStateException, "Cached source for changed pressure differs from the source");
    }
}

} // end namespace Dumux

int main()
{
    Dumux::testKirchhoffTransformation();
    Dumux::testKirchhoffTransformationSaturated();
    Dumux::testInterfacePressure();
    std::cout << "All root-soil reconstruction checks passed" << std::endl;
    return 0;
}
