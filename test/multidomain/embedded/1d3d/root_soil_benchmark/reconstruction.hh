// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \brief The root-soil interface reconstruction for the soil of the benchmark cases C1.2a/b
 *        from Schnepf et al (2020) https://doi.org/10.3389/fpls.2020.00316
 */
#ifndef DUMUX_TEST_ROOT_SOIL_BENCHMARK_RECONSTRUCTION_HH
#define DUMUX_TEST_ROOT_SOIL_BENCHMARK_RECONSTRUCTION_HH

#include <cmath>
#include <cstddef>
#include <memory>

#include <dumux/common/parameters.hh>
#include <dumux/multidomain/embedded/rootsoilreconstruction.hh>

namespace Dumux {

template<class Scalar>
std::shared_ptr<RootSoilReconstruction<Scalar>> makeRootSoilReconstruction()
{
    const auto alpha = getParam<Scalar>("Soil.SpatialParams.VanGenuchtenAlpha");
    const auto n = getParam<Scalar>("Soil.SpatialParams.VanGenuchtenN");
    const auto l = getParam<Scalar>("Soil.SpatialParams.VanGenuchtenL", 0.5);
    const auto m = 1.0 - 1.0/n;

    // van Genuchten-Mualem relative permeability with the air pressure 1e5 Pa
    const auto kr = [=](const Scalar pw)
    {
        using std::pow;
        const auto pc = 1.0e5 - pw;
        const auto swe = pow(pow(alpha*pc, n) + 1.0, -m);
        const auto r = 1.0 - pow(1.0 - pow(swe, 1.0/m), m);
        return pow(swe, l)*r*r;
    };

    auto transformation = std::make_shared<KirchhoffTransformation<Scalar>>(
        kr,
        getParam<Scalar>("MixedDimension.Reconstruction.PressureMin", -2.6e7),
        getParam<Scalar>("MixedDimension.Reconstruction.PressureMax", 1.0e5),
        getParam<std::size_t>("MixedDimension.Reconstruction.Samples", 10000)
    );

    return std::make_shared<RootSoilReconstruction<Scalar>>(
        transformation,
        getParam<Scalar>("Soil.SpatialParams.Permeability"),
        getParam<Scalar>("MixedDimension.Reconstruction.RelativeTolerance", 1e-4)
    );
}

} // end namespace Dumux

#endif
