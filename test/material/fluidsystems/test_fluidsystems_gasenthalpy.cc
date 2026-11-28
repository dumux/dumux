// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \brief Test that the enthalpy of a gas mixture is consistent with Dalton's law.
 *
 * The gas densities of the fluid systems are the sums of the densities of the
 * components at their partial pressures. The specific enthalpy of a component in
 * the gas phase then depends on the temperature and its partial pressure only, i.e.
 * it does not change if the gas pressure and the composition change at constant
 * partial pressure, and the specific enthalpy of the water vapor is that of pure
 * steam at its partial pressure. The enthalpy of the gas phase is the sum of the
 * component enthalpies weighted with the mass fractions.
 */

#include <config.h>

#include <array>
#include <cmath>
#include <iostream>
#include <string>

#include <dumux/common/parameters.hh>

#include <dumux/material/components/co2.hh>
#include <dumux/material/components/defaultco2table.hh>
#include <dumux/material/components/h2o.hh>

#include <dumux/material/fluidstates/compositional.hh>

#include <dumux/material/fluidsystems/brineair.hh>
#include <dumux/material/fluidsystems/brineco2.hh>
#include <dumux/material/fluidsystems/h2oair.hh>
#include <dumux/material/fluidsystems/h2oairmesitylene.hh>
#include <dumux/material/fluidsystems/h2oairxylene.hh>
#include <dumux/material/fluidsystems/h2oheavyoil.hh>
#include <dumux/material/fluidsystems/h2on2.hh>
#include <dumux/material/fluidsystems/h2on2kinetic.hh>
#include <dumux/material/fluidsystems/h2on2o2.hh>

namespace Dumux {

template<class FluidSystem>
using MoleFractions = std::array<double, FluidSystem::numComponents>;

template<class FluidSystem>
int gasPhaseIdx()
{
    for (int phaseIdx = 0; phaseIdx < FluidSystem::numPhases; ++phaseIdx)
        if (FluidSystem::isGas(phaseIdx))
            return phaseIdx;
    DUNE_THROW(Dune::InvalidStateException, "Fluid system without gas phase");
}

template<class FluidSystem>
CompositionalFluidState<double, FluidSystem> makeFluidState(double temperature, double gasPressure,
                                                            const MoleFractions<FluidSystem>& gasMoleFractions)
{
    CompositionalFluidState<double, FluidSystem> fluidState;
    fluidState.setTemperature(temperature);
    for (int phaseIdx = 0; phaseIdx < FluidSystem::numPhases; ++phaseIdx)
    {
        fluidState.setPressure(phaseIdx, gasPressure);
        for (int compIdx = 0; compIdx < FluidSystem::numComponents; ++compIdx)
            fluidState.setMoleFraction(phaseIdx, compIdx, gasMoleFractions[compIdx]);
    }
    return fluidState;
}

bool equal(double a, double b)
{
    using std::abs; using std::max;
    return abs(a - b) <= 1e-12*max(abs(a), abs(b));
}

//! Returns the number of failed checks for a gas phase with the given composition
template<class FluidSystem, class Steam>
int checkGasEnthalpy(const std::string& name, double temperature, double gasPressure,
                     const MoleFractions<FluidSystem>& moleFractions, int waterIdx)
{
    const int phaseIdx = gasPhaseIdx<FluidSystem>();
    const auto fluidState = makeFluidState<FluidSystem>(temperature, gasPressure, moleFractions);

    std::cout << name << " at T = " << temperature << " K, p_g = " << gasPressure << " Pa,";
    for (int compIdx = 0; compIdx < FluidSystem::numComponents; ++compIdx)
        std::cout << " x^" << FluidSystem::componentName(compIdx) << " = " << moleFractions[compIdx];
    std::cout << "\n";

    int numFailed = 0;

    const double enthalpy = FluidSystem::enthalpy(fluidState, phaseIdx);
    double sumComponentEnthalpies = 0.0;
    for (int compIdx = 0; compIdx < FluidSystem::numComponents; ++compIdx)
        if (moleFractions[compIdx] != 0.0)
            sumComponentEnthalpies += fluidState.massFraction(phaseIdx, compIdx)
                                      *FluidSystem::componentEnthalpy(fluidState, phaseIdx, compIdx);
    std::cout << "  h_g = " << enthalpy << " J/kg, sum of X^k h^k = " << sumComponentEnthalpies << " J/kg\n";
    if (!equal(enthalpy, sumComponentEnthalpies))
    {
        std::cout << "  FAILED: the gas enthalpy is not the sum of the component enthalpies\n";
        ++numFailed;
    }

    const double steamEnthalpy = Steam::gasEnthalpy(temperature, moleFractions[waterIdx]*gasPressure);
    const double waterEnthalpy = FluidSystem::componentEnthalpy(fluidState, phaseIdx, waterIdx);
    std::cout << "  h^" << FluidSystem::componentName(waterIdx) << " = " << waterEnthalpy
              << " J/kg, steam at the partial pressure: " << steamEnthalpy << " J/kg\n";
    if (!equal(waterEnthalpy, steamEnthalpy))
    {
        std::cout << "  FAILED: the enthalpy of the water vapor is not that of steam at its partial pressure\n";
        ++numFailed;
    }

    // double the gas pressure at constant partial pressure of component compIdx
    for (int compIdx = 0; compIdx < FluidSystem::numComponents; ++compIdx)
    {
        if (moleFractions[compIdx] == 0.0)
            continue;

        auto otherMoleFractions = moleFractions;
        const double x = 0.5*moleFractions[compIdx];
        for (int otherCompIdx = 0; otherCompIdx < FluidSystem::numComponents; ++otherCompIdx)
            otherMoleFractions[otherCompIdx] *= (1.0 - x)/(1.0 - moleFractions[compIdx]);
        otherMoleFractions[compIdx] = x;

        const auto otherFluidState = makeFluidState<FluidSystem>(temperature, 2.0*gasPressure, otherMoleFractions);
        const double h = FluidSystem::componentEnthalpy(fluidState, phaseIdx, compIdx);
        const double hOther = FluidSystem::componentEnthalpy(otherFluidState, phaseIdx, compIdx);
        std::cout << "  h^" << FluidSystem::componentName(compIdx) << " = " << h
                  << " J/kg, at twice the gas pressure and the same partial pressure: " << hOther << " J/kg\n";
        if (!equal(h, hOther))
        {
            std::cout << "  FAILED: the enthalpy of " << FluidSystem::componentName(compIdx)
                      << " changes at constant partial pressure\n";
            ++numFailed;
        }
    }

    return numFailed;
}

} // end namespace Dumux

int main()
{
    using namespace Dumux;
    using H2O = Components::H2O<double>;
    using TabulatedH2O = Components::TabulatedComponent<H2O>;
    using CO2 = Components::CO2<double, GeneratedCO2Tables::CO2Tables>;

    Parameters::init([](auto& params){ params["Brine.Salinity"] = "0.1"; });

    int numFailed = 0;

    {
        using FS = FluidSystems::BrineAir<double, H2O>;
        numFailed += checkGasEnthalpy<FS, H2O>("BrineAir", 353.15, 1e5, {0.3, 0.7, 0.0}, FS::H2OIdx);
        numFailed += checkGasEnthalpy<FS, H2O>("BrineAir", 423.15, 1e6, {0.3, 0.7, 0.0}, FS::H2OIdx);
    }
    {
        using FS = FluidSystems::BrineCO2<double, CO2, H2O, FluidSystems::BrineCO2DefaultPolicy</*constantSalinity=*/false>>;
        numFailed += checkGasEnthalpy<FS, H2O>("BrineCO2 (variable salinity)", 323.15, 1e7, {0.001, 0.999, 0.0}, FS::H2OIdx);
    }
    {
        using FS = FluidSystems::BrineCO2<double, CO2, H2O, FluidSystems::BrineCO2DefaultPolicy</*constantSalinity=*/true>>;
        numFailed += checkGasEnthalpy<FS, H2O>("BrineCO2 (constant salinity)", 323.15, 1e7, {0.001, 0.999}, FS::BrineIdx);
    }
    {
        using FS = FluidSystems::H2OAir<double, H2O>;
        numFailed += checkGasEnthalpy<FS, H2O>("H2OAir", 353.15, 1e5, {0.3, 0.7}, FS::H2OIdx);
    }
    {
        using FS = FluidSystems::H2OAirMesitylene<double, H2O>;
        numFailed += checkGasEnthalpy<FS, H2O>("H2OAirMesitylene", 353.15, 1e5, {0.3, 0.01, 0.69}, FS::H2OIdx);
    }
    {
        using FS = FluidSystems::H2OAirXylene<double, H2O>;
        numFailed += checkGasEnthalpy<FS, H2O>("H2OAirXylene", 353.15, 1e5, {0.3, 0.01, 0.69}, FS::H2OIdx);
    }
    {
        using FS = FluidSystems::H2OHeavyOil<double, H2O>;
        numFailed += checkGasEnthalpy<FS, H2O>("H2OHeavyOil", 423.15, 1e6, {0.3, 0.7}, FS::H2OIdx);
    }
    {
        using FS = FluidSystems::H2ON2<double>;
        FS::init(/*tempMin=*/273.15, /*tempMax=*/473.15, /*nTemp=*/100,
                 /*pressMin=*/1e3, /*pressMax=*/2e6, /*nPress=*/200);
        numFailed += checkGasEnthalpy<FS, TabulatedH2O>("H2ON2", 353.15, 1e5, {0.3, 0.7}, FS::H2OIdx);
    }
    {
        using FS = FluidSystems::H2ON2Kinetic<double>;
        numFailed += checkGasEnthalpy<FS, TabulatedH2O>("H2ON2Kinetic", 353.15, 1e5, {0.3, 0.7}, FS::H2OIdx);
    }
    {
        using FS = FluidSystems::H2ON2O2<double>;
        numFailed += checkGasEnthalpy<FS, TabulatedH2O>("H2ON2O2", 353.15, 1e5, {0.3, 0.55, 0.15}, FS::H2OIdx);
    }

    if (numFailed > 0)
        std::cout << numFailed << " checks failed\n";

    return numFailed > 0 ? 1 : 0;
}
