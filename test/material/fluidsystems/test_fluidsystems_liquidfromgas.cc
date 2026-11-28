// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \brief Test that the composition of the liquid phase of the brine fluid systems
 *        can be computed from the composition of the gas phase.
 *
 * Models with a primary variable switch (e.g. 2pnc) compute the composition of an
 * absent liquid phase from the gas phase with ComputeFromReferencePhase. Computing
 * the gas phase in equilibrium with a liquid and then the liquid in equilibrium with
 * this gas phase has to give the original liquid composition, and a gas phase without
 * salt has to give a liquid without salt.
 */

#include <config.h>

#include <array>
#include <cmath>
#include <iostream>
#include <string>

#include <dune/common/exceptions.hh>

#include <dumux/material/components/co2.hh>
#include <dumux/material/components/defaultco2table.hh>
#include <dumux/material/components/h2o.hh>

#include <dumux/material/constraintsolvers/computefromreferencephase.hh>
#include <dumux/material/fluidstates/compositional.hh>

#include <dumux/material/fluidsystems/brineair.hh>
#include <dumux/material/fluidsystems/brineco2.hh>

namespace Dumux {

template<class FluidSystem>
using MoleFractions = std::array<double, FluidSystem::numComponents>;

//! Returns the composition of phase phaseIdx in equilibrium with the given composition of the other phase
template<class FluidSystem>
MoleFractions<FluidSystem> equilibriumComposition(int phaseIdx, double temperature,
                                                  double liquidPressure, double gasPressure,
                                                  const MoleFractions<FluidSystem>& refMoleFractions)
{
    const int refPhaseIdx = phaseIdx == FluidSystem::liquidPhaseIdx ? FluidSystem::gasPhaseIdx
                                                                    : FluidSystem::liquidPhaseIdx;

    CompositionalFluidState<double, FluidSystem> fluidState;
    fluidState.setTemperature(temperature);
    fluidState.setPressure(FluidSystem::liquidPhaseIdx, liquidPressure);
    fluidState.setPressure(FluidSystem::gasPhaseIdx, gasPressure);
    for (int compIdx = 0; compIdx < FluidSystem::numComponents; ++compIdx)
        fluidState.setMoleFraction(refPhaseIdx, compIdx, refMoleFractions[compIdx]);

    typename FluidSystem::ParameterCache paramCache;
    ComputeFromReferencePhase<double, FluidSystem>::solve(fluidState, paramCache, refPhaseIdx);

    MoleFractions<FluidSystem> moleFractions;
    for (int compIdx = 0; compIdx < FluidSystem::numComponents; ++compIdx)
        moleFractions[compIdx] = fluidState.moleFraction(phaseIdx, compIdx);
    return moleFractions;
}

template<class FluidSystem>
void print(const std::string& label, const MoleFractions<FluidSystem>& moleFractions)
{
    std::cout << "  " << label << ":";
    for (int compIdx = 0; compIdx < FluidSystem::numComponents; ++compIdx)
        std::cout << " x^" << FluidSystem::componentName(compIdx) << " = " << moleFractions[compIdx];
    std::cout << "\n";
}

//! Returns the number of failed checks
template<class FluidSystem>
int checkLiquidFromGas(const std::string& name, double temperature, double pressure,
                       const MoleFractions<FluidSystem>& liquidMoleFractions)
{
    constexpr int liquidPhaseIdx = FluidSystem::liquidPhaseIdx;
    constexpr int gasPhaseIdx = FluidSystem::gasPhaseIdx;
    constexpr int naclIdx = FluidSystem::comp2Idx;

    std::cout << name << " at T = " << temperature << " K, p = " << pressure << " Pa\n";
    print<FluidSystem>("liquid", liquidMoleFractions);

    int numFailed = 0;
    try
    {
        const auto gasMoleFractions = equilibriumComposition<FluidSystem>(gasPhaseIdx, temperature, pressure, pressure,
                                                                          liquidMoleFractions);
        print<FluidSystem>("gas in equilibrium with the liquid", gasMoleFractions);
        if (!(gasMoleFractions[naclIdx] >= 0.0 && gasMoleFractions[naclIdx] <= 1e-9*liquidMoleFractions[naclIdx]))
        {
            std::cout << "  FAILED: NaCl does not stay in the liquid phase\n";
            ++numFailed;
        }

        const auto liquidFromGas = equilibriumComposition<FluidSystem>(liquidPhaseIdx, temperature, pressure, pressure,
                                                                       gasMoleFractions);
        print<FluidSystem>("liquid in equilibrium with this gas", liquidFromGas);
        for (int compIdx = 0; compIdx < FluidSystem::numComponents; ++compIdx)
        {
            if (!(std::abs(liquidFromGas[compIdx] - liquidMoleFractions[compIdx]) < 1e-8))
            {
                std::cout << "  FAILED: liquid mole fraction of " << FluidSystem::componentName(compIdx)
                          << " differs from the original liquid\n";
                ++numFailed;
            }
        }

        auto saltFreeGasMoleFractions = gasMoleFractions;
        saltFreeGasMoleFractions[naclIdx] = 0.0;
        const auto liquidFromSaltFreeGas = equilibriumComposition<FluidSystem>(liquidPhaseIdx, temperature, pressure, pressure,
                                                                               saltFreeGasMoleFractions);
        print<FluidSystem>("liquid in equilibrium with the gas without NaCl", liquidFromSaltFreeGas);
        for (int compIdx = 0; compIdx < FluidSystem::numComponents; ++compIdx)
        {
            if (!std::isfinite(liquidFromSaltFreeGas[compIdx]))
            {
                std::cout << "  FAILED: liquid mole fraction of " << FluidSystem::componentName(compIdx) << " is not finite\n";
                ++numFailed;
            }
        }
        if (liquidFromSaltFreeGas[naclIdx] != 0.0)
        {
            std::cout << "  FAILED: liquid in equilibrium with a gas without NaCl contains NaCl\n";
            ++numFailed;
        }
    }
    catch (const Dune::Exception& e)
    {
        std::cout << "  FAILED: " << e.what() << "\n";
        ++numFailed;
    }

    return numFailed;
}

} // end namespace Dumux

int main()
{
    using namespace Dumux;

    int numFailed = 0;

    {
        using FluidSystem = FluidSystems::BrineAir<double, Components::H2O<double>>;
        numFailed += checkLiquidFromGas<FluidSystem>("BrineAir", 323.15, 1e5, {0.95, 9e-6, 0.05 - 9e-6});
        numFailed += checkLiquidFromGas<FluidSystem>("BrineAir", 423.15, 1e6, {0.9, 5e-5, 0.1 - 5e-5});
    }

    {
        using FluidSystem = FluidSystems::BrineCO2<double, Components::CO2<double, GeneratedCO2Tables::CO2Tables>,
                                                   Components::H2O<double>,
                                                   FluidSystems::BrineCO2DefaultPolicy</*constantSalinity=*/false>>;
        numFailed += checkLiquidFromGas<FluidSystem>("BrineCO2", 323.15, 1e7, {0.94, 0.01, 0.05});
        numFailed += checkLiquidFromGas<FluidSystem>("BrineCO2", 303.15, 2e7, {0.892, 0.008, 0.1});
    }

    if (numFailed > 0)
        std::cout << numFailed << " checks failed\n";

    return numFailed > 0 ? 1 : 0;
}
