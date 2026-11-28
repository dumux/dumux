// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \brief This test makes sure that the programming interface is
 *        observed by all solid systems, and that the heat capacities and internal energies
 *        of the solid systems are consistent with those of their components.
 */

#include <config.h>
#include <cmath>
#include <iostream>
#include <utility>
#include <vector>

#include "checksolidsystem.hh"

// include all solid systems
#include <dumux/material/solidsystems/1csolid.hh>
#include <dumux/material/solidsystems/compositionalsolidphase.hh>

// include all solid components
#include <dumux/material/components/cao.hh>
#include <dumux/material/components/cao2h2.hh>
#include <dumux/material/components/granite.hh>
#include <dumux/material/components/nacl.hh>
#include <dumux/material/components/h2o.hh>
#include <dumux/material/components/solid.hh>

#include <dumux/material/fluidstates/compositional.hh>
#include <dumux/material/fluidsystems/brine.hh>

#include <dumux/material/solidstates/compositionalsolidstate.hh>

namespace Dumux {

//! Returns 1 if the volumetric heat capacity rho_s * c_s of the solid phase
//! is not the volume-fraction-weighted average of the volumetric heat
//! capacities rho_i * c_i of its components
template<class Scalar, class SolidSystem>
int checkCompositionalHeatCapacity(Scalar volFrac0, Scalar volFrac1)
{
    using Component0 = typename SolidSystem::ComponentOne;
    using Component1 = typename SolidSystem::ComponentTwo;

    CompositionalSolidState<Scalar, SolidSystem> solidState;
    const Scalar temperature = 293.15;
    solidState.setTemperature(temperature);
    solidState.setVolumeFraction(SolidSystem::comp0Idx, volFrac0);
    solidState.setVolumeFraction(SolidSystem::comp1Idx, volFrac1);

    const Scalar expected = volFrac0*Component0::solidDensity(temperature)*Component0::solidHeatCapacity(temperature)
                            + volFrac1*Component1::solidDensity(temperature)*Component1::solidHeatCapacity(temperature);
    const Scalar actual = (volFrac0 + volFrac1)*SolidSystem::density(solidState)*SolidSystem::heatCapacity(solidState);

    if (std::abs(actual - expected) < 1e-12*expected)
        return 0;

    std::cout << "volumetric heat capacity of " << SolidSystem::componentName(SolidSystem::comp0Idx)
              << " (volume fraction " << volFrac0 << ") and " << SolidSystem::componentName(SolidSystem::comp1Idx)
              << " (volume fraction " << volFrac1 << "): " << actual << " instead of " << expected << std::endl;
    return 1;
}

//! Returns 1 if the volumetric internal energy rho_s * u_s of the solid phase
//! is not the volume-fraction-weighted average of the volumetric internal
//! energies rho_i * u_i of its components
template<class Scalar, class SolidSystem>
int checkCompositionalInternalEnergy(Scalar volFrac0, Scalar volFrac1)
{
    using Component0 = typename SolidSystem::ComponentOne;
    using Component1 = typename SolidSystem::ComponentTwo;

    CompositionalSolidState<Scalar, SolidSystem> solidState;
    const Scalar temperature = 293.15;
    solidState.setTemperature(temperature);
    solidState.setVolumeFraction(SolidSystem::comp0Idx, volFrac0);
    solidState.setVolumeFraction(SolidSystem::comp1Idx, volFrac1);

    const Scalar expected = volFrac0*Component0::solidDensity(temperature)*Component0::solidInternalEnergy(temperature)
                            + volFrac1*Component1::solidDensity(temperature)*Component1::solidInternalEnergy(temperature);
    const Scalar actual = (volFrac0 + volFrac1)*SolidSystem::density(solidState)*SolidSystem::internalEnergy(solidState);

    if (std::abs(actual - expected) < 1e-12*std::abs(expected))
        return 0;

    std::cout << "volumetric internal energy of " << SolidSystem::componentName(SolidSystem::comp0Idx)
              << " (volume fraction " << volFrac0 << ") and " << SolidSystem::componentName(SolidSystem::comp1Idx)
              << " (volume fraction " << volFrac1 << "): " << actual << " instead of " << expected << std::endl;
    return 1;
}

//! Returns 1 if the internal energy change of the solid between two temperatures is not
//! the heat capacity times the temperature difference (for a constant heat capacity)
template<class Scalar, class SolidSystem>
int checkInternalEnergyAndHeatCapacity()
{
    const Scalar temperature0 = 283.15;
    const Scalar temperature1 = 343.15;
    const Scalar expected = SolidSystem::heatCapacity(temperature0)*(temperature1 - temperature0);
    const Scalar actual = SolidSystem::internalEnergy(temperature1) - SolidSystem::internalEnergy(temperature0);

    if (std::abs(actual - expected) < 1e-12*std::abs(expected))
        return 0;

    std::cout << "internal energy change of " << SolidSystem::name() << " from " << temperature0 << " K to "
              << temperature1 << " K: " << actual << " J/kg instead of " << expected << " J/kg" << std::endl;
    return 1;
}

/*!
 * \brief Returns 1 if the enthalpy of solution of solid NaCl in water at infinite dilution
 *        does not agree with the measured value.
 *
 * The enthalpy of solution is the enthalpy of the brine minus the enthalpies of the water
 * and of the solid NaCl it is made of, per mass of NaCl. Precipitation and dissolution of
 * NaCl exchange this enthalpy with the brine.
 */
int checkNaClEnthalpyOfSolution()
{
    using Brine = FluidSystems::Brine<double, Components::H2O<double>>;
    using NaCl = Components::NaCl<double>;

    const double temperature = 298.15;
    const double pressure = 1e5;
    const auto brineEnthalpy = [&](double massFractionNaCl)
    {
        CompositionalFluidState<double, Brine> fluidState;
        fluidState.setTemperature(temperature);
        fluidState.setPressure(Brine::liquidPhaseIdx, pressure);
        fluidState.setMassFraction(Brine::liquidPhaseIdx, Brine::NaClIdx, massFractionNaCl);
        return Brine::enthalpy(fluidState, Brine::liquidPhaseIdx);
    };

    const double solidEnthalpy = NaCl::solidInternalEnergy(temperature) + pressure/NaCl::solidDensity(temperature);
    const double massFractionNaCl = 1e-6;
    const double enthalpyOfSolution = (brineEnthalpy(massFractionNaCl) - (1.0 - massFractionNaCl)*brineEnthalpy(0.0))/massFractionNaCl
                                      - solidEnthalpy;

    // 928 cal/mol (thermochemical calorie, 4.184 J) at 25 °C, Parker (1965), Thermal properties of
    // aqueous uni-univalent electrolytes, NSRDS-NBS 2, National Bureau of Standards, section VII, p. 26
    const double measured = 928.0*4.184/NaCl::molarMass();

    std::cout << "enthalpy of solution of NaCl in water at infinite dilution and " << temperature << " K: "
              << enthalpyOfSolution << " J/kg, measured: " << measured << " J/kg" << std::endl;

    // the tolerance accounts for the accuracy of the enthalpy of brine
    if (std::abs(enthalpyOfSolution - measured) < 0.25*measured)
        return 0;

    std::cout << "the enthalpy of solution of NaCl differs from the measured value by more than 25 %" << std::endl;
    return 1;
}

} // end namespace Dumux

int main(int argc, char** argv)
{
    using namespace Dumux;
    using Scalar = double;

    int success = 0;

    ///////////////////////////////////////////////////////////
    // check all solid systems
    // with the solid components CaO, Ca(OH)2, Granite, NaCl
    ///////////////////////////////////////////////////////////

    // check SolidSystems::OneCSolid inert
    {
        using ComponentT = Components::CaO<Scalar>;
        using SolidSystem = SolidSystems::OneCSolid<Scalar, ComponentT, true>;
        success += checkSolidSystem<Scalar, SolidSystem>();
    }
    {
        using ComponentT = Components::CaO2H2<Scalar>;
        using SolidSystem = SolidSystems::OneCSolid<Scalar, ComponentT, true>;
        success += checkSolidSystem<Scalar, SolidSystem>();
    }
    {
        using ComponentT = Components::Granite<Scalar>;
        using SolidSystem = SolidSystems::OneCSolid<Scalar, ComponentT, true>;
        success += checkSolidSystem<Scalar, SolidSystem>();
    }
    {
        using ComponentT = Components::NaCl<Scalar>;
        using SolidSystem = SolidSystems::OneCSolid<Scalar, ComponentT, true>;
        success += checkSolidSystem<Scalar, SolidSystem>();
    }

    // check SolidSystems::OneCSolid non-inert
    {
        using ComponentT = Components::CaO<Scalar>;
        using SolidSystem = SolidSystems::OneCSolid<Scalar, ComponentT, false>;
        success += checkSolidSystem<Scalar, SolidSystem>();
    }
    {
        using ComponentT = Components::CaO2H2<Scalar>;
        using SolidSystem = SolidSystems::OneCSolid<Scalar, ComponentT, false>;
        success += checkSolidSystem<Scalar, SolidSystem>();
    }
    {
        using ComponentT = Components::Granite<Scalar>;
        using SolidSystem = SolidSystems::OneCSolid<Scalar, ComponentT, false>;
        success += checkSolidSystem<Scalar, SolidSystem>();
    }
    {
        using ComponentT = Components::NaCl<Scalar>;
        using SolidSystem = SolidSystems::OneCSolid<Scalar, ComponentT, false>;
        success += checkSolidSystem<Scalar, SolidSystem>();
    }

    // check SolidSystems::CompositionalSolidPhase
    {
        using Component1 = Components::CaO<Scalar>;
        using Component2 = Components::CaO2H2<Scalar>;
        using SolidSystem = SolidSystems::CompositionalSolidPhase<Scalar, Component1, Component2, 2>;
        success += checkSolidSystem<Scalar, SolidSystem>();
    }
    {
        using Component1 = Components::Granite<Scalar>;
        using Component2 = Components::NaCl<Scalar>;
        using SolidSystem = SolidSystems::CompositionalSolidPhase<Scalar, Component1, Component2, 1>;
        success += checkSolidSystem<Scalar, SolidSystem>();
    }
    {
        using Component1 = Components::Granite<Scalar>;
        using Component2 = Components::NaCl<Scalar>;
        using SolidSystem = SolidSystems::CompositionalSolidPhase<Scalar, Component1, Component2, 0>;
        success += checkSolidSystem<Scalar, SolidSystem>();
    }

    // check the heat capacity of SolidSystems::CompositionalSolidPhase
    for (const auto& [volFrac0, volFrac1] : std::vector<std::pair<Scalar, Scalar>>{{0.6, 0.1}, {0.05, 0.7}, {0.95, 0.005}})
    {
        using CaOSystem = SolidSystems::CompositionalSolidPhase<Scalar, Components::CaO<Scalar>, Components::CaO2H2<Scalar>>;
        success += checkCompositionalHeatCapacity<Scalar, CaOSystem>(volFrac0, volFrac1);
        using GraniteSystem = SolidSystems::CompositionalSolidPhase<Scalar, Components::Granite<Scalar>, Components::NaCl<Scalar>>;
        success += checkCompositionalHeatCapacity<Scalar, GraniteSystem>(volFrac0, volFrac1);
        success += checkCompositionalInternalEnergy<Scalar, CaOSystem>(volFrac0, volFrac1);
        success += checkCompositionalInternalEnergy<Scalar, GraniteSystem>(volFrac0, volFrac1);
    }

    // check the internal energies of SolidSystems::OneCSolid
    success += checkInternalEnergyAndHeatCapacity<Scalar, SolidSystems::InertSolidPhase<Scalar, Components::CaO<Scalar>>>();
    success += checkInternalEnergyAndHeatCapacity<Scalar, SolidSystems::InertSolidPhase<Scalar, Components::CaO2H2<Scalar>>>();
    success += checkInternalEnergyAndHeatCapacity<Scalar, SolidSystems::InertSolidPhase<Scalar, Components::Granite<Scalar>>>();
    success += checkInternalEnergyAndHeatCapacity<Scalar, SolidSystems::InertSolidPhase<Scalar, Components::NaCl<Scalar>>>();

    // check the enthalpy of solid NaCl against the enthalpy of brine
    success += checkNaClEnthalpyOfSolution();

    return success;

} // end main
