// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \ingroup OnePTests
 * \brief Test the energy storage of the non-isothermal single-phase model with variables per local dof
 *
 * A closed domain at rest with the uniform temperature \f$ T_0 \f$ is heated by the uniform source \f$ q \f$.
 * The temperature stays uniform, so an implicit Euler step of size \f$ \Delta t \f$ ends at
 * \f$ T_1 = T_0 + q \Delta t / (\varrho c)_\mathrm{eff} \f$ with
 * \f$ (\varrho c)_\mathrm{eff} = \phi \varrho_f c_f + (1 - \phi) \varrho_s c_s \f$, and the residual of
 * every local dof vanishes for \f$ T_1 \f$, including the dofs without control volume of hybrid schemes.
 */
#include <config.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <memory>

#include <dune/common/exceptions.hh>

#include <dumux/common/initialize.hh>
#include <dumux/common/properties.hh>
#include <dumux/common/parameters.hh>
#include <dumux/common/timeloop.hh>
#include <dumux/io/grid/gridmanager_yasp.hh>
#include <dumux/io/grid/gridmanager_alu.hh>
#include <dumux/assembly/diffmethod.hh>
#include <dumux/assembly/assembler.hh>

#include "properties.hh"

int main(int argc, char** argv)
{
    using namespace Dumux;
    using TypeTag = Properties::TTag::TYPETAG;

    initialize(argc, argv);
    Parameters::init(argc, argv);

    using Grid = GetPropType<TypeTag, Properties::Grid>;
    GridManager<Grid> gridManager;
    gridManager.init();

    using GridGeometry = GetPropType<TypeTag, Properties::GridGeometry>;
    auto gridGeometry = std::make_shared<GridGeometry>(gridManager.grid().leafGridView());

    using Problem = GetPropType<TypeTag, Properties::Problem>;
    auto problem = std::make_shared<Problem>(gridGeometry);

    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    const auto dt = getParam<Scalar>("TimeLoop.DtInitial");
    const auto porosity = getParam<Scalar>("SpatialParams.Porosity");
    const auto heatCapacity
        = porosity*getParam<Scalar>("Component.LiquidDensity")*getParam<Scalar>("Component.LiquidHeatCapacity")
          + (1.0 - porosity)*getParam<Scalar>("Component.SolidDensity")*getParam<Scalar>("Component.SolidHeatCapacity");

    using Indices = typename GetPropType<TypeTag, Properties::ModelTraits>::Indices;
    using SolutionVector = GetPropType<TypeTag, Properties::SolutionVector>;
    SolutionVector xOld(gridGeometry->numDofs());
    for (auto& priVars : xOld)
    {
        priVars[Indices::pressureIdx] = getParam<Scalar>("Problem.Pressure");
        priVars[Indices::temperatureIdx] = getParam<Scalar>("Problem.InitialTemperature");
    }

    auto x = xOld;
    for (auto& priVars : x)
        priVars[Indices::temperatureIdx] += problem->heatSource()*dt/heatCapacity;

    using GridVariables = GetPropType<TypeTag, Properties::GridVariables>;
    auto gridVariables = std::make_shared<GridVariables>(problem, gridGeometry);
    gridVariables->init(xOld);
    gridVariables->update(x);

    auto timeLoop = std::make_shared<TimeLoop<Scalar>>(0.0, dt, dt, false);

    using Assembler = Experimental::Assembler<TypeTag, DiffMethod::numeric>;
    auto assembler = std::make_shared<Assembler>(problem, gridGeometry, gridVariables, timeLoop, xOld);
    assembler->setLinearSystem();
    assembler->assembleResidual(x);

    // the residual of a local dof balances the heat that the source adds to a part of an element
    Scalar domainVolume = 0.0;
    for (const auto& element : elements(gridGeometry->gridView()))
        domainVolume += element.geometry().volume();
    const Scalar scale = std::abs(problem->heatSource())*domainVolume/gridGeometry->gridView().size(0);

    Scalar maxResidual = 0.0;
    for (const auto& residual : assembler->residual())
        maxResidual = std::max(maxResidual, std::abs(residual[Indices::energyEqIdx])/scale);

    std::cout << "max |energy residual|/(|q| mean element volume) over " << x.size() << " dofs: " << maxResidual << std::endl;

    if (!(maxResidual < 1e-10))
        DUNE_THROW(Dune::Exception, "The uniform temperature rise does not satisfy the discrete equations");

    return 0;
}
