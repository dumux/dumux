// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \ingroup OnePTests
 * \brief Pressure of the stationary flow of an ideal gas through a homogeneous porous medium
 */
#ifndef DUMUX_TEST_ONEP_IDEALGAS_ANALYTICAL_SOLUTION_HH
#define DUMUX_TEST_ONEP_IDEALGAS_ANALYTICAL_SOLUTION_HH

#include <cmath>

#include <dumux/common/parameters.hh>

namespace Dumux {

/*!
 * \ingroup OnePTests
 * \brief Pressure of the stationary flow of an ideal gas with constant viscosity through a homogeneous porous medium
 *
 * The density of an ideal gas is proportional to the pressure, so the mass flux
 * \f$ -\frac{\varrho}{\mu} K \nabla p \f$ is proportional to \f$ -\nabla p^2 \f$. It is divergence free for
 * \f[ p^2 = p_0^2 + a \, \mathbf{d} \cdot \mathbf{x}, \f]
 * with the unit vector \f$ \mathbf{d} = (\cos\theta, \sin\theta) \f$ along the flow.
 */
template<class Scalar, class GlobalPosition>
class IdealGasPressure
{
public:
    IdealGasPressure()
    : pressureAtOrigin_(getParam<Scalar>("Problem.PressureAtOrigin"))
    , pressureSquaredGradient_(getParam<Scalar>("Problem.PressureSquaredGradient"))
    {
        using std::cos; using std::sin;
        const auto angle = getParam<Scalar>("Problem.FlowAngle");
        direction_ = { cos(angle), sin(angle) };
    }

    Scalar operator()(const GlobalPosition& globalPos) const
    {
        using std::sqrt;
        return sqrt(pressureAtOrigin_*pressureAtOrigin_ + pressureSquaredGradient_*(direction_*globalPos));
    }

private:
    Scalar pressureAtOrigin_;
    Scalar pressureSquaredGradient_;
    GlobalPosition direction_;
};

} // end namespace Dumux

#endif
