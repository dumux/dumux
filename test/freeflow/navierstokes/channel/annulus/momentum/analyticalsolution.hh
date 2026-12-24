// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \brief Analytical solution of Stokes flow between two coaxial cylinders with known pressure
 */
#ifndef DUMUX_TEST_FREEFLOW_NAVIERSTOKES_ANNULUS_MOMENTUM_ANALYTICAL_SOLUTION_HH
#define DUMUX_TEST_FREEFLOW_NAVIERSTOKES_ANNULUS_MOMENTUM_ANALYTICAL_SOLUTION_HH

#include <cmath>

#include <dune/common/fmatrix.hh>
#include <dune/common/fvector.hh>

#include <dumux/common/math.hh>
#include <dumux/common/parameters.hh>

namespace Dumux {

/*!
 * \brief Analytical solution of Stokes flow between two coaxial cylinders with known pressure
 *
 * The meridian plane has the radius \f$ r \f$ as x-coordinate and the axial coordinate \f$ z \f$ as y-coordinate, and
 * does not contain the rotation axis, \f$ R_i \le r \le R_o \f$. The pressure \f$ p = p_L + G (L - z) \f$ drives the
 * annular Poiseuille flow, and the cylinders let the fluid pass in radial direction with source strength \f$ A \f$
 * and expansion rate \f$ E \f$,
 * \f[ u_z = \frac{G}{4\mu} \left( R_o^2 - r^2 + (R_o^2 - R_i^2) \frac{\ln(r/R_o)}{\ln(R_o/R_i)} \right), \quad u_r = \frac{A}{r} + \frac{E r}{2}. \f]
 * The divergence of the velocity is \f$ E \f$. The viscous force of the radial velocity vanishes, as the meridian-plane
 * part and the hoop stress cancel, also for the dilatation term. The outlet pressure \f$ p_L \f$ has no influence on the velocity.
 */
template<class Scalar>
class AnnulusMomentumSolution
{
public:
    using Position = Dune::FieldVector<Scalar, 2>;
    using Velocity = Dune::FieldVector<Scalar, 2>;
    using Tensor = Dune::FieldMatrix<Scalar, 2, 2>;

    AnnulusMomentumSolution(const Position& lowerLeft, const Position& upperRight)
    : innerRadius_(lowerLeft[0])
    , outerRadius_(upperRight[0])
    , length_(upperRight[1])
    {
        pressureGradient_ = getParam<Scalar>("Problem.PressureGradient");
        outletPressure_ = getParam<Scalar>("Problem.OutletPressure");
        sourceStrength_ = getParam<Scalar>("Problem.SourceStrength");
        expansionRate_ = getParam<Scalar>("Problem.ExpansionRate");
        enableUnsymmetrizedVelocityGradient_ = getParam<bool>("FreeFlow.EnableUnsymmetrizedVelocityGradient", false);
        enableDilatationTerm_ = getParam<bool>("FreeFlow.EnableDilatationTerm", false);
        rho_ = getParam<Scalar>("Component.LiquidDensity");
        mu_ = getParam<Scalar>("Component.LiquidKinematicViscosity")*rho_;
    }

    Velocity velocity(const Position& pos) const
    {
        using std::log;
        const auto r = pos[0];
        const auto Ri2 = innerRadius_*innerRadius_;
        const auto Ro2 = outerRadius_*outerRadius_;
        return {
            sourceStrength_/r + 0.5*expansionRate_*r,
            pressureGradient_/(4.0*mu_)*(Ro2 - r*r + (Ro2 - Ri2)*log(r/outerRadius_)/log(outerRadius_/innerRadius_))
        };
    }

    Tensor velocityGradient(const Position& pos) const
    {
        using std::log;
        const auto r = pos[0];
        const auto Ri2 = innerRadius_*innerRadius_;
        const auto Ro2 = outerRadius_*outerRadius_;
        Tensor gradV(0.0);
        gradV[0][0] = -sourceStrength_/(r*r) + 0.5*expansionRate_;
        gradV[1][0] = pressureGradient_/(4.0*mu_)*(-2.0*r + (Ro2 - Ri2)/(r*log(outerRadius_/innerRadius_)));
        return gradV;
    }

    Scalar pressure(const Position& pos) const
    { return outletPressure_ + pressureGradient_*(length_ - pos[1]); }

    //! A constant pressure level of the order of the pressure itself
    Scalar referencePressure() const
    { return outletPressure_; }

    //! The momentum flux over a face with given normal, for the pressure relative to the reference pressure
    Velocity momentumFlux(const Position& pos, const Position& normal) const
    {
        Tensor stress = velocityGradient(pos);
        if (!enableUnsymmetrizedVelocityGradient_)
            stress += getTransposed(stress);
        stress *= -mu_;

        Velocity flux(0.0);
        stress.mv(normal, flux);
        flux.axpy(pressure(pos) - referencePressure(), normal);
        if (enableDilatationTerm_)
            flux.axpy(2.0/3.0*mu_*expansionRate_, normal);
        return flux;
    }

    Scalar density() const
    { return rho_; }

    Scalar viscosity() const
    { return mu_; }

private:
    Scalar innerRadius_, outerRadius_, length_;
    Scalar pressureGradient_, outletPressure_, sourceStrength_, expansionRate_, rho_, mu_;
    bool enableUnsymmetrizedVelocityGradient_, enableDilatationTerm_;
};

} // end namespace Dumux

#endif
