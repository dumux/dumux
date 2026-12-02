// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \brief Stokes flow between two coaxial cylinders with known pressure
 */
#ifndef DUMUX_TEST_FREEFLOW_NAVIERSTOKES_ANNULUS_MOMENTUM_PROBLEM_HH
#define DUMUX_TEST_FREEFLOW_NAVIERSTOKES_ANNULUS_MOMENTUM_PROBLEM_HH

#include <cmath>
#include <memory>
#include <string>

#include <dune/common/fmatrix.hh>

#include <dumux/common/math.hh>
#include <dumux/common/parameters.hh>
#include <dumux/common/properties.hh>

namespace Dumux {

/*!
 * \brief Stokes flow between two coaxial cylinders with known pressure
 *
 * The meridian plane has the radius \f$ r \f$ as x-coordinate and the axial coordinate \f$ z \f$ as y-coordinate, and
 * does not contain the rotation axis, \f$ R_i \le r \le R_o \f$. The pressure \f$ p = G (L - z) \f$ drives the
 * annular Poiseuille flow, and the cylinders let the fluid pass in radial direction with source strength \f$ A \f$,
 * \f[ u_z = \frac{G}{4\mu} \left( R_o^2 - r^2 + (R_o^2 - R_i^2) \frac{\ln(r/R_o)}{\ln(R_o/R_i)} \right), \quad u_r = \frac{A}{r}. \f]
 * The radial velocity is divergence-free and its viscous force vanishes, as the meridian-plane part and the hoop
 * stress cancel. Both cylinders and the inlet prescribe the velocity, the outlet the traction.
 */
template <class TypeTag, class BaseProblem>
class FreeFlowAnnulusMomentumProblem : public BaseProblem
{
    using ParentType = BaseProblem;
    using GridGeometry = GetPropType<TypeTag, Properties::GridGeometry>;
    using FVElementGeometry = typename GridGeometry::LocalView;
    using SubControlVolumeFace = typename FVElementGeometry::SubControlVolumeFace;
    using GridView = typename GridGeometry::GridView;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using ModelTraits = GetPropType<TypeTag, Properties::ModelTraits>;
    using Element = typename GridView::template Codim<0>::Entity;
    using GlobalPosition = typename Element::Geometry::GlobalCoordinate;
    using DirichletValues = typename ParentType::DirichletValues;
    using BoundaryFluxes = typename ParentType::BoundaryFluxes;
    using BoundaryTypes = typename ParentType::BoundaryTypes;
    using Tensor = Dune::FieldMatrix<Scalar, 2, 2>;

public:
    using Indices = typename ModelTraits::Indices;

    FreeFlowAnnulusMomentumProblem(std::shared_ptr<const GridGeometry> gridGeometry)
    : ParentType(gridGeometry)
    {
        name_ = getParamFromGroup<std::string>(this->paramGroup(), "Problem.Name");
        pressureGradient_ = getParamFromGroup<Scalar>(this->paramGroup(), "Problem.PressureGradient");
        sourceStrength_ = getParamFromGroup<Scalar>(this->paramGroup(), "Problem.SourceStrength");
        enableUnsymmetrizedVelocityGradient_
            = getParamFromGroup<bool>(this->paramGroup(), "FreeFlow.EnableUnsymmetrizedVelocityGradient", false);
        rho_ = getParam<Scalar>("Component.LiquidDensity");
        mu_ = getParam<Scalar>("Component.LiquidKinematicViscosity")*rho_;

        innerRadius_ = this->gridGeometry().bBoxMin()[0];
        outerRadius_ = this->gridGeometry().bBoxMax()[0];
        eps_ = 1e-7*(outerRadius_ - innerRadius_);
    }

    const std::string& name() const
    { return name_; }

    BoundaryTypes boundaryTypesAtPos(const GlobalPosition& globalPos) const
    {
        BoundaryTypes values;
        if (onUpperBoundary_(globalPos) && !onInnerBoundary_(globalPos) && !onOuterBoundary_(globalPos))
            values.setAllNeumann();
        else
            values.setAllDirichlet();
        return values;
    }

    template<class ElementVolumeVariables, class ElementFluxVariablesCache>
    BoundaryFluxes neumann(const Element& element,
                           const FVElementGeometry& fvGeometry,
                           const ElementVolumeVariables& elemVolVars,
                           const ElementFluxVariablesCache& elemFluxVarsCache,
                           const SubControlVolumeFace& scvf) const
    {
        const auto& globalPos = scvf.ipGlobal();
        const auto& normal = scvf.unitOuterNormal();
        Tensor stress = analyticalVelocityGradient_(globalPos);
        if (!enableUnsymmetrizedVelocityGradient_)
            stress += getTransposed(stress);
        stress *= -mu_;

        BoundaryFluxes values(0.0);
        stress.umv(normal, values);
        values.axpy(analyticalPressure(globalPos), normal);
        return values;
    }

    DirichletValues dirichletAtPos(const GlobalPosition& globalPos) const
    { return analyticalSolution(globalPos); }

    DirichletValues analyticalSolution(const GlobalPosition& globalPos, Scalar time = 0.0) const
    {
        using std::log;
        const auto r = globalPos[0];
        const auto Ri2 = innerRadius_*innerRadius_;
        const auto Ro2 = outerRadius_*outerRadius_;
        DirichletValues values(0.0);
        values[Indices::velocityXIdx] = sourceStrength_/r;
        values[Indices::velocityYIdx] = pressureGradient_/(4.0*mu_)
            *(Ro2 - r*r + (Ro2 - Ri2)*log(r/outerRadius_)/log(outerRadius_/innerRadius_));
        return values;
    }

    Scalar densityAtPos(const GlobalPosition& globalPos) const
    { return rho_; }

    Scalar effectiveViscosityAtPos(const GlobalPosition& globalPos) const
    { return mu_; }

    Scalar pressureAtPos(const GlobalPosition& globalPos) const
    { return analyticalPressure(globalPos); }

    Scalar analyticalPressure(const GlobalPosition& globalPos) const
    { return pressureGradient_*(this->gridGeometry().bBoxMax()[1] - globalPos[1]); }

private:
    Tensor analyticalVelocityGradient_(const GlobalPosition& globalPos) const
    {
        using std::log;
        const auto r = globalPos[0];
        const auto Ri2 = innerRadius_*innerRadius_;
        const auto Ro2 = outerRadius_*outerRadius_;
        Tensor gradV(0.0);
        gradV[Indices::velocityXIdx][0] = -sourceStrength_/(r*r);
        gradV[Indices::velocityYIdx][0] = pressureGradient_/(4.0*mu_)
            *(-2.0*r + (Ro2 - Ri2)/(r*log(outerRadius_/innerRadius_)));
        return gradV;
    }

    bool onInnerBoundary_(const GlobalPosition& globalPos) const
    { return globalPos[0] < innerRadius_ + eps_; }

    bool onOuterBoundary_(const GlobalPosition& globalPos) const
    { return globalPos[0] > outerRadius_ - eps_; }

    bool onUpperBoundary_(const GlobalPosition& globalPos) const
    { return globalPos[1] > this->gridGeometry().bBoxMax()[1] - eps_; }

    std::string name_;
    Scalar pressureGradient_, sourceStrength_, rho_, mu_;
    bool enableUnsymmetrizedVelocityGradient_;
    Scalar innerRadius_, outerRadius_, eps_;
};

} // end namespace Dumux

#endif
