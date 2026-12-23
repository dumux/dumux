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

#include <memory>
#include <string>

#include <dumux/common/parameters.hh>
#include <dumux/common/properties.hh>

#include "analyticalsolution.hh"

namespace Dumux {

/*!
 * \brief Stokes flow between two coaxial cylinders with known pressure
 *
 * See AnnulusMomentumSolution for the analytical solution. Both cylinders and the inlet
 * prescribe the velocity, the outlet the traction.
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

public:
    using Indices = typename ModelTraits::Indices;

    FreeFlowAnnulusMomentumProblem(std::shared_ptr<const GridGeometry> gridGeometry)
    : ParentType(gridGeometry)
    , solution_(gridGeometry->bBoxMin(), gridGeometry->bBoxMax())
    {
        name_ = getParamFromGroup<std::string>(this->paramGroup(), "Problem.Name");
        eps_ = 1e-7*(this->gridGeometry().bBoxMax()[0] - this->gridGeometry().bBoxMin()[0]);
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
    { return solution_.momentumFlux(scvf.ipGlobal(), scvf.unitOuterNormal()); }

    DirichletValues dirichletAtPos(const GlobalPosition& globalPos) const
    { return analyticalSolution(globalPos); }

    DirichletValues analyticalSolution(const GlobalPosition& globalPos, Scalar time = 0.0) const
    { return solution_.velocity(globalPos); }

    Scalar densityAtPos(const GlobalPosition& globalPos) const
    { return solution_.density(); }

    Scalar effectiveViscosityAtPos(const GlobalPosition& globalPos) const
    { return solution_.viscosity(); }

    Scalar pressureAtPos(const GlobalPosition& globalPos) const
    { return analyticalPressure(globalPos); }

    Scalar analyticalPressure(const GlobalPosition& globalPos) const
    { return solution_.pressure(globalPos); }

    Scalar referencePressure() const
    { return solution_.referencePressure(); }

private:
    bool onInnerBoundary_(const GlobalPosition& globalPos) const
    { return globalPos[0] < this->gridGeometry().bBoxMin()[0] + eps_; }

    bool onOuterBoundary_(const GlobalPosition& globalPos) const
    { return globalPos[0] > this->gridGeometry().bBoxMax()[0] - eps_; }

    bool onUpperBoundary_(const GlobalPosition& globalPos) const
    { return globalPos[1] > this->gridGeometry().bBoxMax()[1] - eps_; }

    std::string name_;
    AnnulusMomentumSolution<Scalar> solution_;
    Scalar eps_;
};

} // end namespace Dumux

#endif
