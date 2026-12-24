// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \brief Stokes flow between two coaxial cylinders with known pressure (assembly with local degrees of freedom)
 */
#ifndef DUMUX_TEST_FREEFLOW_NAVIERSTOKES_ANNULUS_MOMENTUM_PROBLEM_NEWINTERFACE_HH
#define DUMUX_TEST_FREEFLOW_NAVIERSTOKES_ANNULUS_MOMENTUM_PROBLEM_NEWINTERFACE_HH

#include <memory>
#include <vector>

#include <dune/common/fvector.hh>

#include <dumux/common/constraintinfo.hh>
#include <dumux/common/indextraits.hh>
#include <dumux/common/properties.hh>
#include <dumux/discretization/dirichletconstraints.hh>

#include "analyticalsolution.hh"

namespace Dumux {

/*!
 * \brief Stokes flow between two coaxial cylinders with known pressure (assembly with local degrees of freedom)
 *
 * See AnnulusMomentumSolution for the analytical solution. Both cylinders and the inlet
 * prescribe the velocity, the outlet the traction.
 */
template <class TypeTag, class BaseProblem>
class FreeFlowAnnulusMomentumProblemNewInterface : public BaseProblem
{
    using ParentType = BaseProblem;
    using GridDiscretization = GetPropType<TypeTag, Properties::GridGeometry>;
    using ElementDiscretization = typename GridDiscretization::LocalView;
    using GridView = typename GridDiscretization::GridView;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using ModelTraits = GetPropType<TypeTag, Properties::ModelTraits>;
    using Element = typename GridView::template Codim<0>::Entity;
    using GlobalPosition = typename Element::Geometry::GlobalCoordinate;
    using DirichletValues = typename ParentType::DirichletValues;
    using BoundaryFluxes = typename ParentType::BoundaryFluxes;
    using BoundaryTypes = typename ParentType::BoundaryTypes;

    using ConstraintInfo = Dumux::DirichletConstraintInfo<ModelTraits::numEq()>;
    using ConstraintValues = Dune::FieldVector<Scalar, ModelTraits::numEq()>;
    using GridIndexType = typename IndexTraits<GridView>::GridIndex;
    using DirichletConstraintData = Dumux::DirichletConstraintData<ConstraintInfo, ConstraintValues, GridIndexType>;

public:
    using Indices = typename ModelTraits::Indices;

    FreeFlowAnnulusMomentumProblemNewInterface(std::shared_ptr<const GridDiscretization> gridDiscretization)
    : ParentType(gridDiscretization)
    , solution_(gridDiscretization->bBoxMin(), gridDiscretization->bBoxMax())
    {
        eps_ = 1e-7*(gridDiscretization->bBoxMax()[0] - gridDiscretization->bBoxMin()[0]);

        appendBoundaryDirichletConstraints(
            constraints_, this->gridDiscretization(),
            [&] (const auto& elemDisc, const auto& boundaryFace, const auto& localDof)
            {
                ConstraintInfo info;
                if (!onUpperBoundary_(boundaryFace.center()))
                    info.setAll();
                return info;
            },
            [&] (const auto& elemDisc, const auto& localDof)
            { return analyticalSolution(ipData(elemDisc, localDof).global()); }
        );
    }

    BoundaryTypes boundaryTypesAtPos(const GlobalPosition& globalPos) const
    {
        BoundaryTypes values;
        if (onUpperBoundary_(globalPos))
            values.setAllFluxBoundary();
        return values;
    }

    const std::vector<DirichletConstraintData>& constraints() const
    { return constraints_; }

    template<class ElementVariables, class FaceIpData>
    BoundaryFluxes boundaryFlux(const ElementDiscretization& elemDisc,
                                const ElementVariables& elemVars,
                                const FaceIpData& faceIpData) const
    { return solution_.momentumFlux(faceIpData.global(), faceIpData.unitOuterNormal()); }

    DirichletValues analyticalSolution(const GlobalPosition& globalPos) const
    { return solution_.velocity(globalPos); }

    Dune::FieldVector<GlobalPosition, 2> gradAnalyticalSolution(const GlobalPosition& globalPos) const
    {
        const auto gradV = solution_.velocityGradient(globalPos);
        return { gradV[0], gradV[1] };
    }

    Scalar densityAtPos(const GlobalPosition& globalPos) const
    { return solution_.density(); }

    Scalar effectiveViscosityAtPos(const GlobalPosition& globalPos) const
    { return solution_.viscosity(); }

    Scalar pressureAtPos(const GlobalPosition& globalPos) const
    { return solution_.pressure(globalPos); }

    Scalar referencePressure() const
    { return solution_.referencePressure(); }

private:
    bool onUpperBoundary_(const GlobalPosition& globalPos) const
    { return globalPos[1] > this->gridDiscretization().bBoxMax()[1] - eps_; }

    AnnulusMomentumSolution<Scalar> solution_;
    Scalar eps_;
    std::vector<DirichletConstraintData> constraints_;
};

} // end namespace Dumux

#endif
