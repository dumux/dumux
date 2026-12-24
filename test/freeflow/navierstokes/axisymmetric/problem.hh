// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \ingroup NavierStokesTests
 * \brief Axisymmetric Stokes flow with known pressure in a cylinder that contains the rotation axis
 */
#ifndef DUMUX_TEST_FREEFLOW_NAVIERSTOKES_AXISYMMETRIC_PROBLEM_HH
#define DUMUX_TEST_FREEFLOW_NAVIERSTOKES_AXISYMMETRIC_PROBLEM_HH

#include <cmath>
#include <memory>
#include <vector>

#include <dune/common/fvector.hh>

#include <dumux/common/constraintinfo.hh>
#include <dumux/common/indextraits.hh>
#include <dumux/common/parameters.hh>
#include <dumux/common/properties.hh>
#include <dumux/discretization/dirichletconstraints.hh>

namespace Dumux {

/*!
 * \ingroup NavierStokesTests
 * \brief Axisymmetric Stokes flow with known pressure in a cylinder that contains the rotation axis
 *
 * The meridian plane has the axial coordinate \f$ z \f$ as x-coordinate and the radius \f$ r \f$ as y-coordinate.
 * The velocity of the manufactured solution derives from the Stokes stream function
 * \f$ \psi = r^2 \cos(\pi r) \sin(\pi z) \f$ and the potential \f$ \phi = r^2 \cos(\pi z)/2 \f$,
 * \f[ u_z = \frac{1}{r}\frac{\partial \psi}{\partial r} + \frac{\partial \phi}{\partial z}, \quad
 *     u_r = -\frac{1}{r}\frac{\partial \psi}{\partial z} + \frac{\partial \phi}{\partial r}, \quad
 *     p = p_\mathrm{ref} + \cos(\pi r) \cos(\pi z). \f]
 * The potential part has the divergence \f$ D = \nabla^2\phi \f$ and the viscous force \f$ c \mu \nabla D \f$, where
 * \f$ c = 2 \f$ for the symmetrized velocity gradient, \f$ c = 1 \f$ for the unsymmetrized one, and the dilatation term
 * reduces \f$ c \f$ by 2/3. The boundary prescribes the velocity, the rotation axis only \f$ u_r = 0 \f$.
 */
template <class TypeTag, class BaseProblem>
class AxisymmetricStokesTestProblem : public BaseProblem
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
    using Sources = typename ParentType::Sources;

    using ConstraintInfo = Dumux::DirichletConstraintInfo<ModelTraits::numEq()>;
    using ConstraintValues = Dune::FieldVector<Scalar, ModelTraits::numEq()>;
    using GridIndexType = typename IndexTraits<GridView>::GridIndex;
    using DirichletConstraintData = Dumux::DirichletConstraintData<ConstraintInfo, ConstraintValues, GridIndexType>;

public:
    using Indices = typename ModelTraits::Indices;

    AxisymmetricStokesTestProblem(std::shared_ptr<const GridDiscretization> gridDiscretization)
    : ParentType(gridDiscretization)
    {
        referencePressure_ = getParam<Scalar>("Problem.ReferencePressure");
        rho_ = getParam<Scalar>("Component.LiquidDensity");
        mu_ = getParam<Scalar>("Component.LiquidKinematicViscosity")*rho_;
        divergenceForceFactor_ = getParam<bool>("FreeFlow.EnableUnsymmetrizedVelocityGradient", false) ? 1.0 : 2.0;
        if (getParam<bool>("FreeFlow.EnableDilatationTerm", false))
            divergenceForceFactor_ -= 2.0/3.0;

        appendBoundaryDirichletConstraints(
            constraints_, this->gridDiscretization(),
            [&] (const auto& elemDisc, const auto& boundaryFace, const auto& localDof)
            {
                ConstraintInfo info;
                if (onAxis_(boundaryFace.center()))
                    info.set(Indices::velocityYIdx, Indices::momentumYBalanceIdx);
                else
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
        if (onAxis_(globalPos))
            values.setAllFluxBoundary();
        return values;
    }

    const std::vector<DirichletConstraintData>& constraints() const
    { return constraints_; }

    //! The rotation axis has no area
    template<class ElementVariables, class FaceIpData>
    BoundaryFluxes boundaryFlux(const ElementDiscretization& elemDisc,
                                const ElementVariables& elemVars,
                                const FaceIpData& faceIpData) const
    { return BoundaryFluxes(0.0); }

    Sources sourceAtPos(const GlobalPosition& globalPos) const
    {
        using std::sin; using std::cos;
        const auto z = globalPos[0];
        const auto r = globalPos[1];

        Sources source(0.0);
        source[Indices::momentumXBalanceIdx] = pi_*sin(pi_*z)*(
            mu_*(7.0*pi_*cos(pi_*r) + 3.0*sin(pi_*r)/r - 2.0*pi_*pi_*r*sin(pi_*r)) - cos(pi_*r)
        );
        source[Indices::momentumYBalanceIdx] = -pi_*cos(pi_*z)*(
            mu_*(3.0*pi_*sin(pi_*r) + 2.0*pi_*pi_*r*cos(pi_*r)) + sin(pi_*r)
        );

        // the viscous force of the potential part
        source[Indices::momentumXBalanceIdx] -= divergenceForceFactor_*mu_*pi_*(0.5*pi_*pi_*r*r - 2.0)*sin(pi_*z);
        source[Indices::momentumYBalanceIdx] += divergenceForceFactor_*mu_*pi_*pi_*r*cos(pi_*z);
        return source;
    }

    DirichletValues analyticalSolution(const GlobalPosition& globalPos) const
    {
        using std::sin; using std::cos;
        const auto z = globalPos[0];
        const auto r = globalPos[1];

        DirichletValues values(0.0);
        values[Indices::velocityXIdx] = (2.0*cos(pi_*r) - pi_*r*sin(pi_*r) - 0.5*pi_*r*r)*sin(pi_*z);
        values[Indices::velocityYIdx] = (1.0 - pi_*cos(pi_*r))*r*cos(pi_*z);
        return values;
    }

    Dune::FieldVector<GlobalPosition, 2> gradAnalyticalSolution(const GlobalPosition& globalPos) const
    {
        using std::sin; using std::cos;
        const auto z = globalPos[0];
        const auto r = globalPos[1];

        Dune::FieldVector<GlobalPosition, 2> values;
        values[Indices::velocityXIdx][0] = pi_*(2.0*cos(pi_*r) - pi_*r*sin(pi_*r) - 0.5*pi_*r*r)*cos(pi_*z);
        values[Indices::velocityXIdx][1] = -pi_*(3.0*sin(pi_*r) + pi_*r*cos(pi_*r) + r)*sin(pi_*z);
        values[Indices::velocityYIdx][0] = pi_*(pi_*cos(pi_*r) - 1.0)*r*sin(pi_*z);
        values[Indices::velocityYIdx][1] = (pi_*(pi_*r*sin(pi_*r) - cos(pi_*r)) + 1.0)*cos(pi_*z);
        return values;
    }

    Scalar pressureAtPos(const GlobalPosition& globalPos) const
    {
        using std::cos;
        return referencePressure_ + cos(pi_*globalPos[1])*cos(pi_*globalPos[0]);
    }

    Scalar referencePressure() const
    { return referencePressure_; }

    Scalar densityAtPos(const GlobalPosition& globalPos) const
    { return rho_; }

    Scalar effectiveViscosityAtPos(const GlobalPosition& globalPos) const
    { return mu_; }

private:
    bool onAxis_(const GlobalPosition& globalPos) const
    { return globalPos[1] < 1e-7*this->gridDiscretization().bBoxMax()[1]; }

    static constexpr Scalar pi_ = M_PI;
    Scalar referencePressure_, rho_, mu_, divergenceForceFactor_;
    std::vector<DirichletConstraintData> constraints_;
};

} // end namespace Dumux

#endif
