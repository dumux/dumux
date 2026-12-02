// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \ingroup TracerTests
 * \brief The convergence test for the advection of a tracer
 */
#ifndef DUMUX_TEST_TRACER_CONVERGENCE_PROBLEM_HH
#define DUMUX_TEST_TRACER_CONVERGENCE_PROBLEM_HH

#include <cmath>

#include <dumux/common/boundarytypes.hh>
#include <dumux/common/parameters.hh>
#include <dumux/common/properties.hh>
#include <dumux/porousmediumflow/problem.hh>

namespace Dumux {

/*!
 * \ingroup TracerTests
 * \brief The convergence test for the advection of a tracer
 *
 * The mole fraction \f$ x(\mathbf{x}, t) = x_0(\mathbf{x} - \mathbf{v} t) \f$ with
 * \f$ x_0 = \frac{1}{2} + \frac{1}{2} \sin(2\pi x) \sin(2\pi y) \f$ is transported by the uniform velocity
 * \f$ \mathbf{v} \f$. It is prescribed on the whole boundary.
 */
template<class TypeTag>
class TracerConvergenceProblem : public PorousMediumFlowProblem<TypeTag>
{
    using ParentType = PorousMediumFlowProblem<TypeTag>;
    using GridGeometry = GetPropType<TypeTag, Properties::GridGeometry>;
    using GlobalPosition = typename GridGeometry::GridView::template Codim<0>::Entity::Geometry::GlobalCoordinate;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using PrimaryVariables = GetPropType<TypeTag, Properties::PrimaryVariables>;
    using BoundaryTypes = Dumux::BoundaryTypes<GetPropType<TypeTag, Properties::ModelTraits>::numEq()>;

public:
    TracerConvergenceProblem(std::shared_ptr<const GridGeometry> gridGeometry)
    : ParentType(gridGeometry)
    {}

    BoundaryTypes boundaryTypesAtPos(const GlobalPosition& globalPos) const
    {
        BoundaryTypes values;
        values.setAllDirichlet();
        return values;
    }

    PrimaryVariables dirichletAtPos(const GlobalPosition& globalPos) const
    { return PrimaryVariables(analyticalMoleFraction(globalPos, time_)); }

    PrimaryVariables initialAtPos(const GlobalPosition& globalPos) const
    { return PrimaryVariables(analyticalMoleFraction(globalPos, 0.0)); }

    Scalar analyticalMoleFraction(const GlobalPosition& globalPos, Scalar time) const
    {
        using std::sin;
        auto x = globalPos;
        x.axpy(-time, this->spatialParams().velocity());
        return 0.5 + 0.5*sin(2.0*M_PI*x[0])*sin(2.0*M_PI*x[1]);
    }

    //! Set the time at which the Dirichlet values are evaluated
    void setTime(Scalar time)
    { time_ = time; }

private:
    Scalar time_ = 0.0;
};

} // end namespace Dumux

#endif
