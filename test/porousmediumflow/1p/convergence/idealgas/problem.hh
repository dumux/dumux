// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \ingroup OnePTests
 * \brief The convergence test for the stationary flow of an ideal gas
 */
#ifndef DUMUX_TEST_ONEP_IDEALGAS_PROBLEM_HH
#define DUMUX_TEST_ONEP_IDEALGAS_PROBLEM_HH

#include <dumux/common/boundarytypes.hh>
#include <dumux/common/parameters.hh>
#include <dumux/common/properties.hh>
#include <dumux/porousmediumflow/problem.hh>

#include "analyticalsolution.hh"

namespace Dumux {

/*!
 * \ingroup OnePTests
 * \brief The convergence test for the stationary flow of an ideal gas
 *
 * The pressure is prescribed on the whole boundary by the analytical solution IdealGasPressure.
 */
template<class TypeTag>
class IdealGasProblem : public PorousMediumFlowProblem<TypeTag>
{
    using ParentType = PorousMediumFlowProblem<TypeTag>;
    using GridGeometry = GetPropType<TypeTag, Properties::GridGeometry>;
    using GlobalPosition = typename GridGeometry::GridView::template Codim<0>::Entity::Geometry::GlobalCoordinate;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using PrimaryVariables = GetPropType<TypeTag, Properties::PrimaryVariables>;
    using BoundaryTypes = Dumux::BoundaryTypes<GetPropType<TypeTag, Properties::ModelTraits>::numEq()>;

public:
    IdealGasProblem(std::shared_ptr<const GridGeometry> gridGeometry)
    : ParentType(gridGeometry)
    {}

    BoundaryTypes boundaryTypesAtPos(const GlobalPosition& globalPos) const
    {
        BoundaryTypes values;
        values.setAllDirichlet();
        return values;
    }

    PrimaryVariables dirichletAtPos(const GlobalPosition& globalPos) const
    { return PrimaryVariables(pressure_(globalPos)); }

    Scalar analyticalPressure(const GlobalPosition& globalPos) const
    { return pressure_(globalPos); }

private:
    IdealGasPressure<Scalar, GlobalPosition> pressure_;
};

} // end namespace Dumux

#endif
