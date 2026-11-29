// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \ingroup OnePTests
 * \brief The convergence test for the stationary flow of an ideal gas stated in terms of the new interfaces
 */
#ifndef DUMUX_TEST_ONEP_IDEALGAS_PROBLEM_NEW_INTERFACE_HH
#define DUMUX_TEST_ONEP_IDEALGAS_PROBLEM_NEW_INTERFACE_HH

#include <memory>
#include <vector>

#include <dune/common/fvector.hh>

#include <dumux/common/boundarytypes.hh>
#include <dumux/common/constraintinfo.hh>
#include <dumux/common/indextraits.hh>
#include <dumux/common/parameters.hh>
#include <dumux/common/problemwithspatialparams.hh>
#include <dumux/common/properties.hh>
#include <dumux/discretization/dirichletconstraints.hh>

#include "analyticalsolution.hh"

namespace Dumux {

/*!
 * \ingroup OnePTests
 * \brief The convergence test for the stationary flow of an ideal gas stated in terms of the new interfaces
 *
 * Every local dof on the boundary is constrained to the analytical solution IdealGasPressure.
 */
template<class TypeTag>
class IdealGasProblemNewInterface : public Experimental::ProblemWithSpatialParams<TypeTag>
{
    using ParentType = Experimental::ProblemWithSpatialParams<TypeTag>;
    using GridDiscretization = GetPropType<TypeTag, Properties::GridGeometry>;
    using GridView = typename GridDiscretization::GridView;
    using GlobalPosition = typename GridView::template Codim<0>::Entity::Geometry::GlobalCoordinate;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using ModelTraits = GetPropType<TypeTag, Properties::ModelTraits>;
    using BoundaryTypes = Dumux::Experimental::BoundaryTypes<ModelTraits::numEq()>;

    using ConstraintInfo = Dumux::DirichletConstraintInfo<ModelTraits::numEq()>;
    using ConstraintValues = Dune::FieldVector<Scalar, ModelTraits::numEq()>;
    using GridIndexType = typename IndexTraits<GridView>::GridIndex;
    using DirichletConstraintData = Dumux::DirichletConstraintData<ConstraintInfo, ConstraintValues, GridIndexType>;

public:
    IdealGasProblemNewInterface(std::shared_ptr<const GridDiscretization> gridDiscretization)
    : ParentType(gridDiscretization)
    {
        appendBoundaryDirichletConstraints(
            constraints_, this->gridDiscretization(),
            [] (const auto& elemDisc, const auto& boundaryFace, const auto& localDof)
            {
                ConstraintInfo info;
                info.setAll();
                return info;
            },
            [&] (const auto& elemDisc, const auto& localDof)
            { return ConstraintValues(pressure_(ipData(elemDisc, localDof).global())); }
        );
    }

    //! The whole boundary is constrained, no equation receives a boundary flux
    BoundaryTypes boundaryTypesAtPos(const GlobalPosition& globalPos) const
    { return BoundaryTypes{}; }

    const std::vector<DirichletConstraintData>& constraints() const
    { return constraints_; }

    Scalar analyticalPressure(const GlobalPosition& globalPos) const
    { return pressure_(globalPos); }

private:
    IdealGasPressure<Scalar, GlobalPosition> pressure_;
    std::vector<DirichletConstraintData> constraints_;
};

} // end namespace Dumux

#endif
