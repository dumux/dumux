// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \ingroup OnePTests
 * \brief Uniform heating of a closed domain
 */
#ifndef DUMUX_ONEPNI_HEATING_PROBLEM_HH
#define DUMUX_ONEPNI_HEATING_PROBLEM_HH

#include <dumux/common/parameters.hh>
#include <dumux/common/properties.hh>
#include <dumux/common/numeqvector.hh>
#include <dumux/common/problemwithspatialparams.hh>
#include <dumux/common/boundarytypes.hh>

namespace Dumux {

/*!
 * \ingroup OnePTests
 * \brief Uniform heating of a closed domain
 *
 * The fluid is at rest, no heat crosses the boundary, and the uniform source \f$ q \f$ heats the domain,
 * so the temperature stays uniform and rises at the rate \f$ q / (\varrho c)_\mathrm{eff} \f$ with
 * \f$ (\varrho c)_\mathrm{eff} = \phi \varrho_f c_f + (1 - \phi) \varrho_s c_s \f$.
 */
template<class TypeTag>
class OnePNIHeatingProblem : public Experimental::ProblemWithSpatialParams<TypeTag>
{
    using ParentType = Experimental::ProblemWithSpatialParams<TypeTag>;

    using GridDiscretization = GetPropType<TypeTag, Properties::GridGeometry>;
    using GridView = typename GridDiscretization::GridView;
    using GlobalPosition = typename GridView::template Codim<0>::Entity::Geometry::GlobalCoordinate;

    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using PrimaryVariables = GetPropType<TypeTag, Properties::PrimaryVariables>;
    using NumEqVector = Dumux::NumEqVector<PrimaryVariables>;
    using ModelTraits = GetPropType<TypeTag, Properties::ModelTraits>;
    using Indices = typename ModelTraits::Indices;
    using BoundaryTypes = Dumux::Experimental::BoundaryTypes<ModelTraits::numEq()>;

public:
    OnePNIHeatingProblem(std::shared_ptr<const GridDiscretization> gridDiscretization)
    : ParentType(gridDiscretization)
    , heatSource_(getParam<Scalar>("Problem.HeatSource"))
    {}

    BoundaryTypes boundaryTypesAtPos(const GlobalPosition& globalPos) const
    {
        // the domain is closed, so no equation receives a boundary flux
        return BoundaryTypes{};
    }

    NumEqVector sourceAtPos(const GlobalPosition& globalPos) const
    {
        NumEqVector source(0.0);
        source[Indices::energyEqIdx] = heatSource_;
        return source;
    }

    Scalar heatSource() const
    { return heatSource_; }

private:
    Scalar heatSource_;
};

} // end namespace Dumux

#endif
