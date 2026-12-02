// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \ingroup TracerTests
 * \brief The properties of the convergence test for the advection of a tracer
 */
#ifndef DUMUX_TEST_TRACER_CONVERGENCE_PROPERTIES_HH
#define DUMUX_TEST_TRACER_CONVERGENCE_PROPERTIES_HH

#include <string>

#include <dune/common/fvector.hh>
#include <dune/grid/uggrid.hh>

#include <dumux/discretization/pq1bubble.hh>
#include <dumux/flux/referencesystemformulation.hh>
#include <dumux/material/fluidsystems/base.hh>
#include <dumux/porousmediumflow/tracer/model.hh>

#include "spatialparams.hh"
#include "problem.hh"

namespace Dumux {

/*!
 * \ingroup TracerTests
 * \brief No molecular diffusion, the tracer is transported by advection only
 */
template<class Scalar, int numComponents>
struct NoMolecularDiffusion
{
    static constexpr ReferenceSystemFormulation referenceSystemFormulation()
    { return ReferenceSystemFormulation::molarAveraged; }

    template<class... Args>
    static Dune::FieldVector<Scalar, numComponents> flux(const Args&...)
    { return Dune::FieldVector<Scalar, numComponents>(0.0); }
};

} // end namespace Dumux

namespace Dumux::Properties {

namespace TTag {
struct TracerConvergence { using InheritsFrom = std::tuple<Tracer>; };
struct TracerConvergencePQ1Bubble { using InheritsFrom = std::tuple<TracerConvergence, PQ1BubbleModel>; };
} // end namespace TTag

template<class TypeTag>
struct Grid<TypeTag, TTag::TracerConvergence> { using type = Dune::UGGrid<2>; };

template<class TypeTag>
struct Problem<TypeTag, TTag::TracerConvergence> { using type = TracerConvergenceProblem<TypeTag>; };

template<class TypeTag>
struct SpatialParams<TypeTag, TTag::TracerConvergence>
{
    using type = TracerConvergenceSpatialParams<GetPropType<TypeTag, Properties::GridGeometry>,
                                                GetPropType<TypeTag, Properties::Scalar>>;
};

template<class TypeTag>
struct UseMoles<TypeTag, TTag::TracerConvergence> { static constexpr bool value = true; };

//! One tracer component without diffusion
template<class TypeTag>
class TracerConvergenceFluidSystem
: public FluidSystems::Base<GetPropType<TypeTag, Properties::Scalar>, TracerConvergenceFluidSystem<TypeTag>>
{
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;

public:
    static constexpr bool isTracerFluidSystem()
    { return true; }

    static constexpr int numComponents = 1;
    static constexpr int numPhases = 1;

    static std::string componentName(int compIdx)
    { return "tracer"; }

    static std::string phaseName(int phaseIdx = 0)
    { return "liquid"; }

    static Scalar molarMass(unsigned int compIdx)
    { return 1.0; }

    template<class Problem, class Element, class SubControlVolume>
    static Scalar binaryDiffusionCoefficient(unsigned int compIdx,
                                             const Problem& problem,
                                             const Element& element,
                                             const SubControlVolume& scv)
    { return 0.0; }

    static constexpr bool isCompressible(int phaseIdx)
    { return false; }

    static constexpr bool viscosityIsConstant(int phaseIdx)
    { return true; }
};

template<class TypeTag>
struct FluidSystem<TypeTag, TTag::TracerConvergence> { using type = TracerConvergenceFluidSystem<TypeTag>; };

template<class TypeTag>
struct MolecularDiffusionType<TypeTag, TTag::TracerConvergence>
{
    using type = NoMolecularDiffusion<GetPropType<TypeTag, Properties::Scalar>,
                                      GetPropType<TypeTag, Properties::ModelTraits>::numFluidComponents()>;
};

} // end namespace Dumux::Properties

#endif
