// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \ingroup EmbeddedTests
 * \brief The block-diagonal AMG solver of the embedded coupling compiles for a network grid that cannot communicate
 *
 * The explicit instantiations instantiate every member function of the solver and its constructor.
 */
#include <config.h>

#include <memory>
#include <string>
#include <tuple>

#include <dune/foamgrid/foamgrid.hh>
#include <dune/istl/solvers.hh>

namespace Dumux::Properties::TTag {
struct NetworkSequentialCC;
} // end namespace Dumux::Properties::TTag

#include "properties.hh"

#include <dumux/linear/linearsolvertraits.hh>
#include <dumux/multidomain/embedded/blockdiagamgsolver.hh>

namespace Dumux::Properties {

namespace TTag {
struct NetworkSequentialCC { using InheritsFrom = std::tuple<NetworkCC>; };
} // end namespace TTag

template<class TypeTag>
struct Grid<TypeTag, TTag::NetworkSequentialCC> { using type = Dune::FoamGrid<1, 3>; };

} // end namespace Dumux::Properties

namespace Dumux {

using BulkGridGeometry = GetPropType<Properties::TTag::TissueCC, Properties::GridGeometry>;
using NetworkGridGeometry = GetPropType<Properties::TTag::NetworkSequentialCC, Properties::GridGeometry>;
using TestCouplingManager = GetPropType<Properties::TTag::TissueCC, Properties::CouplingManager>;
using TestSolver = EmbeddedBlockDiagAMGSolver<TestCouplingManager, Dune::BiCGSTABSolver>;

static_assert(!LinearSolverTraits<NetworkGridGeometry>::canCommunicate);

template class EmbeddedBlockDiagAMGSolver<TestCouplingManager, Dune::BiCGSTABSolver>;
template TestSolver::EmbeddedBlockDiagAMGSolver(const std::tuple<std::shared_ptr<BulkGridGeometry>, std::shared_ptr<NetworkGridGeometry>>&,
                                                std::shared_ptr<TestCouplingManager>, const std::string&);

} // end namespace Dumux

int main()
{ return 0; }
