// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \brief Test the analytic differentiation mode of the CVFE local assembler
 *
 * The same nonlinear diffusion problem is assembled twice, differing only in how the Jacobian is
 * obtained, and the two matrices are compared entry by entry. `DiffMethod::analytic` routes
 * through the local residual's `addFluxAndSourceJacobian`, `addStorageJacobian` and
 * `addInertiaJacobian`, `DiffMethod::numeric` through deflection of every local dof, so agreement
 * is a statement about the hand-written derivatives and about the assembler that calls them:
 * stationary, with the implicit Euler method, and for the implicit solves of a time integration
 * method, whose weights the assembler applies to each operator.
 */
#include <config.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include <dune/common/parallel/mpihelper.hh>

#include <dumux/common/initialize.hh>
#include <dune/common/parametertree.hh>

#include <dumux/common/parameters.hh>
#include <dumux/common/properties.hh>
#include <dumux/common/timeloop.hh>
#include <dumux/assembly/assembler.hh>
#include <dumux/assembly/multistageassembler.hh>
#include <dumux/assembly/diffmethod.hh>
#include <dumux/linear/dunevectors.hh>
#include <dumux/experimental/timestepping/implicitsolve.hh>
#include <dumux/experimental/timestepping/multistagemethods.hh>
#include <dumux/experimental/timestepping/timelevel.hh>

#include "properties.hh"

namespace {

//! the largest relative difference between two assembled Jacobians
template<class Matrix>
double compare(const Matrix& analytic, const Matrix& numeric)
{
    double worst = 0.0;
    double scale = 0.0;
    for (auto row = numeric.begin(); row != numeric.end(); ++row)
        for (auto entry = row->begin(); entry != row->end(); ++entry)
        {
            const auto reference = (*entry)[0][0];
            const auto value = analytic[row.index()][entry.index()][0][0];
            scale = std::max(scale, std::abs(reference));
            worst = std::max(worst, std::abs(value - reference));
        }
    // an identically zero Jacobian compares equal to anything and tests nothing
    if (scale == 0.0)
        return std::numeric_limits<double>::infinity();
    return worst/scale;
}

//! The grid, the problem and two linearisation points of one scheme
template<class TypeTag>
struct Setup
{
    using Grid = Dumux::GetPropType<TypeTag, Dumux::Properties::Grid>;
    using GridGeometry = Dumux::GetPropType<TypeTag, Dumux::Properties::GridGeometry>;
    using Problem = Dumux::GetPropType<TypeTag, Dumux::Properties::Problem>;
    using GridVariables = Dumux::GetPropType<TypeTag, Dumux::Properties::GridVariables>;
    using SolutionVector = Dumux::GetPropType<TypeTag, Dumux::Properties::SolutionVector>;

    explicit Setup(int cells)
    : grid(Dune::FieldVector<double, 2>(1.0), std::array<int, 2>{cells, cells})
    , gridGeometry(std::make_shared<GridGeometry>(grid.leafGridView()))
    , problem(std::make_shared<Problem>(gridGeometry))
    , x(gridGeometry->numDofs())
    , xPrev(gridGeometry->numDofs())
    {
        // linearisation points, not solutions: deliberately varying from dof to dof, so that
        // no two neighbouring shape-function contributions can cancel an error in the derivative
        for (std::size_t i = 0; i < x.size(); ++i)
        {
            x[i] = 0.3 + 0.4*std::sin(1.7*double(i)) + 0.2*std::cos(0.9*double(i));
            xPrev[i] = 0.2 + 0.3*std::cos(1.3*double(i));
        }
    }

    Grid grid;
    std::shared_ptr<GridGeometry> gridGeometry;
    std::shared_ptr<Problem> problem;
    SolutionVector x, xPrev;
};

//! Whether the Jacobians agree within the tolerance and the residuals, the same code in both, exactly
template<class AssemblerA, class AssemblerB>
bool check(const std::string& name, AssemblerA& analytic, AssemblerB& numeric, double tolerance)
{
    const auto jacobianError = compare(analytic.jacobian(), numeric.jacobian());

    auto residualDifference = analytic.residual();
    residualDifference -= numeric.residual();
    const auto residualError = residualDifference.infinity_norm()
                             / std::max(numeric.residual().infinity_norm(), 1e-30);

    const bool passed = jacobianError < tolerance && residualError == 0.0;
    std::cout << name << ": jacobian " << jacobianError << ", residual " << residualError
              << (passed ? "  PASS" : "  FAIL") << std::endl;
    return passed;
}

using Weights = Dumux::Experimental::OperatorWeights<double>;

std::string label(const Weights& weights)
{
    std::ostringstream s;
    s << "w_I " << weights.inertia << ", w_M " << weights.storage << ", w_R " << weights.spatial;
    return s.str();
}

//! Assemble the implicit solve with the given weights at x
template<class Assembler, class SolutionVector>
void assembleImplicitSolve(Assembler& assembler, const SolutionVector& x, const Weights& weights)
{
    using SolveParams = typename Assembler::SolveParams;
    assembler.setImplicitSolve(x, SolveParams{Dumux::Experimental::TimeLevel<double>(0.0), weights, nullptr});
    assembler.assembleJacobianAndResidual(x);
}

//! Analytic against numeric Jacobians of the implicit solves with the given weights
template<class TypeTag, class GridVariables>
bool checkImplicitSolves(const std::string& name, const Setup<TypeTag>& s,
                         std::shared_ptr<GridVariables> gridVariables,
                         const std::vector<Weights>& weightSets)
{
    using Analytic = Dumux::Experimental::MultiStageAssembler<TypeTag, Dumux::DiffMethod::analytic>;
    using Numeric = Dumux::Experimental::MultiStageAssembler<TypeTag, Dumux::DiffMethod::numeric>;
    const auto method = std::make_shared<Dumux::Experimental::MultiStage::Theta<double>>(0.5);
    Analytic analytic(s.problem, s.gridGeometry, gridVariables, method, s.xPrev);
    Numeric numeric(s.problem, s.gridGeometry, gridVariables, method, s.xPrev);
    analytic.setLinearSystem();
    numeric.setLinearSystem();

    bool passed = true;
    for (const auto& weights : weightSets)
    {
        assembleImplicitSolve(analytic, s.x, weights);
        assembleImplicitSolve(numeric, s.x, weights);
        passed &= check(name + " implicit solve (" + label(weights) + ")", analytic, numeric, 1e-8);
    }
    return passed;
}

template<class TypeTag>
bool run(const std::string& name, int cells)
{
    using GridVariables = Dumux::GetPropType<TypeTag, Dumux::Properties::GridVariables>;

    const Setup<TypeTag> s(cells);
    const auto& gridGeometry = s.gridGeometry;
    const auto& problem = s.problem;
    const auto& x = s.x;

    auto gridVariables = std::make_shared<GridVariables>(problem, gridGeometry);
    gridVariables->init(x);

    using Analytic = Dumux::Experimental::Assembler<TypeTag, Dumux::DiffMethod::analytic>;
    using Numeric = Dumux::Experimental::Assembler<TypeTag, Dumux::DiffMethod::numeric>;

    Analytic analytic(problem, gridGeometry, gridVariables);
    Numeric numeric(problem, gridGeometry, gridVariables);
    analytic.setLinearSystem();
    numeric.setLinearSystem();
    analytic.assembleJacobianAndResidual(x);
    numeric.assembleJacobianAndResidual(x);

    const auto jacobianError = compare(analytic.jacobian(), numeric.jacobian());

    auto residualDifference = analytic.residual();
    residualDifference -= numeric.residual();
    const auto residualError = residualDifference.infinity_norm()
                             / std::max(numeric.residual().infinity_norm(), 1e-30);

    // The bound on the Jacobian is a finite-difference bound, not a fudge. Sweeping the step
    // (pass it as argv[1]) traces the V-shape of central differences — pq3 hybrid, the sharpest
    // case, being
    //     eps  1e-4     1e-5     1e-6     1e-7     1e-8
    //     err  4.5e-9   4.2e-11  1.1e-10  1.2e-9   1.0e-8
    // truncation on the left, round-off on the right, minimum near 1e-11. A wrong analytic
    // derivative would floor at a constant instead: what converges here is the *numeric*
    // Jacobian, towards the analytic one. The residual is the same code in both and must agree
    // exactly.
    const bool passed = jacobianError < 1e-8 && residualError == 0.0;
    std::cout << name << ": " << gridGeometry->numDofs() << " dofs, "
              << "jacobian " << jacobianError << ", residual " << residualError
              << (passed ? "  PASS" : "  FAIL") << std::endl;
    return passed;
}

/*!
 * \brief The storage Jacobian, with the implicit Euler method and in implicit solves
 *
 * `addStorageJacobian` is the derivative of the storage itself; the implicit Euler assembler
 * divides it by the time step size, the multi-stage assembler weights it. The implicit solve of
 * the implicit Euler method, \f$ w_M = 1/\Delta t \f$ and \f$ w_R = 1 \f$, has the implicit
 * Euler Jacobian.
 */
template<class TypeTag>
bool runTransient(const std::string& name, int cells)
{
    using GridVariables = Dumux::GetPropType<TypeTag, Dumux::Properties::GridVariables>;

    const Setup<TypeTag> s(cells);
    auto gridVariables = std::make_shared<GridVariables>(s.problem, s.gridGeometry);
    gridVariables->init(s.xPrev);
    gridVariables->update(s.x);

    const double dt = 0.37;
    const auto timeLoop = std::make_shared<Dumux::TimeLoop<double>>(0.0, dt, 1.0, false);

    using Analytic = Dumux::Experimental::Assembler<TypeTag, Dumux::DiffMethod::analytic>;
    using Numeric = Dumux::Experimental::Assembler<TypeTag, Dumux::DiffMethod::numeric>;
    Analytic analytic(s.problem, s.gridGeometry, gridVariables, timeLoop, s.xPrev);
    Numeric numeric(s.problem, s.gridGeometry, gridVariables, timeLoop, s.xPrev);
    analytic.setLinearSystem();
    numeric.setLinearSystem();
    analytic.assembleJacobianAndResidual(s.x);
    numeric.assembleJacobianAndResidual(s.x);
    bool passed = check(name + " implicit Euler", analytic, numeric, 1e-8);

    // each operator alone (a zero weight skips the operator) and a combination
    passed &= checkImplicitSolves(name, s, gridVariables, {
        Weights{.storage = 3.7, .spatial = 0.6}, Weights{.storage = 2.0}, Weights{.spatial = 1.3}
    });

    using MultiStageAnalytic = Dumux::Experimental::MultiStageAssembler<TypeTag, Dumux::DiffMethod::analytic>;
    const auto method = std::make_shared<Dumux::Experimental::MultiStage::Theta<double>>(1.0);
    MultiStageAnalytic implicitSolve(s.problem, s.gridGeometry, gridVariables, method, s.xPrev);
    implicitSolve.setLinearSystem();
    assembleImplicitSolve(implicitSolve, s.x, Weights{.storage = 1.0/dt, .spatial = 1.0});
    const auto difference = compare(implicitSolve.jacobian(), analytic.jacobian());
    const bool equal = difference < 1e-14;
    std::cout << name << " implicit solve (w_M 1/dt, w_R 1) vs implicit Euler: jacobian " << difference
              << (equal ? "  PASS" : "  FAIL") << std::endl;

    return passed && equal;
}

//! The inertia Jacobian in implicit solves, for a problem that enables inertia
template<class TypeTag>
bool runInertia(const std::string& name, int cells)
{
    using GridVariables = Dumux::GetPropType<TypeTag, Dumux::Properties::GridVariables>;

    const Setup<TypeTag> s(cells);
    auto gridVariables = std::make_shared<GridVariables>(s.problem, s.gridGeometry);
    gridVariables->init(s.x);

    return checkImplicitSolves(name + " with inertia", s, gridVariables, {
        Weights{.inertia = 2.5, .storage = 0.7, .spatial = 1.1}, Weights{.inertia = 1.0}
    });
}

} // end anonymous namespace

int main(int argc, char** argv)
{
    Dumux::initialize(argc, argv);
    // runtime parameters, not defaults: `getParamFromGroup(group, key, fallback)` prefers its own
    // fallback over the default tree, so a default here would silently not apply
    Dumux::Parameters::init([argc, argv](Dune::ParameterTree& params){
        params["Assembly.NumericDifferenceMethod"] = "0";
        // overridable from the command line so the truncation claim below can be re-checked
        params["Assembly.NumericDifference.BaseEpsilon"] = argc > 1 ? argv[1] : "1e-6";
    });

    bool passed = true;
    passed &= run<Dumux::Properties::TTag::NonlinearDiffusionPQ1Bubble>("pq1bubble", 8);

    // the hybrid schemes add rows of Galerkin-tested local dofs, which have no sub-control volume
    passed &= run<Dumux::Properties::TTag::NonlinearDiffusionPQ1BubbleHybrid>("pq1bubble hybrid", 8);
    passed &= run<Dumux::Properties::TTag::NonlinearDiffusionPQ2Hybrid>("pq2 hybrid", 6);
    passed &= run<Dumux::Properties::TTag::NonlinearDiffusionPQ3Hybrid>("pq3 hybrid", 4);

    passed &= runTransient<Dumux::Properties::TTag::NonlinearDiffusionPQ1Bubble>("pq1bubble", 8);
    passed &= runTransient<Dumux::Properties::TTag::NonlinearDiffusionPQ1BubbleHybrid>("pq1bubble hybrid", 8);
    passed &= runTransient<Dumux::Properties::TTag::NonlinearDiffusionPQ2Hybrid>("pq2 hybrid", 6);
    passed &= runTransient<Dumux::Properties::TTag::NonlinearDiffusionPQ3Hybrid>("pq3 hybrid", 4);

    passed &= runInertia<Dumux::Properties::TTag::NonlinearDiffusionInertiaPQ1Bubble>("pq1bubble", 8);
    passed &= runInertia<Dumux::Properties::TTag::NonlinearDiffusionInertiaPQ2Hybrid>("pq2 hybrid", 6);

    std::cout << (passed ? "All tests passed" : "TEST FAILED") << std::endl;
    return passed ? 0 : 1;
}
