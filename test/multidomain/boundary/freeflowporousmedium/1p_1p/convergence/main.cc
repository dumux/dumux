// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \brief A convergence test for the coupled FreeFlow/Darcy problem (1p).
 */

#include <config.h>

#include <iostream>
#include <string>
#include <utility>
#include <vector>

#include <dune/common/parallel/mpihelper.hh>
#include <dune/geometry/quadraturerules.hh>
#include <dune/common/timer.hh>

#include <dumux/common/initialize.hh>
#include <dumux/common/properties.hh>
#include <dumux/common/parameters.hh>
#include <dumux/common/dumuxmessage.hh>
#include <dumux/common/partial.hh>
#include <dumux/linear/istlsolvers.hh>
#include <dumux/linear/linearsolvertraits.hh>
#include <dumux/linear/linearalgebratraits.hh>
#include <dumux/assembly/fvassembler.hh>
#include <dumux/discretization/elementsolution.hh>
#include <dumux/discretization/evalsolution.hh>
#include <dumux/discretization/extrusion.hh>
#include <dumux/discretization/method.hh>
#include <dumux/io/format.hh>
#include <dumux/io/vtkoutputmodule.hh>
#include <dumux/io/grid/gridmanager_yasp.hh>
#include <dumux/io/grid/gridmanager_alu.hh>

#include <dumux/multidomain/assembler.hh>
#include <dumux/multidomain/newtonsolver.hh>
#include <dumux/freeflow/navierstokes/momentum/velocityoutput.hh>
#include <dumux/common/concepts/variables_.hh>
#include <dumux/common/typetraits/problem.hh>
#include <dumux/common/typetraits/griddiscretization.hh>

#include <test/freeflow/navierstokes/analyticalsolutionvectors.hh>
#include <test/freeflow/navierstokes/errors.hh>
#include <test/testing/convergencetest.hh>

#include "testcase.hh"
#include "properties.hh"

/*!
* \brief Creates analytical solution vector for output
* Returns a tuple of the analytical solution for the pressure and velocity at cell centers
* \param problem the problem for which to evaluate the analytical solution
*/
template<class Scalar, class Problem>
auto createDarcyAnalyticalSolution(const Problem& problem)
{
    const auto& gridDiscretization = Dumux::gridDiscretization(problem);
    using GridView = typename std::decay_t<decltype(gridDiscretization)>::GridView;

    static constexpr auto dim = GridView::dimension;
    static constexpr auto dimWorld = GridView::dimensionworld;

    using VelocityVector = Dune::FieldVector<Scalar, dimWorld>;

    std::vector<Scalar> analyticalPressure;
    std::vector<VelocityVector> analyticalVelocity;

    analyticalPressure.resize(gridDiscretization.numDofs());
    analyticalVelocity.resize(gridDiscretization.numDofs());

    for (const auto& element : elements(gridDiscretization.gridView()))
    {
        auto fvGeometry = localView(gridDiscretization);
        fvGeometry.bindElement(element);
        for (const auto& localDof : localDofs(fvGeometry))
        {
            const auto dofIdx = localDof.dofIndex();
            const auto dofPosition = ipData(fvGeometry, localDof).global();
            const auto analyticalSolutionAtDof = problem.fullAnalyticalSolution(dofPosition);
            analyticalPressure[dofIdx] = analyticalSolutionAtDof[dim];

            for (int dirIdx = 0; dirIdx < dim; ++dirIdx)
                analyticalVelocity[dofIdx][dirIdx] = analyticalSolutionAtDof[dirIdx];
        }
    }

    return std::make_tuple(analyticalPressure, analyticalVelocity);
}

template<class GridDiscretization, class SolutionVector, class ExactSolution>
double computeL2DofError(const GridDiscretization& gridDiscretization, const SolutionVector& x, ExactSolution&& exactSolution)
{
    double l2error = 0.0;
    for (const auto& element : elements(gridDiscretization.gridView()))
    {
        auto fvGeometry = localView(gridDiscretization);
        fvGeometry.bindElement(element);

        for (auto&& scv : scvs(fvGeometry))
        {
            if constexpr (requires { scv.isOverlapping(); })
            {
                // We skip the overlapping SCVs, and only consider scvs that form a domain partition
                if (scv.isOverlapping())
                    continue;
            }

            const auto dofIdx = scv.dofIndex();
            const auto delta = x[dofIdx] - exactSolution(scv.dofPosition());
            l2error += scv.volume() * (delta * delta);
        }
    }
    using std::sqrt;
    return sqrt(l2error);
}

//! The order of the quadrature rules for the errors, high enough for the squared errors of the PQ3 spaces
constexpr int errorQuadratureOrder = 12;

/*!
 * \brief Calculation of the L2 error
 */
template<class GridDiscretization, class SolutionVector, class ExactSolution>
double computeL2Error(const GridDiscretization& gridDiscretization, const SolutionVector& x, ExactSolution&& exactSolution,
                      int order = errorQuadratureOrder)
{
    using namespace Dumux;
    using Extrusion = Extrusion_t<GridDiscretization>;

    double l2error = 0.0;
    for (const auto& element : elements(gridDiscretization.gridView()))
    {
        const auto geometry = element.geometry();
        const auto elemSol = elementSolution(element, x, gridDiscretization);
        for (const auto& qp : Dune::QuadratureRules<double, GridDiscretization::GridView::dimension>::rule(geometry.type(), order))
        {
            const auto& localPos = qp.position();
            const auto numericalSolution = evalSolutionAtLocalPos(element, geometry, gridDiscretization, elemSol, localPos);
            const auto delta = numericalSolution - exactSolution(geometry.global(localPos));
            l2error += (delta*delta) * qp.weight() * Extrusion::integrationElement(geometry, localPos);
        }
    }

    using std::sqrt;
    return sqrt(l2error);
}

//! The vtk writer takes a field per vertex or per element, so it cannot write the dofs of other schemes
template<class GridDiscretization>
bool hasVertexOrElementDofs(const GridDiscretization& gridDiscretization)
{
    const auto& gridView = gridDiscretization.gridView();
    const auto numDofs = gridDiscretization.numDofs();
    return numDofs == gridView.size(GridDiscretization::GridView::dimension) || numDofs == gridView.size(0);
}

using ConvergenceTestErrors = std::vector<std::pair<std::string, double>>;

template<class MassP, class MomP, class SolutionVector>
ConvergenceTestErrors printFreeFlowL2Error(std::shared_ptr<MomP> momentumProblem,
                                           std::shared_ptr<MassP> massProblem,
                                           const SolutionVector& sol)
{
    using namespace Dumux;

    NavierStokesTest::Errors errors(momentumProblem, massProblem, sol);
    const int numCellCenterDofs = Dumux::gridDiscretization(*massProblem).numDofs();
    const int numFaceDofs = Dumux::gridDiscretization(*momentumProblem).numDofs();
    const auto absL2 = errors.l2Absolute();
    const auto relL2 = errors.l2Relative();

    std::cout << Fmt::format("** L2 dof error (abs/rel) for {} cc dofs and {} face dofs (total: {}): ",
                             numCellCenterDofs, numFaceDofs, numCellCenterDofs + numFaceDofs)
              << Fmt::format("L2dof(p) = {:.8e} / {:.8e}", absL2[0], relL2[0])
              << Fmt::format(", L2dof(vx) = {:.8e} / {:.8e}", absL2[1], relL2[1])
              << Fmt::format(", L2dof(vy) = {:.8e} / {:.8e}", absL2[2], relL2[2])
              << std::endl;

    return {{"L2dof(p_ff)", absL2[0]}, {"L2dof(v)", std::sqrt(absL2[1]*absL2[1] + absL2[2]*absL2[2])}};
}

template<class MomentumProblem, class MassProblem,
         class MomentumGridVariables, class MassGridVariables,
         class SolutionVector, class MomentumIdx, class MassIdx>
ConvergenceTestErrors printFreeFlowErrors(std::shared_ptr<MomentumProblem> momentumProblem,
                                          std::shared_ptr<MassProblem> massProblem,
                                          const MomentumGridVariables& momentumGridVariables,
                                          const MassGridVariables& massGridVariables,
                                          const SolutionVector& x,
                                          const MomentumIdx momentumIdx,
                                          const MassIdx massIdx)
{
    using MomentumGridGeometry = typename Dumux::ProblemTraits<MomentumProblem>::GridGeometry;
    using MassGridGeometry = typename Dumux::ProblemTraits<MassProblem>::GridGeometry;

    const auto& momentumGridDiscretization = Dumux::gridDiscretization(*momentumProblem);
    const auto& massGridDiscretization = Dumux::gridDiscretization(*massProblem);

    constexpr auto hasProblemAnalyticalSolutionGradient = []<class Problem, class GlobalCoordinate>()
    {
        return requires (const Problem& p, const GlobalCoordinate& globalPos)
        {
            p.gradAnalyticalSolution(globalPos);
        };
    };

    constexpr bool hasMomentumGradAnalyticalSolution
        = hasProblemAnalyticalSolutionGradient.template operator()<MomentumProblem, typename MomentumGridGeometry::GlobalCoordinate>();
    constexpr bool hasMassGradAnalyticalSolution
        = hasProblemAnalyticalSolutionGradient.template operator()<MassProblem, typename MassGridGeometry::GlobalCoordinate>();

    if constexpr (Dumux::DiscretizationMethods::isCVFE<typename MomentumGridGeometry::DiscretizationMethod>
                  && Dumux::DiscretizationMethods::isCVFE<typename MassGridGeometry::DiscretizationMethod>)
    {
        if constexpr (hasMomentumGradAnalyticalSolution && hasMassGradAnalyticalSolution)
        {
            const auto [totalVolumeMomentum, momentumErrors] = Dumux::NavierStokesTest::calculateL2AndH1Errors(*momentumProblem, momentumGridVariables, x[momentumIdx], errorQuadratureOrder);
            const auto [totalVolumeMass, massErrors] = Dumux::NavierStokesTest::calculateL2AndH1Errors(*massProblem, massGridVariables, x[massIdx], errorQuadratureOrder);

            const double massL2DofError = computeL2Error(
                massGridDiscretization, x[massIdx],
                [&](const auto& pos) { return massProblem->analyticalSolution(pos); }
            );
            const double momentumL2DofError = computeL2Error(
                momentumGridDiscretization, x[momentumIdx],
                [&](const auto& pos) { return momentumProblem->analyticalSolution(pos); }
            );

            std::cout << Dumux::Fmt::format("** CVFE free-flow errors: L2(p) = {:.8e}, H1(p) = {:.8e}, L2(v) = {:.8e}, H1(v) = {:.8e}, L2dof(p) = {:.8e}, L2dof(v) = {:.8e}",
                                            massErrors[0], massErrors[1], momentumErrors[0], momentumErrors[1],
                                            massL2DofError, momentumL2DofError)
                      << std::endl;

            return {{"L2(p_ff)", massErrors[0]}, {"H1(p_ff)", massErrors[1]}, {"L2(v)", momentumErrors[0]}, {"H1(v)", momentumErrors[1]},
                    {"L2dof(p_ff)", massL2DofError}, {"L2dof(v)", momentumL2DofError}};
        }
        else
        {
            const auto [totalVolumeMomentum, momentumL2Error] = Dumux::NavierStokesTest::calculateL2Error(*momentumProblem, momentumGridVariables, x[momentumIdx]);
            const auto [totalVolumeMass, massL2Error] = Dumux::NavierStokesTest::calculateL2Error(*massProblem, massGridVariables, x[massIdx]);

            const double massL2DofError = computeL2Error(
                massGridDiscretization, x[massIdx],
                [&](const auto& pos) { return massProblem->analyticalSolution(pos); }
            );
            const double momentumL2DofError = computeL2Error(
                momentumGridDiscretization, x[momentumIdx],
                [&](const auto& pos) { return momentumProblem->analyticalSolution(pos); }
            );

            std::cout << Dumux::Fmt::format("** CVFE free-flow errors: L2(p) = {:.8e}, L2(v) = {:.8e}, L2dof(p) = {:.8e}, L2dof(v) = {:.8e}",
                                            massL2Error, momentumL2Error, massL2DofError, momentumL2DofError)
                      << std::endl;

            return {{"L2(p_ff)", massL2Error}, {"L2(v)", momentumL2Error},
                    {"L2dof(p_ff)", massL2DofError}, {"L2dof(v)", momentumL2DofError}};
        }
    }
    else
        return printFreeFlowL2Error(momentumProblem, massProblem, Dumux::partial(x, momentumIdx, massIdx));
}

/*!
 * \brief Adds the Darcy velocity reconstruction to the output module.
 * \note The reconstruction is only implemented for variables defined per sub-control volume.
 */
template<class TypeTag, class VtkWriter, class GridVariables>
void addDarcyVelocityOutput(VtkWriter& vtkWriter, GridVariables& gridVariables)
{
    using namespace Dumux;

    if constexpr (Dumux::Concept::FVGridVariables<GridVariables>)
        vtkWriter.addVelocityOutput(std::make_shared<GetPropType<TypeTag, Properties::VelocityOutput>>(gridVariables));
}

/*!
 * \brief The Darcy velocity at the element centers of a porous medium with variables per local dof
 * \note The pressure gradient is discontinuous across the element faces, so the velocity is cell data.
 */
template<class TypeTag, class Problem, class GridVariables, class SolutionVector, class Velocity>
void computeDarcyElementVelocity(const Problem& problem,
                                 const GridVariables& gridVariables,
                                 const SolutionVector& x,
                                 std::vector<Velocity>& velocity)
{
    using namespace Dumux;
    using AdvectionType = GetPropType<TypeTag, Properties::AdvectionType>;
    using InterpolationPointData = typename Concept::GridVariablesCache_t<GridVariables>::InterpolationPointData;

    const auto& gridDiscretization = Dumux::gridDiscretization(problem);
    velocity.resize(gridDiscretization.gridView().size(0));
    auto elemDisc = localView(gridDiscretization);
    auto elemVars = localView(gridVariables.curGridVars());
    for (const auto& element : elements(gridDiscretization.gridView()))
    {
        elemDisc.bind(element);
        elemVars.bind(element, elemDisc, x);
        const auto ip = ipData(elemDisc, element.geometry().center());
        InterpolationPointData ipCache;
        ipCache.update(problem, element, elemDisc, elemVars, ip);
        velocity[gridDiscretization.elementMapper().index(element)] = AdvectionType::fluxTerm(
            problem, element, elemDisc, elemVars, /*phaseIdx*/0, ip, ipCache,
            [](const auto& vars) { auto mobility = vars.permeability(); mobility /= vars.viscosity(0); return mobility; }
        );
    }
}

template<class Problem, class GridVariables, class SolutionVector>
ConvergenceTestErrors printDarcyL2Error(std::shared_ptr<Problem> problem,
                                        const GridVariables& gridVariables,
                                        const SolutionVector& x)
{
    using namespace Dumux;
    using GridDiscretization = Dumux::GridDiscretization_t<GridVariables>;

    if constexpr (Dumux::DiscretizationMethods::isCVFE<typename GridDiscretization::DiscretizationMethod>)
    {
        const auto [totalVolume, cvfeErrors] = NavierStokesTest::calculateL2AndH1Errors(*problem, gridVariables, x, errorQuadratureOrder);
        const double cvfeL2Error = cvfeErrors[0];
        const double l2dofError = computeL2Error(
            Dumux::gridDiscretization(*problem), x,
            [&](const auto& pos) { return problem->fullAnalyticalSolution(pos)[2/*pressureIdx*/]; }
        );

        const auto numDofs = Dumux::gridDiscretization(*problem).numDofs();
        std::cout << Fmt::format("** L2 error (abs) for {} dofs ", numDofs)
                    << Fmt::format("L2 error = {:.8e}", cvfeL2Error)
                    << Fmt::format(", L2dof error = {:.8e}", l2dofError)
                    << std::endl;

        return {{"L2(p_pm)", cvfeL2Error}, {"H1(p_pm)", cvfeErrors[1]}, {"L2dof(p_pm)", l2dofError}};
    }
    else
    {
        const double l2error = computeL2DofError(
            Dumux::gridDiscretization(*problem), x,
            [&](const auto& pos) { return problem->fullAnalyticalSolution(pos)[2/*pressureIdx*/]; }
        );

        const auto numDofs = Dumux::gridDiscretization(*problem).numDofs();
        std::cout << Fmt::format("** L2 dof error (abs) for {} dofs ", numDofs)
                    << Fmt::format("L2dof error = {:.8e}", l2error)
                    << std::endl;

        return {{"L2dof(p_pm)", l2error}};
    }
}

int main(int argc, char** argv)
{
    using namespace Dumux;

    // maybe initialize MPI and/or multithreading backend
    Dumux::initialize(argc, argv);
    const auto& mpiHelper = Dune::MPIHelper::instance();

    // print dumux start message
    if (mpiHelper.rank() == 0)
        DumuxMessage::print(/*firstCall=*/true);

    // parse command line arguments and input file
    Parameters::init(argc, argv);

    // Define the sub problem type tags
    using FreeFlowMomentumTypeTag = Properties::TTag::TYPETAG_FFMOMENTUM;
    using FreeFlowMassTypeTag = Properties::TTag::TYPETAG_FFMASS;
    using DarcyTypeTag = Properties::TTag::TYPETAG_PMMASS;

    // try to create a grid (from the given grid file or the input file)
    // for both sub-domains
    using DarcyGridManager = Dumux::GridManager<GetPropType<DarcyTypeTag, Properties::Grid>>;
    DarcyGridManager darcyGridManager;
    darcyGridManager.init("Darcy"); // pass parameter group

    using FreeFlowGridManager = Dumux::GridManager<GetPropType<FreeFlowMomentumTypeTag, Properties::Grid>>;
    FreeFlowGridManager freeFlowGridManager;
    freeFlowGridManager.init("FreeFlow"); // pass parameter group

    // we compute on the leaf grid view
    const auto& darcyGridView = darcyGridManager.grid().leafGridView();
    const auto& freeFlowGridView = freeFlowGridManager.grid().leafGridView();

    // create the finite volume grid geometry
    using FreeFlowMomentumGridGeometry = GetPropType<FreeFlowMomentumTypeTag, Properties::GridGeometry>;
    auto freeFlowMomentumGridGeometry = std::make_shared<FreeFlowMomentumGridGeometry>(freeFlowGridView);
    using FreeFlowMassGridGeometry = GetPropType<FreeFlowMassTypeTag, Properties::GridGeometry>;
    auto freeFlowMassGridGeometry = std::make_shared<FreeFlowMassGridGeometry>(freeFlowGridView);
    using DarcyFVGridGeometry = GetPropType<DarcyTypeTag, Properties::GridGeometry>;
    auto darcyGridGeometry = std::make_shared<DarcyFVGridGeometry>(darcyGridView);

    using Traits = MultiDomainTraits<FreeFlowMomentumTypeTag, FreeFlowMassTypeTag, DarcyTypeTag>;
    using CouplingManager = FreeFlowPorousMediumCouplingManager<Traits>;
    auto couplingManager = std::make_shared<CouplingManager>();

    // the indices
    constexpr auto freeFlowMomentumIndex = CouplingManager::freeFlowMomentumIndex;
    constexpr auto freeFlowMassIndex = CouplingManager::freeFlowMassIndex;
    constexpr auto porousMediumIndex = CouplingManager::porousMediumIndex;

    // the problem (initial and boundary conditions)
    const auto testCaseName = getParam<std::string>("Problem.TestCase");
    const auto testCase = [&]()
    {
        if (testCaseName == "ShiueExampleOne")
            return DarcyStokesTestCase::ShiueExampleOne;
        else if (testCaseName == "ShiueExampleTwo")
            return DarcyStokesTestCase::ShiueExampleTwo;
        else if (testCaseName == "Rybak")
            return DarcyStokesTestCase::Rybak;
        else if (testCaseName == "Schneider")
            return DarcyStokesTestCase::Schneider;
        else if (testCaseName == "BeaversJoseph")
            return DarcyStokesTestCase::BeaversJoseph;
        else
            DUNE_THROW(Dune::InvalidStateException, testCaseName + " is not a valid test case");
    }();

    // the problem (initial and boundary conditions)
    using FreeFlowMomentumProblem = GetPropType<FreeFlowMomentumTypeTag, Properties::Problem>;
    auto freeFlowMomentumProblem = std::make_shared<FreeFlowMomentumProblem>(freeFlowMomentumGridGeometry, couplingManager, testCase, testCaseName);
    using FreeFlowMassProblem = GetPropType<FreeFlowMassTypeTag, Properties::Problem>;
    auto freeFlowMassProblem = std::make_shared<FreeFlowMassProblem>(freeFlowMassGridGeometry, couplingManager, testCase, testCaseName);
    using DarcyProblem = GetPropType<DarcyTypeTag, Properties::Problem>;
    auto spatialParams = std::make_shared<typename DarcyProblem::SpatialParams>(darcyGridGeometry, testCase);
    auto darcyProblem = std::make_shared<DarcyProblem>(darcyGridGeometry, couplingManager, spatialParams, testCase, testCaseName);

    // the solution vector
    Traits::SolutionVector sol;
    sol[freeFlowMomentumIndex].resize(freeFlowMomentumGridGeometry->numDofs());
    sol[freeFlowMassIndex].resize(freeFlowMassGridGeometry->numDofs());
    sol[porousMediumIndex].resize(darcyGridGeometry->numDofs());

    // the grid variables
    using FreeFlowMomentumGridVariables = GetPropType<FreeFlowMomentumTypeTag, Properties::GridVariables>;
    auto freeFlowMomentumGridVariables = std::make_shared<FreeFlowMomentumGridVariables>(freeFlowMomentumProblem, freeFlowMomentumGridGeometry);
    using DarcyGridVariables = GetPropType<DarcyTypeTag, Properties::GridVariables>;
    using FreeFlowMassGridVariables = GetPropType<FreeFlowMassTypeTag, Properties::GridVariables>;
    auto freeFlowMassGridVariables = std::make_shared<FreeFlowMassGridVariables>(freeFlowMassProblem, freeFlowMassGridGeometry);
    using DarcyGridVariables = GetPropType<DarcyTypeTag, Properties::GridVariables>;
    auto darcyGridVariables = std::make_shared<DarcyGridVariables>(darcyProblem, darcyGridGeometry);

    couplingManager->init(freeFlowMomentumProblem, freeFlowMassProblem, darcyProblem,
                          std::make_tuple(freeFlowMomentumGridVariables, freeFlowMassGridVariables, darcyGridVariables),
                          sol);

    freeFlowMomentumGridVariables->init(sol[freeFlowMomentumIndex]);
    freeFlowMassGridVariables->init(sol[freeFlowMassIndex]);
    darcyGridVariables->init(sol[porousMediumIndex]);

    // initialize the vtk output module
    VtkOutputModule freeflowVtkWriter(*freeFlowMassGridVariables, sol[freeFlowMassIndex], freeFlowMassProblem->name());
    GetPropType<FreeFlowMassTypeTag, Properties::IOFields>::initOutputModule(freeflowVtkWriter); // Add model specific output fields
    freeflowVtkWriter.addVelocityOutput(std::make_shared<NavierStokesVelocityOutput<FreeFlowMassGridVariables>>());
    NavierStokesTest::AnalyticalSolutionVectors freeFlowAnalyticSol(freeFlowMomentumProblem, freeFlowMassProblem);
    if (hasVertexOrElementDofs(*freeFlowMassGridGeometry))
        freeflowVtkWriter.addField(freeFlowAnalyticSol.analyticalPressureSolution(), "pressureExact");
    freeflowVtkWriter.addField(freeFlowAnalyticSol.analyticalVelocitySolution(), "velocityExact");
    freeflowVtkWriter.write(0.0);

    const bool writeDarcyVtk = hasVertexOrElementDofs(*darcyGridGeometry);

    VtkOutputModule darcyVtkWriter(*darcyGridVariables, sol[porousMediumIndex],  darcyProblem->name());
    if (writeDarcyVtk)
        GetPropType<DarcyTypeTag, Properties::IOFields>::initOutputModule(darcyVtkWriter);
    addDarcyVelocityOutput<DarcyTypeTag>(darcyVtkWriter, *darcyGridVariables);
    std::vector<typename DarcyFVGridGeometry::GlobalCoordinate> darcyElementVelocity;
    if constexpr (!Concept::FVGridVariables<DarcyGridVariables>)
    {
        if (writeDarcyVtk)
        {
            computeDarcyElementVelocity<DarcyTypeTag>(*darcyProblem, *darcyGridVariables, sol[porousMediumIndex], darcyElementVelocity);
            darcyVtkWriter.addField(darcyElementVelocity, "velocity_liq (m/s)");
        }
    }
    const auto darcyAnalyticalSolution = createDarcyAnalyticalSolution<double>(*darcyProblem);
    if (writeDarcyVtk)
    {
        darcyVtkWriter.addField(std::get<0>(darcyAnalyticalSolution), "pressureExact");
        darcyVtkWriter.addField(std::get<1>(darcyAnalyticalSolution), "velocityExact");
        darcyVtkWriter.write(0.0);
    }

    // the assembler for a stationary problem
    using Assembler = Experimental::MultiDomainAssembler<Traits, CouplingManager, DiffMethod::numeric>;
    auto assembler = std::make_shared<Assembler>(std::make_tuple(freeFlowMomentumProblem, freeFlowMassProblem, darcyProblem),
                                                 std::make_tuple(freeFlowMomentumGridGeometry,
                                                                 freeFlowMassGridGeometry,
                                                                 darcyGridGeometry),
                                                 std::make_tuple(freeFlowMomentumGridVariables,
                                                                 freeFlowMassGridVariables,
                                                                 darcyGridVariables),
                                                 couplingManager);

    // the linear solver
    using LinearSolver = UMFPackIstlSolver<SeqLinearSolverTraits, LinearAlgebraTraitsFromAssembler<Assembler>>;
    auto linearSolver = std::make_shared<LinearSolver>();

    // the non-linear solver
    using NewtonSolver = MultiDomainNewtonSolver<Assembler, LinearSolver, CouplingManager>;
    NewtonSolver nonLinearSolver(assembler, linearSolver, couplingManager);

    const auto dofsVS = freeFlowMomentumGridGeometry->numDofs();
    const auto dofsPS = freeFlowMassGridGeometry->numDofs();
    const auto dofsPD = darcyGridGeometry->numDofs();
    std::cout << "Stokes velocity dofs: " << dofsVS << std::endl;
    std::cout << "Stokes pressure dofs: " << dofsPS << std::endl;
    std::cout << "Darcy pressure dofs: " << dofsPD << std::endl;
    std::cout << "Total number of dofs: " << dofsVS + dofsPS + dofsPD << std::endl;

    const auto setConstraints = [](auto& problem)
    {
        if constexpr (requires { problem->setConstraints(); })
            problem->setConstraints();
    };

    // set Dirichlet constraints
    setConstraints(freeFlowMomentumProblem);
    setConstraints(darcyProblem);

    // solve the non-linear system
    nonLinearSolver.solve(sol);

    // write vtk output
    freeflowVtkWriter.write(1.0);
    if (writeDarcyVtk)
    {
        if constexpr (!Concept::FVGridVariables<DarcyGridVariables>)
            computeDarcyElementVelocity<DarcyTypeTag>(*darcyProblem, *darcyGridVariables, sol[porousMediumIndex], darcyElementVelocity);
        darcyVtkWriter.write(1.0);
    }

    // print L2 errors
    auto errors = printFreeFlowErrors(freeFlowMomentumProblem,
                                      freeFlowMassProblem,
                                      *freeFlowMomentumGridVariables,
                                      *freeFlowMassGridVariables,
                                      sol,
                                      freeFlowMomentumIndex,
                                      freeFlowMassIndex);
    const auto darcyErrors = printDarcyL2Error(darcyProblem, *darcyGridVariables, sol[porousMediumIndex]);
    errors.insert(errors.end(), darcyErrors.begin(), darcyErrors.end());
    Test::writeConvergenceTestErrors(getParam<std::string>("Problem.Name"), Test::maxElementDiameter(freeFlowGridView), errors);

    ////////////////////////////////////////////////////////////
    // finalize, print dumux message to say goodbye
    ////////////////////////////////////////////////////////////

    // print dumux end message
    if (mpiHelper.rank() == 0)
    {
        Parameters::print();
        DumuxMessage::print(/*firstCall=*/false);
    }

    return 0;
}
