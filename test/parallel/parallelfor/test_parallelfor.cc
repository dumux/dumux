//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
#include <config.h>

#include <algorithm>
#include <cstddef>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include <dune/common/exceptions.hh>

#include <dumux/common/initialize.hh>
#include <dumux/common/exceptions.hh>
#include <dumux/parallel/parallel_for.hh>

int main(int argc, char* argv[])
{
    using namespace Dumux;
    initialize(argc, argv);

    constexpr std::size_t numTasks = 10000;

    std::vector<int> numCalls(numTasks, 0);
    parallelFor(numTasks, [&](const std::size_t i){ ++numCalls[i]; });
    if (!std::ranges::all_of(numCalls, [](int n){ return n == 1; }))
        DUNE_THROW(Dune::Exception, "Not every task was executed exactly once");

    // the assembler relies on catching a NumericalProblem thrown in a task
    bool caught = false;
    try {
        parallelFor(numTasks, [](const std::size_t i){
            if (i == numTasks/3)
                DUNE_THROW(NumericalProblem, "failed task " << i);
        });
    }
    catch (const NumericalProblem& e)
    {
        caught = true;
        if (std::string(e.what()).find("failed task " + std::to_string(numTasks/3)) == std::string::npos)
            DUNE_THROW(Dune::Exception, "Wrong exception message: " << e.what());
    }
    if (!caught)
        DUNE_THROW(Dune::Exception, "Exception thrown in a task did not reach the caller");

    int numCaught = 0;
    for (int run = 0; run < 10; ++run)
    {
        try {
            parallelFor(numTasks, [](const std::size_t i){
                if (i % 7 == 0)
                    throw std::runtime_error("failed task");
            });
        }
        catch (const std::runtime_error&) { ++numCaught; }
    }
    if (numCaught != 10)
        DUNE_THROW(Dune::Exception, "Expected 10 caught exceptions, got " << numCaught);

    std::ranges::fill(numCalls, 0);
    parallelFor(numTasks, [&](const std::size_t i){ ++numCalls[i]; });
    if (!std::ranges::all_of(numCalls, [](int n){ return n == 1; }))
        DUNE_THROW(Dune::Exception, "Not every task was executed exactly once after a failed loop");

    std::cout << "test_parallelfor passed" << std::endl;
    return 0;
}
