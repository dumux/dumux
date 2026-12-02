// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//

/*!
 * \file
 * \ingroup Parallel
 * \brief Parallel for loop (multithreading)
 */

#ifndef DUMUX_PARALLEL_PARALLEL_FOR_HH
#define DUMUX_PARALLEL_PARALLEL_FOR_HH

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <exception>
#include <utility>

#include <dumux/parallel/multithreading.hh>

#if DUMUX_HAVE_CPP_PARALLEL_ALGORITHMS
#include <execution>
#include <thread>
#include <dune/common/rangeutilities.hh>
#endif

#if HAVE_TBB
#include <tbb/parallel_for.h>
#endif

#if DUMUX_HAVE_KOKKOS
#include <Kokkos_Core.hpp>
#endif

#if DUMUX_HAVE_OPENMP
#include <omp.h>
#endif

// contents of the detail namespace might change
// any time without prior notice (do not use directly)
#ifndef DOXYGEN // hide from doxygen
namespace Dumux::Detail {

// This should be specialized for different ExecutionBackends
template<class FunctorType, class ExecutionBackend>
class ParallelFor;

// Exceptions must not leave an OpenMP parallel region or an element access function
// of a parallel algorithm (std::terminate is called). The backends below split the tasks
// into one contiguous block per thread and run each block as a plain loop inside one try
// block, which keeps the loop as optimizable (e.g. vectorizable) as without the try block.
// A block stops at its first exception; the first exception of all blocks is rethrown
// after the parallel region.
class ParallelForExceptions
{
public:
    void storeCurrent() noexcept
    {
        if (!failed_.exchange(true))
            exception_ = std::current_exception();
    }

    void rethrowIfAny() const
    {
        if (exception_)
            std::rethrow_exception(exception_);
    }

private:
    std::atomic<bool> failed_ = false;
    std::exception_ptr exception_;
};

inline std::size_t parallelForNumBlocks(const std::size_t count, const std::size_t numThreads)
{ return std::min(count, std::max<std::size_t>(numThreads, 1)); }

inline std::pair<std::size_t, std::size_t>
parallelForBlock(const std::size_t count, const std::size_t block, const std::size_t numBlocks)
{ return {count*block/numBlocks, count*(block + 1)/numBlocks}; }

#if DUMUX_HAVE_CPP_PARALLEL_ALGORITHMS
// std::thread::hardware_concurrency may query the operating system on every call
inline std::size_t hardwareConcurrency()
{
    static const std::size_t numThreads = std::thread::hardware_concurrency();
    return numThreads;
}
#endif


// Serial backend implementation
template<class FunctorType>
class ParallelFor<FunctorType, Multithreading::ExecutionBackends::Serial>
{
public:
    ParallelFor(const std::size_t count, const FunctorType& functor)
    : functor_(functor), count_(count) {}

    void execute() const
    {
        for (std::size_t i = 0; i < count_; ++i)
            functor_(i);
    }

private:
    FunctorType functor_;
    std::size_t count_;
};

#if DUMUX_HAVE_CPP_PARALLEL_ALGORITHMS
// C++ parallel algorithms backend implementation
template<class FunctorType>
class ParallelFor<FunctorType, Multithreading::ExecutionBackends::Cpp>
{
public:
    ParallelFor(const std::size_t count, const FunctorType& functor)
    : functor_(functor), count_(count) {}

    void execute() const
    {
        ParallelForExceptions exceptions;
        const std::size_t numBlocks = parallelForNumBlocks(count_, hardwareConcurrency());
        const Dune::IntegralRange<std::size_t> blocks(numBlocks);
        std::for_each(std::execution::par_unseq, blocks.begin(), blocks.end(), [&](const std::size_t block)
        {
            const auto [begin, end] = parallelForBlock(count_, block, numBlocks);
            try
            {
                for (std::size_t i = begin; i < end; ++i)
                    functor_(i);
            }
            catch (...)
            {
                exceptions.storeCurrent();
            }
        });
        exceptions.rethrowIfAny();
    }

private:
    FunctorType functor_;
    std::size_t count_;
};
#endif


#if HAVE_TBB
// TBB backend implementation
template<class FunctorType>
class ParallelFor<FunctorType, Multithreading::ExecutionBackends::TBB>
{
public:
    ParallelFor(const std::size_t count, const FunctorType& functor)
    : functor_(functor), count_(count) {}

    void execute() const
    {
        tbb::parallel_for(std::size_t{0}, count_, [&](const std::size_t i){ functor_(i); });
    }

private:
    FunctorType functor_;
    std::size_t count_;
};
#endif // HAVE_TBB

#if DUMUX_HAVE_KOKKOS
// Kokkos backend implementation
template<class FunctorType>
class ParallelFor<FunctorType, Multithreading::ExecutionBackends::Kokkos>
{
public:
    ParallelFor(const std::size_t count, const FunctorType& functor)
    : functor_(functor), count_(count) {}

    void execute() const
    {
        ParallelForExceptions exceptions;
        const std::size_t numBlocks = parallelForNumBlocks(count_, Kokkos::DefaultExecutionSpace().concurrency());
        Kokkos::parallel_for(numBlocks, [&](const std::size_t block)
        {
            const auto [begin, end] = parallelForBlock(count_, block, numBlocks);
            try
            {
                for (std::size_t i = begin; i < end; ++i)
                    functor_(i);
            }
            catch (...)
            {
                exceptions.storeCurrent();
            }
        });
        Kokkos::fence();
        exceptions.rethrowIfAny();
    }

private:
    FunctorType functor_;
    std::size_t count_;
};
#endif // DUMUX_HAVE_KOKKOS


#if DUMUX_HAVE_OPENMP
// OpenMP backend implementation
template<class FunctorType>
class ParallelFor<FunctorType, Multithreading::ExecutionBackends::OpenMP>
{
public:
    ParallelFor(const std::size_t count, const FunctorType& functor)
    : functor_(functor), count_(count) {}

    void execute() const
    {
        ParallelForExceptions exceptions;
        #pragma omp parallel
        {
            const auto [begin, end] = parallelForBlock(count_, omp_get_thread_num(), omp_get_num_threads());
            try
            {
                for (std::size_t i = begin; i < end; ++i)
                    functor_(i);
            }
            catch (...)
            {
                exceptions.storeCurrent();
            }
        }
        exceptions.rethrowIfAny();
    }

private:
    FunctorType functor_;
    std::size_t count_;
};
#endif // DUMUX_HAVE_OPENMP


} // end namespace Detail
#endif // DOXYGEN


namespace Dumux {

/*!
 * \ingroup Parallel
 * \brief A parallel for loop (multithreading)
 * \param count the number of work tasks to perform
 * \param functor functor executed for each task (get task number as argument)
 */
template<class FunctorType>
inline void parallelFor(const std::size_t count, const FunctorType& functor)
{
    using ExecutionBackend = Detail::Multithreading::ExecutionBackend;
    Detail::ParallelFor<FunctorType, ExecutionBackend> action(count, functor);
    action.execute();
}

} // end namespace Dumux

#endif
