// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \ingroup InputOutput
 * \brief Higher-order (Lagrange) output for control-volume finite element schemes
 *
 * The output of the CVFE schemes on the grid vertices and elements misses the degrees of
 * freedom on edges and faces (PQ2, PQ3) and cannot represent the higher-order solution.
 * With the GridFormat library, the solution can instead be written on a VTK Lagrange grid
 * of the polynomial order of the scheme:
 *
 * \code
 *   IO::writeHigherOrderSolution(gridGeometry, x, "velocity", "output");
 * \endcode
 */
#ifndef DUMUX_IO_CVFEHIGHERORDEROUTPUT_HH
#define DUMUX_IO_CVFEHIGHERORDEROUTPUT_HH

#include <config.h>

#include <string>
#include <type_traits>

#include <dumux/discretization/method.hh>

#if DUMUX_HAVE_GRIDFORMAT
#include <dumux/io/gridwriter.hh>
#include <dumux/io/cvfegridfunction.hh>
#endif

namespace Dumux::IO {

#ifndef DOXYGEN
namespace Detail {

template<class DM>
constexpr int cvfeOutputOrder()
{
    if constexpr (std::is_same_v<DM, DiscretizationMethods::PQ3>)
        return 3;
    // order 2 shows the vertex and edge values of the bubble-enriched solution
    else if constexpr (std::is_same_v<DM, DiscretizationMethods::PQ2>
                       || std::is_same_v<DM, DiscretizationMethods::PQ1Bubble>)
        return 2;
    else
        return 1;
}

} // end namespace Detail
#endif // DOXYGEN

/*!
 * \ingroup InputOutput
 * \brief The order of the Lagrange grid on which the solution of the CVFE scheme DM is written
 * \tparam DM the discretization method
 */
template<class DM>
inline constexpr int cvfeOutputOrder = Detail::cvfeOutputOrder<DM>();

/*!
 * \ingroup InputOutput
 * \brief Whether the degrees of freedom of the CVFE scheme DM coincide with the nodes of the
 *        Lagrange grid of order cvfeOutputOrder<DM>
 * \note In this case, dof-indexed data (e.g. the solution or volume variables) is written without
 *       interpolation, and the written data can be read back with loadSolution. The dof mapper
 *       layouts of these schemes match the layout of the Lagrange grid (see CVFELagrangeGrid).
 * \tparam DM the discretization method
 */
template<class DM>
inline constexpr bool cvfeDofsAreLagrangeNodes
    = std::is_same_v<DM, DiscretizationMethods::Box>
      || std::is_same_v<DM, DiscretizationMethods::PQ2>
      || std::is_same_v<DM, DiscretizationMethods::PQ3>;

#if DUMUX_HAVE_GRIDFORMAT

/*!
 * \ingroup InputOutput
 * \brief The grid writer type writing on the Lagrange grid matching the CVFE scheme of the grid geometry
 * \tparam GridGeometry the grid geometry of the CVFE scheme
 */
template<class GridGeometry>
using CVFEHigherOrderGridWriter = GridWriter<
    typename GridGeometry::GridView,
    cvfeOutputOrder<typename GridGeometry::DiscretizationMethod>
>;

/*!
 * \ingroup InputOutput
 * \brief Write the solution of a CVFE scheme to a VTK file on the Lagrange grid of matching order
 * \tparam GridGeometry the grid geometry of the CVFE scheme
 * \tparam SolutionVector the dof-indexed solution vector type
 * \param gridGeometry the grid geometry of the CVFE scheme
 * \param x the dof-indexed solution vector
 * \param fieldName the name of the point field
 * \param fileName the file name (without extension)
 *
 * The values at the nodes of the Lagrange grid are taken from the solution vector for PQ2 and PQ3.
 * For all other schemes the solution is evaluated at the nodes, which interpolates the bubble
 * function (PQ1Bubble) and the discontinuous nonconforming solution (PQ1Nonconforming / FCDiamond).
 */
template<class GridGeometry, class SolutionVector>
void writeHigherOrderSolution(const GridGeometry& gridGeometry,
                              const SolutionVector& x,
                              const std::string& fieldName,
                              const std::string& fileName)
{
    using DM = typename GridGeometry::DiscretizationMethod;
    static_assert(DiscretizationMethods::isCVFE<DM>, "Higher-order output is only available for CVFE schemes");

    static constexpr int order = cvfeOutputOrder<DM>;
    GridWriter writer{Format::vtu, gridGeometry.gridView(), IO::order<order>};
    if constexpr (order > 1 && cvfeDofsAreLagrangeNodes<DM>)
        writer.setPointField(fieldName, x);
    else
        writer.setPointField(fieldName, cvfeGridFunction(gridGeometry, x));
    writer.write(fileName);
}

#endif // DUMUX_HAVE_GRIDFORMAT

} // end namespace Dumux::IO

#endif
