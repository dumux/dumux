// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \ingroup EmbeddedCoupling
 * \brief Kernel coupling manager for root-soil interaction
 */
#ifndef DUMUX_MULTIDOMAIN_EMBEDDED_COUPLINGMANAGER_1D3D_ROOTSOIL_HH
#define DUMUX_MULTIDOMAIN_EMBEDDED_COUPLINGMANAGER_1D3D_ROOTSOIL_HH

#include <cstddef>
#include <limits>
#include <memory>
#include <span>
#include <utility>

#include <dumux/common/properties.hh>
#include <dumux/multidomain/embedded/couplingmanager1d3d_kernel.hh>
#include <dumux/multidomain/embedded/rootsoilreconstruction.hh>

namespace Dumux {

/*!
 * \ingroup EmbeddedCoupling
 * \brief Kernel coupling manager for root-soil interaction
 *        as described in Koch, Wu, Schneider (2022), https://doi.org/10.1016/j.jcp.2021.110823
 * \tparam MDTraits the multidomain traits
 * \tparam Reconstruction the reconstruction of the soil pressure at the root-soil interface
 *
 * Adds the radial conductivity of the root segment of each point source and the interface reconstruction,
 * which both subproblems use to compute the exchange, to the kernel coupling manager, also on distributed grids.
 * The spatial parameters of the root domain have to provide the radial conductivity `Kr(eIdx)`.
 */
template<class MDTraits, class Reconstruction = RootSoilReconstruction<typename MDTraits::Scalar>>
class Embedded1d3dRootSoilCouplingManager
: public Embedded1d3dCouplingManager<MDTraits, Embedded1d3dCouplingMode::Kernel>
{
    using ParentType = Embedded1d3dCouplingManager<MDTraits, Embedded1d3dCouplingMode::Kernel>;
    using Scalar = typename MDTraits::Scalar;
    using SolutionVector = typename MDTraits::SolutionVector;

    template<std::size_t id> using SubDomainTypeTag = typename MDTraits::template SubDomain<id>::TypeTag;
    template<std::size_t id> using Problem = GetPropType<SubDomainTypeTag<id>, Properties::Problem>;

    static constexpr std::size_t invalidIndex_ = std::numeric_limits<std::size_t>::max();

public:
    static constexpr auto bulkIdx = typename MDTraits::template SubDomain<0>::Index();
    static constexpr auto lowDimIdx = typename MDTraits::template SubDomain<1>::Index();

    using ParentType::ParentType;

    void init(std::shared_ptr<Problem<bulkIdx>> bulkProblem,
              std::shared_ptr<Problem<lowDimIdx>> lowDimProblem,
              std::shared_ptr<const Reconstruction> reconstruction,
              const SolutionVector& curSol)
    {
        reconstruction_ = std::move(reconstruction);
        if (krValue_ == invalidIndex_)
            krValue_ = this->addLowDimElementValues(1, [this](std::size_t eIdx, std::span<Scalar> values)
            { values[0] = this->problem(lowDimIdx).spatialParams().Kr(eIdx); });

        ParentType::init(bulkProblem, lowDimProblem, curSol);
    }

    //! The radial conductivity of the root segment of the point source id
    Scalar Kr(std::size_t id) const
    {
        if (this->isDistributed())
            return this->lowDimElementValue(id, krValue_);

        return this->problem(lowDimIdx).spatialParams().Kr(this->pointSourceData(id).lowDimElementIdx());
    }

    const Reconstruction& reconstruction() const
    { return *reconstruction_; }

private:
    std::shared_ptr<const Reconstruction> reconstruction_;
    std::size_t krValue_ = invalidIndex_;
};

} // end namespace Dumux

#endif
