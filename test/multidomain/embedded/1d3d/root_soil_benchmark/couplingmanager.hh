// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \brief Coupling manager for 1d-3d mixed-dimension method with distributed sources
 */
#ifndef DUMUX_MULTIDOMAIN_EMBEDDED_COUPLINGMANAGER_1D3D_KERNEL_ROOTSOIL_HH
#define DUMUX_MULTIDOMAIN_EMBEDDED_COUPLINGMANAGER_1D3D_KERNEL_ROOTSOIL_HH

#include <limits>
#include <memory>
#include <span>

#include <dumux/common/properties.hh>
#include <dumux/multidomain/embedded/couplingmanager1d3d_kernel.hh>

namespace Dumux {

/*!
 * \brief Coupling manager for 1d-3d mixed-dimension method with distributed sources
 * \tparam MDTraits the multidomain traits
 * \tparam CouplingReconstruction the interface reconstruction operator
 *
 * Implements the coupling method described in Koch et al (2022), https://doi.org/10.1016/j.jcp.2021.110823:
 * the kernel coupling with the radial conductivity Kr of the root segments and a reconstruction of the
 * pressure at the root-soil interface, also on distributed grids.
 */
template<class MDTraits, class CouplingReconstruction>
class CouplingManagerRootSoilKernel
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

    using Reconstruction = CouplingReconstruction;

    using ParentType::ParentType;

    void init(std::shared_ptr<Problem<bulkIdx>> bulkProblem,
              std::shared_ptr<Problem<lowDimIdx>> lowDimProblem,
              std::shared_ptr<Reconstruction> reconstruction,
              const SolutionVector& curSol)
    {
        reconstruction_ = reconstruction;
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
    std::shared_ptr<Reconstruction> reconstruction_;
    std::size_t krValue_ = invalidIndex_;
};

} // end namespace Dumux

#endif
