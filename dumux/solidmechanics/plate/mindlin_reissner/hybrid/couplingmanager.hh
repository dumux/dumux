// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \ingroup MindlinReissnerPlate
 * \brief Coupling manager of the three sub-problems of the hybrid Mindlin-Reissner plate
 */
#ifndef DUMUX_MINDLIN_REISSNER_PLATE_HYBRID_COUPLINGMANAGER_HH
#define DUMUX_MINDLIN_REISSNER_PLATE_HYBRID_COUPLINGMANAGER_HH

#include <deque>
#include <memory>
#include <tuple>
#include <type_traits>
#include <vector>

#include <dune/common/exceptions.hh>
#include <dune/common/indices.hh>

#include <dumux/common/properties.hh>
#include <dumux/common/indextraits.hh>
#include <dumux/parallel/parallel_for.hh>
#include <dumux/assembly/coloring.hh>
#include <dumux/multidomain/couplingmanager.hh>
#include <dumux/solidmechanics/plate/hybrid/elementinterpolant.hh>

namespace Dumux {

/*!
 * \ingroup MindlinReissnerPlate
 * \brief Coupling manager of the hybrid Mindlin-Reissner plate
 *
 * The sub-problems are the rotations (0), the shear curl potential (1) and the shear gradient
 * potential with the deflection (2), all on one grid. Every coupling is element-local: the
 * rotations see both potentials, the curl potential and the deflection see the rotations.
 */
template<class MDTraits>
class MindlinReissnerHybridCouplingManager
: public CouplingManager<MDTraits>
{
    using ParentType = CouplingManager<MDTraits>;
    using SolutionVector = typename MDTraits::SolutionVector;

    template<std::size_t id> using SubDomainTypeTag = typename MDTraits::template SubDomain<id>::TypeTag;
    template<std::size_t id> using Problem = GetPropType<SubDomainTypeTag<id>, Properties::Problem>;
    template<std::size_t id> using GridGeometry = GetPropType<SubDomainTypeTag<id>, Properties::GridGeometry>;
    template<std::size_t id> using PrimaryVariables = GetPropType<SubDomainTypeTag<id>, Properties::PrimaryVariables>;
    template<std::size_t id> using GridView = typename GridGeometry<id>::GridView;
    template<std::size_t id> using Element = typename GridView<id>::template Codim<0>::Entity;
    template<std::size_t id> using ElementSeed = typename GridView<id>::Grid::template Codim<0>::EntitySeed;
    template<std::size_t id> using GridIndex = typename IndexTraits<GridView<id>>::GridIndex;
    template<std::size_t id> using CouplingStencil = std::vector<GridIndex<id>>;
    template<std::size_t id> using Indices = typename GetPropType<SubDomainTypeTag<id>, Properties::ModelTraits>::Indices;

public:
    static constexpr auto rotationIdx = typename MDTraits::template SubDomain<0>::Index();
    static constexpr auto curlPotentialIdx = typename MDTraits::template SubDomain<1>::Index();
    static constexpr auto deflectionIdx = typename MDTraits::template SubDomain<2>::Index();

    using MultiDomainTraits = MDTraits;

    template<std::size_t id>
    using Interpolant = PlateElementInterpolant<GridGeometry<id>, PrimaryVariables<id>>;

    MindlinReissnerHybridCouplingManager(std::shared_ptr<GridGeometry<rotationIdx>> rotationGG,
                                         std::shared_ptr<GridGeometry<curlPotentialIdx>> curlPotentialGG,
                                         std::shared_ptr<GridGeometry<deflectionIdx>> deflectionGG)
    {
        const auto numElements = rotationGG->gridView().size(0);
        auto fill = [&](auto domainIdx, const auto& gridGeometry)
        {
            auto& stencils = std::get<domainIdx>(stencils_);
            stencils.assign(numElements, CouplingStencil<domainIdx>{});
            auto fvGeometry = localView(gridGeometry);
            for (const auto& element : elements(gridGeometry.gridView()))
            {
                fvGeometry.bindElement(element);
                const auto eIdx = gridGeometry.elementMapper().index(element);
                for (const auto& localDof : localDofs(fvGeometry))
                    stencils[eIdx].push_back(localDof.dofIndex());
            }
        };
        fill(rotationIdx, *rotationGG);
        fill(curlPotentialIdx, *curlPotentialGG);
        fill(deflectionIdx, *deflectionGG);
    }

    void init(std::shared_ptr<Problem<rotationIdx>> rotationProblem,
              std::shared_ptr<Problem<curlPotentialIdx>> curlPotentialProblem,
              std::shared_ptr<Problem<deflectionIdx>> deflectionProblem,
              const SolutionVector& curSol)
    {
        this->updateSolution(curSol);
        this->setSubProblems(std::make_tuple(rotationProblem, curlPotentialProblem, deflectionProblem));
    }

    template<std::size_t i, std::size_t j>
    const CouplingStencil<j>& couplingStencil(Dune::index_constant<i> domainI,
                                              const Element<i>& element,
                                              Dune::index_constant<j> domainJ) const
    {
        static_assert(i != j, "A domain cannot be coupled to itself!");
        if constexpr (isCoupled_(i, j))
        {
            const auto eIdx = this->problem(domainI).gridDiscretization().elementMapper().index(element);
            return std::get<j>(stencils_)[eIdx];
        }
        else
            return std::get<j>(emptyStencils_);
    }

    static constexpr int shearGradPotentialIdx()
    { return Indices<deflectionIdx>::shearGradPotentialIdx; }

    static constexpr int verticalDeformationIdx()
    { return Indices<deflectionIdx>::verticalDeformationIdx; }

    //! The field of a sub-problem on an element, from the current solution
    template<std::size_t j>
    Interpolant<j> interpolant(Dune::index_constant<j> domainJ, const Element<j>& element) const
    { return Interpolant<j>(this->problem(domainJ).gridDiscretization(), element, this->curSol(domainJ)); }

    template<std::size_t i>
    auto& curSol(Dune::index_constant<i> domainIdx)
    { return ParentType::curSol(domainIdx); }

    template<std::size_t i>
    const auto& curSol(Dune::index_constant<i> domainIdx) const
    { return ParentType::curSol(domainIdx); }

    //! Elements of one color share no degree of freedom of any sub-problem
    void computeColorsForAssembly()
    { elementSets_ = computeColoring(this->problem(rotationIdx).gridDiscretization()).sets; }

    template<std::size_t i, class AssembleElementFunc>
    void assembleMultithreaded(Dune::index_constant<i> domainId, AssembleElementFunc&& assembleElement) const
    {
        if (elementSets_.empty())
            DUNE_THROW(Dune::InvalidStateException,
                "Call computeColorsForAssembly before assembling in parallel!");

        const auto& grid = this->problem(domainId).gridDiscretization().gridView().grid();
        for (const auto& elements : elementSets_)
        {
            Dumux::parallelFor(elements.size(), [&](const std::size_t n)
            {
                const auto element = grid.entity(elements[n]);
                assembleElement(element);
            });
        }
    }

private:
    static constexpr bool isCoupled_(std::size_t i, std::size_t j)
    {
        const auto pair = [&](std::size_t a, std::size_t b)
        { return (i == a && j == b) || (i == b && j == a); };
        return pair(rotationIdx, curlPotentialIdx) || pair(rotationIdx, deflectionIdx);
    }

    std::deque<std::vector<ElementSeed<rotationIdx>>> elementSets_;

    std::tuple<std::vector<CouplingStencil<rotationIdx>>,
               std::vector<CouplingStencil<curlPotentialIdx>>,
               std::vector<CouplingStencil<deflectionIdx>>> stencils_;

    std::tuple<CouplingStencil<rotationIdx>,
               CouplingStencil<curlPotentialIdx>,
               CouplingStencil<deflectionIdx>> emptyStencils_;
};

template<class MDTraits>
struct CouplingManagerSupportsMultithreadedAssembly<MindlinReissnerHybridCouplingManager<MDTraits>>
: public std::true_type {};

} // end namespace Dumux

#endif
