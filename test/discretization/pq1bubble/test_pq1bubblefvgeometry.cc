// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \brief Test for finite volume element geometry, sub control volume, and sub
          control volume faces
 */
#include <config.h>

#include <cmath>
#include <cstddef>
#include <iostream>
#include <optional>
#include <utility>
#include <vector>

#include <dune/common/test/iteratortest.hh>
#include <dune/common/fvector.hh>
#include <dune/grid/utility/structuredgridfactory.hh>
#include <dune/grid/yaspgrid.hh>

#include <dumux/common/initialize.hh>
#include <dumux/discretization/pq1bubble/fvgridgeometry.hh>

#ifndef DOXYGEN
namespace Dumux::Detail {
template<class T>
class NoopFunctor {
public:
  NoopFunctor() {}
  void operator()(const T& t){}
};
} // end namespace Dumux::Detail
#endif

int main (int argc, char *argv[])
{
    using namespace Dumux;

    // maybe initialize MPI and/or multithreading backend
    initialize(argc, argv);

    std::cout << "Checking the FVGeometries, SCVs and SCV faces" << std::endl;

    using Grid = Dune::YaspGrid<3>;

    constexpr int dim = Grid::dimension;
    using Scalar = typename Grid::LeafGridView::ctype;

    using GridGeometry = PQ1BubbleFVGridGeometry<Scalar, typename Grid::LeafGridView, ENABLE_CACHING>;
    using FVElementGeometry = typename GridGeometry::LocalView;
    using SubControlVolume = typename FVElementGeometry::SubControlVolume;
    using SubControlVolumeFace = typename FVElementGeometry::SubControlVolumeFace;
    using GlobalPosition = typename SubControlVolume::Traits::GlobalPosition;

    // make a grid
    GlobalPosition lower(0.0);
    GlobalPosition upper(1.0);
    std::array<unsigned int, dim> els{{1, 1, 1}};
    std::shared_ptr<Grid> grid = Dune::StructuredGridFactory<Grid>::createCubeGrid(lower, upper, els);
    auto leafGridView = grid->leafGridView();

    GridGeometry gridGeometry(leafGridView);

    // iterate over elements. For every element get fv geometry and loop over scvs and scvfaces
    for (const auto& element : elements(leafGridView))
    {
        auto eIdx = gridGeometry.dofMapper().index(element);
        std::cout << std::endl << "Checking fvGeometry of element " << eIdx << std::endl;
        auto fvGeometry = localView(gridGeometry);

        // bind the local view to the element
        if (fvGeometry.isBound()) DUNE_THROW(Dune::Exception, "Local view should not be bound at this point");
        fvGeometry.bind(element);
        if (!fvGeometry.isBound()) DUNE_THROW(Dune::Exception, "Local view should be bound at this point");

        // make sure the bound element fits
        auto eIdxBound = gridGeometry.elementMapper().index(fvGeometry.element());
        if (eIdx != eIdxBound)
            DUNE_THROW(Dune::Exception, "Bound element index does not match");

        auto range = scvs(fvGeometry);
        Detail::NoopFunctor<SubControlVolume> op;
        if(0 != testForwardIterator(range.begin(), range.end(), op))
            DUNE_THROW(Dune::Exception, "Iterator does not fulfill the forward iterator concept");

        const Scalar elementVolume = element.geometry().volume();
        Scalar nonOverlappingVolume = 0.0;
        for (auto&& scv : scvs(fvGeometry))
        {
            std::cout << "-- scv " << scv.localDofIndex() << " center at: " << scv.center() << " , volume: " << scv.volume()
                      << " , isOverlapping: " << scv.isOverlapping()  << std::endl;

            if (!scv.isOverlapping()) // not implemented for overlapping scvs
            {
                const auto geo = fvGeometry.geometry(scv);
                if ((geo.center()-scv.center()).two_norm() > 1e-14)
                    DUNE_THROW(Dune::Exception, "Center of scv-geometry and scv do not match! " << geo.center() << ", " << scv.center());
                nonOverlappingVolume += scv.volume();
            }
            // the octahedron spanned by the face centers of a parallelepiped has a sixth of its volume
            else if (std::abs(scv.volume() - elementVolume/6.0) > 1e-14*elementVolume)
                DUNE_THROW(Dune::Exception, "Volume of the overlapping scv " << scv.volume()
                            << " is not a sixth of the element volume " << elementVolume);
        }

        if (std::abs(nonOverlappingVolume - elementVolume) > 1e-14*elementVolume)
            DUNE_THROW(Dune::Exception, "Non-overlapping scvs do not partition the element: volume "
                        << nonOverlappingVolume << " instead of " << elementVolume);

        auto range2 = scvfs(fvGeometry);
        Detail::NoopFunctor<SubControlVolumeFace> op2;
        if(0 != testForwardIterator(range2.begin(), range2.end(), op2))
            DUNE_THROW(Dune::Exception, "Iterator does not fulfill the forward iterator concept");

        std::size_t boundaryCount = 0;
        for (auto&& scvf : scvfs(fvGeometry))
        {
            const auto geo = fvGeometry.geometry(scvf);
            std::cout << "-- scvf " << scvf.index() << " ip at: " << scvf.ipGlobal() << " normal: " << scvf.unitOuterNormal()
                      << " area: " << scvf.area() << " isOverlapping: " << (scvf.isOverlapping() ? "true" : "false")
                      << " insideScvIdx: " << scvf.insideScvIdx()
                      << " geo type: " << geo.type()
                      << " geo corners: " << geo.corners();

            if ((geo.center()-scvf.center()).two_norm() > 1e-14)
                DUNE_THROW(Dune::Exception, "Center of scvf-geometry and scvf do not match! " << geo.center() << ", " << scvf.center());

            if(!scvf.boundary())
                std::cout << " outsideScvIdx: " << scvf.outsideScvIdx();
            if (scvf.boundary())
            {
                ++boundaryCount;
                std::cout << " (on boundary).";
            }

            // verify that boundary faces have no neighbor
            if (scvf.boundary() && scvf.numOutsideScvs() != 0)
                DUNE_THROW(Dune::Exception, "Boundary face states that it has a neighbor");

            // verify that non-boundary faces have a single neighbor
            if (!scvf.boundary() && scvf.numOutsideScvs() != 1)
                DUNE_THROW(Dune::Exception, "Expected non-boundary face to have a single neighbor");

            std::cout << std::endl;
        }

        if ((boundaryCount>0) != fvGeometry.hasBoundaryScvf())
            DUNE_THROW(Dune::InvalidStateException, "fvGeometry.hasBoundaryScvf() reports " << fvGeometry.hasBoundaryScvf()
                            << " but the number of boundary scvfs is " << boundaryCount);
    }

    // check that a copy of a bound local view stays valid and correct
    // once the local view it was copied from has been destroyed
    {
        const auto element = *elements(leafGridView).begin();

        std::size_t numLocalDofsBeforeCopy = 0;
        std::vector<std::size_t> dofIndicesBeforeCopy;
        const auto* feLocalBasisBeforeCopy = static_cast<const void*>(nullptr);

        std::optional<FVElementGeometry> fvGeometryCopy;
        {
            auto fvGeometryOriginal = localView(gridGeometry);
            fvGeometryOriginal.bind(element);

            numLocalDofsBeforeCopy = fvGeometryOriginal.numLocalDofs();
            feLocalBasisBeforeCopy = static_cast<const void*>(&fvGeometryOriginal.feLocalBasis());
            for (const auto& localDof : localDofs(fvGeometryOriginal))
                dofIndicesBeforeCopy.push_back(static_cast<std::size_t>(localDof.dofIndex()));

            fvGeometryCopy = fvGeometryOriginal;
        } // fvGeometryOriginal is destroyed here

        if (!fvGeometryCopy->isBound())
            DUNE_THROW(Dune::Exception, "Copied local view should still be bound after the original was destroyed");

        if (fvGeometryCopy->numLocalDofs() != numLocalDofsBeforeCopy)
            DUNE_THROW(Dune::Exception, "Copied local view reports a different numLocalDofs than the original");

        if (static_cast<const void*>(&fvGeometryCopy->feLocalBasis()) != feLocalBasisBeforeCopy)
            DUNE_THROW(Dune::Exception, "Copied local view refers to a different finite element than the original");

        std::size_t i = 0;
        for (const auto& localDof : localDofs(*fvGeometryCopy))
        {
            if (static_cast<std::size_t>(localDof.dofIndex()) != dofIndicesBeforeCopy.at(i++))
                DUNE_THROW(Dune::Exception, "Copied local view has a stale dof index after the original was destroyed");
        }
    }
}
