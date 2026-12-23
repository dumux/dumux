// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \ingroup EmbeddedCoupling
 * \brief Coupling manager for low-dimensional domains embedded in the bulk
 *        domain. Point sources on each integration point are computed by an AABB tree.
 */

#ifndef DUMUX_MULTIDOMAIN_EMBEDDED_COUPLINGMANAGERBASE_HH
#define DUMUX_MULTIDOMAIN_EMBEDDED_COUPLINGMANAGERBASE_HH

#include <iostream>
#include <fstream>
#include <string>
#include <utility>
#include <unordered_map>

#include <dune/common/timer.hh>
#include <dune/geometry/quadraturerules.hh>

#include <dumux/io/format.hh>
#include <dumux/parallel/parallel_for.hh>
#include <dumux/common/properties.hh>
#include <dumux/common/typetraits/griddiscretization.hh>
#include <dumux/common/numeqvector.hh>
#include <dumux/assembly/coloring.hh>
#include <dumux/geometry/distance.hh>
#include <dumux/geometry/intersectingentities.hh>
#include <dumux/discretization/elementscontainingpoint.hh>
#include <dumux/discretization/method.hh>
#include <dumux/common/typetraits/localdofs_.hh>
#include <dumux/multidomain/couplingmanager.hh>
#include <dumux/multidomain/glue.hh>
#include <dumux/common/pointsources.hh>
#include <dumux/common/concepts/variables_.hh>
#include <dumux/multidomain/embedded/elementdofs.hh>
#include <dumux/multidomain/embedded/pointsourcecontext.hh>
#include <dumux/multidomain/embedded/pointsourcedata.hh>
#include <dumux/multidomain/embedded/integrationpointsource.hh>
#include <dumux/multidomain/assemblytraits.hh>

namespace Dumux {

//! the default point source traits
template<class MDTraits>
struct DefaultPointSourceTraits
{
private:
    template<std::size_t i> using SubDomainTypeTag = typename MDTraits::template SubDomain<i>::TypeTag;
    template<std::size_t i> using GridGeometry = GetPropType<SubDomainTypeTag<i>, Properties::GridGeometry>;
    template<std::size_t i> using NumEqVector = Dumux::NumEqVector<GetPropType<SubDomainTypeTag<i>, Properties::PrimaryVariables>>;
public:
    //! export the point source type for domain i
    template<std::size_t i>
    using PointSource = IntegrationPointSource<typename GridGeometry<i>::GlobalCoordinate, NumEqVector<i>>;

    //! export the point source helper type  for domain i
    template<std::size_t i>
    using PointSourceHelper = IntegrationPointSourceHelper;

    //! export the point source data type
    using PointSourceData = Dumux::PointSourceData<MDTraits>;
};

/*!
 * \ingroup EmbeddedCoupling
 * \brief Manages the coupling between bulk elements and lower dimensional elements
 *        Point sources on each integration point are computed by an AABB tree.
 */
template<class MDTraits, class Implementation, class PSTraits = DefaultPointSourceTraits<MDTraits>>
class EmbeddedCouplingManagerBase
: public CouplingManager<MDTraits>
{
    using ParentType = CouplingManager<MDTraits>;
    using Scalar = typename MDTraits::Scalar;
    static constexpr auto bulkIdx = typename MDTraits::template SubDomain<0>::Index();
    static constexpr auto lowDimIdx = typename MDTraits::template SubDomain<1>::Index();
    using SolutionVector = typename MDTraits::SolutionVector;
    using PointSourceData = typename PSTraits::PointSourceData;

    // the sub domain type tags
    template<std::size_t id> using PointSource = typename PSTraits::template PointSource<id>;
    template<std::size_t id> using SubDomainTypeTag = typename MDTraits::template SubDomain<id>::TypeTag;
    template<std::size_t id> using Problem = GetPropType<SubDomainTypeTag<id>, Properties::Problem>;
    template<std::size_t id> using PrimaryVariables = GetPropType<SubDomainTypeTag<id>, Properties::PrimaryVariables>;
    template<std::size_t id> using GridGeometry = GetPropType<SubDomainTypeTag<id>, Properties::GridGeometry>;
    template<std::size_t id> using GridView = typename GridGeometry<id>::GridView;
    template<std::size_t id> using ElementMapper = typename GridGeometry<id>::ElementMapper;
    template<std::size_t id> using Element = typename GridView<id>::template Codim<0>::Entity;
    template<std::size_t id> using ElementSeed = typename GridView<id>::Grid::template Codim<0>::EntitySeed;
    template<std::size_t id> using GridIndex = typename IndexTraits<GridView<id>>::GridIndex;
    template<std::size_t id> using CouplingStencil = std::vector<GridIndex<id>>;

    static constexpr int bulkDim = GridView<bulkIdx>::dimension;
    static constexpr int lowDimDim = GridView<lowDimIdx>::dimension;
    static constexpr int dimWorld = GridView<bulkIdx>::dimensionworld;

    template<std::size_t id>
    static constexpr bool isCVFE()
    { return DiscretizationMethods::isCVFE<typename GridGeometry<id>::DiscretizationMethod>; }

    template<std::size_t id>
    static constexpr bool isSupportedDiscretizationMethod()
    {
        return GridGeometry<id>::discMethod == DiscretizationMethods::cctpfa
            || GridGeometry<id>::discMethod == DiscretizationMethods::ccmpfa
            || isCVFE<id>();
    }

    static_assert(isSupportedDiscretizationMethod<bulkIdx>() && isSupportedDiscretizationMethod<lowDimIdx>(),
                  "The embedded coupling managers support the cell-centered methods and the control-volume finite element methods");

    using GlobalPosition = typename Element<bulkIdx>::Geometry::GlobalCoordinate;
    using GlueType = MultiDomainGlue<GridView<bulkIdx>, GridView<lowDimIdx>, ElementMapper<bulkIdx>, ElementMapper<lowDimIdx>>;

public:
    //! export traits
    using MultiDomainTraits = MDTraits;
    //! export the point source traits
    using PointSourceTraits = PSTraits;
    //! whether the domain is assembled with the variables of the local dofs and the element discretization interface
    template<std::size_t id>
    static constexpr bool usesElementVariables()
    {
        using GridVariables = GetPropType<SubDomainTypeTag<id>, Properties::GridVariables>;
        return Dumux::Concept::GridVariables<GridVariables> && !Dumux::Concept::FVGridVariables<GridVariables>;
    }

    //! export the type of the point source context for domain i, see makePointSources
    template<std::size_t id> using PointSourceContext = EmbeddedCoupling::PointSourceContext<GlobalPosition>;
    //! export stencil types
    template<std::size_t id> using CouplingStencils = std::unordered_map<GridIndex<id>, CouplingStencil<id>>;

    /*!
    * \brief call this after grid adaption
    */
    void updateAfterGridAdaption(std::shared_ptr<const GridGeometry<bulkIdx>> bulkGridGeometry,
                                 std::shared_ptr<const GridGeometry<lowDimIdx>> lowDimGridGeometry)
    {
        glue_ = std::make_shared<GlueType>();
    }

    /*!
     * \brief Constructor
     */
    EmbeddedCouplingManagerBase(std::shared_ptr<const GridGeometry<bulkIdx>> bulkGridGeometry,
                                std::shared_ptr<const GridGeometry<lowDimIdx>> lowDimGridGeometry)
    {
        updateAfterGridAdaption(bulkGridGeometry, lowDimGridGeometry);
    }

    /*!
     * \brief Methods to be accessed by main
     */
    // \{

    void init(std::shared_ptr<Problem<bulkIdx>> bulkProblem,
              std::shared_ptr<Problem<lowDimIdx>> lowDimProblem,
              const SolutionVector& curSol)
    {
        this->updateSolution(curSol);
        this->setSubProblems(std::make_tuple(bulkProblem, lowDimProblem));

        integrationOrder_ = getParam<int>("MixedDimension.IntegrationOrder", 1);
        asImp_().computePointSourceData(integrationOrder_);
    }

    // \}

    /*!
     * \brief Methods to be accessed by the assembly
     */
    // \{

    /*!
     * \brief returns an iterable container of all indices of degrees of freedom of domain j
     *        that couple with / influence the element residual of the given element of domain i
     *
     * \param domainI the domain index of domain i
     * \param element the coupled element of domain í
     * \param domainJ the domain index of domain j
     *
     * \note  The element residual definition depends on the discretization scheme of domain i
     *        box: a container of the residuals of all sub control volumes
     *        cc : the residual of the (sub) control volume
     *        fem: the residual of the element
     * \note  This function has to be implemented by all coupling managers for all combinations of i and j
     */
    template<std::size_t i, std::size_t j>
    const CouplingStencil<j>& couplingStencil(Dune::index_constant<i> domainI,
                                              const Element<i>& element,
                                              Dune::index_constant<j> domainJ) const
    {
        static_assert(i != j, "A domain cannot be coupled to itself!");

        const auto eIdx = gridDiscretization(this->problem(domainI)).elementMapper().index(element);
        if (couplingStencils(domainI).contains(eIdx))
            return couplingStencils(domainI).at(eIdx);
        else
            return emptyStencil(domainI);
    }

    /*!
     * \brief evaluates the element residual of a coupled element of domain i which depends on the variables
     *        at the degree of freedom with index dofIdxGlobalJ of domain j
     *
     * \param domainI the domain index of domain i
     * \param localAssemblerI the local assembler assembling the element residual of an element of domain i
     * \param domainJ the domain index of domain j
     * \param dofIdxGlobalJ the index of the degree of freedom of domain j which has an influence on the element residual of domain i
     *
     * \note  we only need to evaluate the source contribution to the residual here as the coupling term is the source
     * \return the element residual
     */
    template<std::size_t i, std::size_t j, class LocalAssemblerI>
    decltype(auto) evalCouplingResidual(Dune::index_constant<i> domainI,
                                        const LocalAssemblerI& localAssemblerI,
                                        Dune::index_constant<j> domainJ,
                                        std::size_t dofIdxGlobalJ)
    {
        static_assert(i != j, "A domain cannot be coupled to itself!");

        if constexpr (requires { localAssemblerI.curElemVars(); })
            return localAssemblerI.evalLocalSourceResidual(localAssemblerI.element(), localAssemblerI.curElemVars());
        else
        {
            typename LocalAssemblerI::LocalResidual::ElementResidualVector residual;

            const auto& element = localAssemblerI.element();
            const auto& fvGeometry = localAssemblerI.fvGeometry();
            static_assert(!Detail::LocalDofs::hasNonCVLocalDofsInterface<std::decay_t<decltype(fvGeometry)>>(),
                          "Local dofs without a control volume need the element variables interface");
            const auto& curElemVolVars = localAssemblerI.curElemVolVars();

            residual.resize(fvGeometry.numScv());
            for (const auto& scv : scvs(fvGeometry))
            {
                auto couplingSource = this->problem(domainI).scvPointSources(element, fvGeometry, curElemVolVars, scv);
                couplingSource += this->problem(domainI).source(element, fvGeometry, curElemVolVars, scv);
                couplingSource *= -GridGeometry<i>::Extrusion::volume(fvGeometry, scv)*curElemVolVars[scv].extrusionFactor();
                residual[scv.indexInElement()] = couplingSource;
            }
            return residual;
        }
    }

    // \}

    /* \brief Compute integration point point sources and associated data
     *
     * This method uses grid glue to intersect the given grids. Over each intersection
     * we later need to integrate a source term. This method places point sources
     * at each quadrature point and provides the point source with the necessary
     * information to compute integrals (quadrature weight and integration element)
     * \param order The order of the quadrature rule for integration of sources over an intersection
     * \note The second parameter has no effect
     */
    void computePointSourceData(std::size_t order = 1, bool /*verbose*/ = false)
    {
        // initialize the maps
        // do some logging and profiling
        Dune::Timer watch;
        std::cout << "Initializing the point sources..." << std::endl;

        // clear all internal members like pointsource vectors and stencils
        // initializes the point source id counter
        clear();

        // precompute the dof indices for efficiency for the control-volume finite element methods
        this->precomputeElementDofIndices(bulkIdx);
        this->precomputeElementDofIndices(lowDimIdx);

        const auto& bulkGridGeometry = gridDiscretization(this->problem(bulkIdx));
        const auto& lowDimGridGeometry = gridDiscretization(this->problem(lowDimIdx));

        // intersect the bounding box trees
        glueGrids();

        pointSourceData_.reserve(this->glue().size());
        averageDistanceToBulkCell_.reserve(this->glue().size());
        for (const auto& is : intersections(this->glue()))
        {
            // all inside elements are identical...
            const auto& inside = is.targetEntity(0);
            // get the intersection geometry for integrating over it
            const auto intersectionGeometry = is.geometry();

            // get the Gaussian quadrature rule for the local intersection
            const auto& quad = Dune::QuadratureRules<Scalar, lowDimDim>::rule(intersectionGeometry.type(), order);
            const std::size_t lowDimElementIdx = lowDimGridGeometry.elementMapper().index(inside);

            // iterate over all quadrature points
            for (auto&& qp : quad)
            {
                // the intersection with a bulk element can also be found for a point just outside of it
                const auto globalPos = intersectionGeometry.global(qp.position());
                std::vector<std::size_t> bulkElementIndices;
                bulkElementIndices.reserve(is.numDomainNeighbors());
                for (std::size_t outsideIdx = 0; outsideIdx < is.numDomainNeighbors(); ++outsideIdx)
                    bulkElementIndices.push_back(bulkGridGeometry.elementMapper().index(is.domainEntity(outsideIdx)));
                removeElementsNotContainingPoint(bulkElementIndices, bulkGridGeometry, globalPos);

                // compute the coupling stencils
                for (const std::size_t bulkElementIdx : bulkElementIndices)
                {
                    // each quadrature point will be a point source for the sub problem
                    const auto id = idCounter_++;
                    const auto qpweight = qp.weight();
                    const auto ie = intersectionGeometry.integrationElement(qp.position());
                    pointSources(bulkIdx).emplace_back(globalPos, id, qpweight, ie, bulkElementIdx);
                    pointSources(bulkIdx).back().setEmbeddings(bulkElementIndices.size());
                    pointSources(lowDimIdx).emplace_back(globalPos, id, qpweight, ie, lowDimElementIdx);
                    pointSources(lowDimIdx).back().setEmbeddings(bulkElementIndices.size());

                    // pre compute additional data used for the evaluation of
                    // the actual solution dependent source term
                    PointSourceData psData;

                    if constexpr (isCVFE<lowDimIdx>())
                    {
                        using ShapeValues = std::vector<Dune::FieldVector<Scalar, 1> >;
                        const auto lowDimGeometry = gridDiscretization(this->problem(lowDimIdx)).element(lowDimElementIdx).geometry();
                        ShapeValues shapeValues;
                        this->getShapeValues(lowDimIdx, gridDiscretization(this->problem(lowDimIdx)), lowDimGeometry, globalPos, shapeValues);
                        psData.addLowDimInterpolation(shapeValues, this->elementDofIndices(lowDimIdx, lowDimElementIdx), lowDimElementIdx);
                    }
                    else
                    {
                        psData.addLowDimInterpolation(lowDimElementIdx);
                    }

                    // add data needed to compute integral over the circle
                    if constexpr (isCVFE<bulkIdx>())
                    {
                        using ShapeValues = std::vector<Dune::FieldVector<Scalar, 1> >;
                        const auto bulkGeometry = gridDiscretization(this->problem(bulkIdx)).element(bulkElementIdx).geometry();
                        ShapeValues shapeValues;
                        this->getShapeValues(bulkIdx, gridDiscretization(this->problem(bulkIdx)), bulkGeometry, globalPos, shapeValues);
                        psData.addBulkInterpolation(shapeValues, this->elementDofIndices(bulkIdx, bulkElementIdx), bulkElementIdx);
                    }
                    else
                    {
                        psData.addBulkInterpolation(bulkElementIdx);
                    }

                    // publish point source data in the global vector
                    this->pointSourceData().emplace_back(std::move(psData));

                    // compute average distance to bulk cell
                    averageDistanceToBulkCell_.push_back(averageDistancePointGeometry(globalPos, bulkGridGeometry.element(bulkElementIdx).geometry()));

                    // export the lowdim coupling stencil
                    // we insert all dofs / elements and make it unique later
                    if (isCVFE<bulkIdx>())
                    {
                        const auto& dofs = this->elementDofIndices(bulkIdx, bulkElementIdx);
                        this->couplingStencils(lowDimIdx)[lowDimElementIdx].insert(this->couplingStencils(lowDimIdx)[lowDimElementIdx].end(),
                                                                                   dofs.begin(), dofs.end());
                    }
                    else
                    {
                        this->couplingStencils(lowDimIdx)[lowDimElementIdx].push_back(bulkElementIdx);
                    }

                    // export the bulk coupling stencil
                    // we insert all dofs / elements and make it unique later
                    if (isCVFE<lowDimIdx>())
                    {
                        const auto& dofs = this->elementDofIndices(lowDimIdx, lowDimElementIdx);
                        this->couplingStencils(bulkIdx)[bulkElementIdx].insert(this->couplingStencils(bulkIdx)[bulkElementIdx].end(),
                                                                               dofs.begin(), dofs.end());

                    }
                    else
                    {
                        this->couplingStencils(bulkIdx)[bulkElementIdx].push_back(lowDimElementIdx);
                    }
                }
            }
        }

        // make stencils unique
        using namespace Dune::Hybrid;
        forEach(integralRange(std::integral_constant<std::size_t, MDTraits::numSubDomains>{}), [&](const auto domainIdx)
        {
            for (auto&& stencil : this->couplingStencils(domainIdx))
            {
                std::sort(stencil.second.begin(), stencil.second.end());
                stencil.second.erase(std::unique(stencil.second.begin(), stencil.second.end()), stencil.second.end());
            }
        });

        std::cout << "took " << watch.elapsed() << " seconds." << std::endl;
    }

    /*!
     * \brief Methods to be accessed by the subproblems
     */
    // \{

    //! Return a reference to the pointSource data
    const PointSourceData& pointSourceData(std::size_t id) const
    { return pointSourceData_[id]; }

    //! Return a reference to the bulk problem
    template<std::size_t id>
    const GridView<id>& gridView(Dune::index_constant<id> domainIdx) const
    { return gridDiscretization(this->problem(domainIdx)).gridView(); }

    //! Return data for a bulk point source with the identifier id
    PrimaryVariables<bulkIdx> bulkPriVars(std::size_t id) const
    { return pointSourceData_[id].interpolateBulk(this->curSol(bulkIdx)); }

    //! Return data for a low dim point source with the identifier id
    PrimaryVariables<lowDimIdx> lowDimPriVars(std::size_t id) const
    { return pointSourceData_[id].interpolateLowDim(this->curSol(lowDimIdx)); }

    //! return the average distance to the coupled bulk cell center
    Scalar averageDistance(std::size_t id) const
    { return averageDistanceToBulkCell_[id]; }

    //! Return reference to bulk point sources
    const std::vector<PointSource<bulkIdx>>& bulkPointSources() const
    { return std::get<bulkIdx>(pointSources_); }

    //! Return reference to low dim point sources
    const std::vector<PointSource<lowDimIdx>>& lowDimPointSources() const
    { return std::get<lowDimIdx>(pointSources_); }

    //! Return the point source if domain i
    template<std::size_t i>
    const std::vector<PointSource<i>>& pointSources(Dune::index_constant<i> dom) const
    { return std::get<i>(pointSources_); }

    //! Return reference to bulk coupling stencil member of domain i
    template<std::size_t i>
    const CouplingStencils<i>& couplingStencils(Dune::index_constant<i> dom) const
    { return std::get<i>(couplingStencils_); }

    /*!
     * \brief The contexts of the point sources of domain i
     * \note One context for every point source in an element, see EmbeddedCoupling::PointSourceContext
     */
    template<std::size_t i>
    std::vector<PointSourceContext<i>> pointSourceContexts(Dune::index_constant<i> domainI) const
    {
        std::vector<PointSourceContext<i>> contexts;
        const auto& sources = pointSources(domainI);
        const auto& additional = std::get<i>(additionalPointSourceContexts_);
        contexts.reserve(sources.size() + additional.size());
        for (const auto& source : sources)
            contexts.emplace_back(source.position(), source.id(),
                                  source.quadratureWeight()*source.integrationElement(),
                                  source.elementIndex(), source.embeddings());
        contexts.insert(contexts.end(), additional.begin(), additional.end());
        return contexts;
    }

    /*!
     * \brief The point sources of domain i for a problem using the element discretization interface
     *
     * \param domainI the domain index
     * \param f the evaluation function `f(elemDisc, elemVars, context)` returning the source values of a context
     *        for the problem to return from `pointSources()`. The context is
     *        an `EmbeddedCoupling::PointSourceContext` with the identifier of the point source, to access the
     *        data of the coupling, and its weight. The type of the context depends on the local dof, so the
     *        function takes it as `const auto&`.
     */
    template<std::size_t i, class Function>
    auto makePointSources(Dune::index_constant<i> domainI, Function f) const
    {
        return Experimental::makePointSources(
            gridDiscretization(this->problem(domainI)), pointSourceContexts(domainI), std::move(f)
        );
    }

    //! Return reference to point source data vector member
    const std::vector<PointSourceData>& pointSourceData() const
    { return pointSourceData_; }

    //! Return a reference to an empty stencil
    template<std::size_t i>
    const CouplingStencil<i>& emptyStencil(Dune::index_constant<i> dom) const
    { return std::get<i>(emptyStencil_); }

    /*!
     * \brief The global indices of the degrees of freedom of an element of domain i
     *        for the control-volume finite element methods, in the order of the basis functions
     */
    template<std::size_t i>
    const std::vector<GridIndex<i>>& elementDofIndices(Dune::index_constant<i> dom, GridIndex<i> eIdx) const
    { return std::get<i>(elementDofIndices_)[eIdx]; }

    /*!
     * \brief the solution vector of the subproblem
     * \param domainIdx The domain index
     * \note in case of numeric differentiation the solution vector always carries the deflected solution
     */
    template<std::size_t i>
    auto& curSol(Dune::index_constant<i> domainIdx)
    { return ParentType::curSol(domainIdx); }

    /*!
     * \brief the solution vector of the subproblem
     * \param domainIdx The domain index
     * \note in case of numeric differentiation the solution vector always carries the deflected solution
     */
    template<std::size_t i>
    const auto& curSol(Dune::index_constant<i> domainIdx) const
    { return ParentType::curSol(domainIdx); }

    /*!
     * \brief Compute colors for multithreaded assembly
     */
    void computeColorsForAssembly()
    {
        Dune::Timer timer;

        // start with elements connected within the subdomains
        const auto& bulkGG = gridDiscretization(asImp_().problem(bulkIdx));
        const auto& lowDimGG = gridDiscretization(asImp_().problem(lowDimIdx));

        auto connectedElementsBulk = Detail::computeConnectedElements(bulkGG);
        auto connectedElementsLowDim = Detail::computeConnectedElements(lowDimGG);

        // to the elements from the own domain, we have to add the extended source stencil (non-local couplings)
        // we consider this only in the bulk domain: the elements whose extended source stencil contains a dof
        std::vector<std::vector<std::size_t>> extendedSourceElements(bulkGG.numDofs());
        for (const auto& element : elements(bulkGG.gridView()))
        {
            const auto eIdx = bulkGG.elementMapper().index(element);
            for (auto dofIdx : asImp_().extendedSourceStencil(eIdx))
                extendedSourceElements[dofIdx].push_back(eIdx);
        }

        // and the elements reading a dof, connectedElementsBulk is indexed by vertex for
        // the control-volume finite element methods
        std::vector<std::vector<std::size_t>> dofElementsBulk;
        if constexpr (isCVFE<bulkIdx>())
        {
            dofElementsBulk.resize(bulkGG.numDofs());
            for (const auto& element : elements(bulkGG.gridView()))
            {
                const auto eIdx = bulkGG.elementMapper().index(element);
                for (const auto dofIdx : elementDofIndices(bulkIdx, eIdx))
                    dofElementsBulk[dofIdx].push_back(eIdx);
            }
        }
        const auto& readingElementsBulk = isCVFE<bulkIdx>() ? dofElementsBulk : connectedElementsBulk;

        // then we also need a similar container that tells us
        // which elements _from the other domain_ modify our dofs.
        // That, we can obtain via the coupling stencils
        std::array<std::vector<std::vector<std::size_t>>, 2> connectedElementsCoupling;

        using namespace Dune::Hybrid;
        forEach(integralRange(Dune::index_constant<MDTraits::numSubDomains>{}), [&](const auto i)
        {
            connectedElementsCoupling[i()].resize(gridDiscretization(asImp_().problem(i)).numDofs());
            forEach(integralRange(Dune::index_constant<MDTraits::numSubDomains>{}), [&](const auto j)
            {
                if constexpr (i != j)
                {
                    for (const auto& element : elements(gridDiscretization(asImp_().problem(j)).gridView()))
                    {
                        const auto eIdx = gridDiscretization(asImp_().problem(j)).elementMapper().index(element);
                        for (auto dofIdx : asImp_().couplingStencil(j, element, i))
                        {
                            const auto& elems = connectedElementsCoupling[i()][dofIdx];
                            if (std::find(elems.begin(), elems.end(), eIdx) == elems.end())
                                connectedElementsCoupling[i()][dofIdx].push_back(eIdx);
                        }
                    }
                }
            });
        });

        forEach(integralRange(Dune::index_constant<MDTraits::numSubDomains>{}), [&](const auto i)
        {
            const auto& gg = gridDiscretization(asImp_().problem(i));

            std::vector<int> colors(gg.gridView().size(0), -1);

            // pre-reserve some memory for helper arrays to avoid reallocation
            std::vector<int> neighborColors; neighborColors.reserve(200);
            std::vector<bool> colorUsed; colorUsed.reserve(200);

            auto& elementSets = std::get<i>(elementSets_);
            elementSets.clear();
            const auto& connectedElements = std::get<i>(std::tie(connectedElementsBulk, connectedElementsLowDim));

            for (const auto& element : elements(gg.gridView()))
            {
                // compute neighbor colors based on discretization-dependent stencil
                neighborColors.clear();
                Detail::addNeighborColors(gg, element, colors, connectedElements, neighborColors);

                if constexpr (i == bulkIdx)
                {
                    // make sure we also add all elements in the extended source stencil
                    // Detail::addNeighborColors only adds direct neighbors
                    // add everyone that also reads or modifies the extended source stencil dofs
                    const auto eIdx = bulkGG.elementMapper().index(element);
                    const auto addModifyingElementColors = [&](const auto dofIdx)
                    {
                        for (const auto nIdx : extendedSourceElements[dofIdx])
                            neighborColors.push_back(colors[nIdx]);
                    };
                    for (const auto dofIdx : asImp_().extendedSourceStencil(eIdx))
                    {
                        // the element of a cell-centered dof reads it too
                        if constexpr (!isCVFE<bulkIdx>())
                            neighborColors.push_back(colors[dofIdx]);
                        for (const auto nIdx : readingElementsBulk[dofIdx])
                            neighborColors.push_back(colors[nIdx]);
                        addModifyingElementColors(dofIdx);
                    }

                    // add everyone whose extended source stencil modifies the dofs this element reads
                    if constexpr (isCVFE<bulkIdx>())
                    {
                        for (const auto dofIdx : elementDofIndices(bulkIdx, eIdx))
                            addModifyingElementColors(dofIdx);
                    }
                    else
                    {
                        addModifyingElementColors(eIdx);
                        for (const auto nIdx : connectedElementsBulk[eIdx])
                            addModifyingElementColors(nIdx);
                    }
                }

                // add neighbor colors based on coupling stencil
                forEach(integralRange(Dune::index_constant<MDTraits::numSubDomains>{}), [&](const auto j)
                {
                    if constexpr (i != j)
                    {
                        // add all elements that manipulate the same coupled dofs
                        for (auto dofIdx : asImp_().couplingStencil(i, element, j))
                            for (auto eIdx : connectedElementsCoupling[j][dofIdx])
                                neighborColors.push_back(colors[eIdx]);
                    }
                });

                // find smallest color (positive integer) not in neighborColors
                const auto color = Detail::smallestAvailableColor(neighborColors, colorUsed);

                // assign color to element
                colors[gg.elementMapper().index(element)] = color;

                // add element to the set of elements with the same color
                if (color < elementSets.size())
                    elementSets[color].push_back(element.seed());
                else
                    elementSets.push_back(std::vector<ElementSeed<i>>{ element.seed() });
            }
        });

        std::cout << Fmt::format("Colored in {} seconds:\n", timer.elapsed());
        forEach(integralRange(Dune::index_constant<MDTraits::numSubDomains>{}), [&](const auto i)
        {
            std::cout << Fmt::format(
                "-- {} elements in subdomain {} with {} colors\n",
                gridDiscretization(asImp_().problem(i)).gridView().size(0),
                i(), std::get<i>(elementSets_).size()
            );
        });
    }

    //! The sets of elements of domain i that can be assembled in parallel, as seeds of the elements
    template<std::size_t i>
    const auto& elementSets(Dune::index_constant<i> domainId) const
    { return std::get<i>(elementSets_); }

    /*!
     * \brief Execute assembly kernel in parallel
     *
     * \param domainId the domain index of domain i
     * \param assembleElement kernel function to execute for one element
     */
    template<std::size_t i, class AssembleElementFunc>
    void assembleMultithreaded(Dune::index_constant<i> domainId, AssembleElementFunc&& assembleElement) const
    {
        if (std::get<i>(elementSets_).empty())
            DUNE_THROW(Dune::InvalidStateException, "Call computeColorsForAssembly before assembling in parallel!");

        // make this element loop run in parallel
        // for this we have to color the elements so that we don't get
        // race conditions when writing into the global matrix or modifying grid variable caches
        // each color can be assembled using multiple threads
        const auto& grid = gridDiscretization(this->problem(domainId)).gridView().grid();
        for (const auto& elements : std::get<i>(elementSets_))
        {
            Dumux::parallelFor(elements.size(), [&](const std::size_t n)
            {
                const auto element = grid.entity(elements[n]);
                assembleElement(element);
            });
        }
    }

    /*!
     * \brief Extended source stencil (for the bulk domain)
     * \note The default returns an empty stencil but some of the embedded
     *       coupling managers use this
     */
    const CouplingStencil<bulkIdx>& extendedSourceStencil(std::size_t eIdx) const
    { return asImp_().emptyStencil(bulkIdx); }

protected:

    //! computes the dof indices per element for the control-volume finite element methods
    template<std::size_t id>
    void precomputeElementDofIndices(Dune::index_constant<id> domainIdx)
    {
        if constexpr (isCVFE<domainIdx>())
        {
            auto& dofIndices = std::get<id>(elementDofIndices_);
            dofIndices.resize(gridView(domainIdx).size(0));
            auto elemDisc = localView(gridDiscretization(this->problem(domainIdx)));
            for (const auto& element : elements(gridView(domainIdx)))
            {
                elemDisc.bindElement(element);
                dofIndices[elemDisc.elementIndex()] = EmbeddedCoupling::elementDofIndices(elemDisc);
            }
        }
    }

    //! computes the vertex indices per element for the box method
    template<std::size_t id>
    [[deprecated("Will be removed after release 3.11. Use precomputeElementDofIndices.")]]
    void precomputeVertexIndices(Dune::index_constant<id> domainIdx)
    { precomputeElementDofIndices(domainIdx); }

    //! compute the shape function for a given point and geometry
    template<std::size_t i, class FVGG, class Geometry, class ShapeValues>
    void getShapeValues(Dune::index_constant<i> domainI, const FVGG& gridGeometry, const Geometry& geo, const GlobalPosition& globalPos, ShapeValues& shapeValues)
    {
        if constexpr (DiscretizationMethods::isCVFE<typename FVGG::DiscretizationMethod>)
            EmbeddedCoupling::basisFunctionValues(gridGeometry, geo, globalPos, shapeValues);
        else
            DUNE_THROW(Dune::InvalidStateException, "Shape values requested for a discretization without basis functions!");
    }

    //! Clear all internal data members
    void clear()
    {
        pointSources(bulkIdx).clear();
        pointSources(lowDimIdx).clear();
        couplingStencils(bulkIdx).clear();
        couplingStencils(lowDimIdx).clear();
        std::get<bulkIdx>(elementDofIndices_).clear();
        std::get<lowDimIdx>(elementDofIndices_).clear();
        pointSourceData_.clear();
        averageDistanceToBulkCell_.clear();
        std::get<bulkIdx>(additionalPointSourceContexts_).clear();
        std::get<lowDimIdx>(additionalPointSourceContexts_).clear();

        idCounter_ = 0;
    }

    //! compute the intersections between the two grids
    void glueGrids()
    {
        const auto& bulkGridGeometry = gridDiscretization(this->problem(bulkIdx));
        const auto& lowDimGridGeometry = gridDiscretization(this->problem(lowDimIdx));

        // intersect the bounding box trees
        glue_->build(bulkGridGeometry.boundingBoxTree(), lowDimGridGeometry.boundingBoxTree());
    }

    //! Return reference to point source data vector member
    std::vector<PointSourceData>& pointSourceData()
    { return pointSourceData_; }

    //! Return the contexts of point sources not in the point sources of domain i, e.g. distributed sources
    template<std::size_t i>
    std::vector<PointSourceContext<i>>& additionalPointSourceContexts(Dune::index_constant<i> dom)
    { return std::get<i>(additionalPointSourceContexts_); }

    //! Return reference to average distances to bulk cell
    std::vector<Scalar>& averageDistanceToBulkCell()
    { return averageDistanceToBulkCell_; }

    //! Return the point source if domain i
    template<std::size_t i>
    std::vector<PointSource<i>>& pointSources(Dune::index_constant<i> dom)
    { return std::get<i>(pointSources_); }

    //! Return reference to bulk coupling stencil member of domain i
    template<std::size_t i>
    CouplingStencils<i>& couplingStencils(Dune::index_constant<i> dom)
    { return std::get<i>(couplingStencils_); }

    //! Return a reference to the vertex indices
    template<std::size_t i>
    [[deprecated("Will be removed after release 3.11. Use elementDofIndices.")]]
    std::vector<GridIndex<i>>& vertexIndices(Dune::index_constant<i> dom, GridIndex<i> eIdx)
    { return std::get<i>(elementDofIndices_)[eIdx]; }

    //! Return a reference to the vertex indices container
    template<std::size_t i>
    [[deprecated("Will be removed after release 3.11. Use elementDofIndices.")]]
    std::vector<std::vector<GridIndex<i>>>& vertexIndices(Dune::index_constant<i> dom)
    { return std::get<i>(elementDofIndices_); }

    const GlueType& glue() const
    { return *glue_; }

    //! Returns the implementation of the problem (i.e. static polymorphism)
    Implementation &asImp_()
    { return *static_cast<Implementation *>(this); }

    //! \copydoc asImp_()
    const Implementation &asImp_() const
    { return *static_cast<const Implementation *>(this); }

    //! id generator for point sources
    std::size_t idCounter_ = 0;

private:

    //! the point source in both domains
    std::tuple<std::vector<PointSource<bulkIdx>>, std::vector<PointSource<lowDimIdx>>> pointSources_;
    std::tuple<std::vector<PointSourceContext<bulkIdx>>, std::vector<PointSourceContext<lowDimIdx>>> additionalPointSourceContexts_;
    std::vector<PointSourceData> pointSourceData_;
    std::vector<Scalar> averageDistanceToBulkCell_;

    //! Stencil data
    std::tuple<std::vector<std::vector<GridIndex<bulkIdx>>>,
               std::vector<std::vector<GridIndex<lowDimIdx>>>> elementDofIndices_;
    std::tuple<CouplingStencils<bulkIdx>, CouplingStencils<lowDimIdx>> couplingStencils_;
    std::tuple<CouplingStencil<bulkIdx>, CouplingStencil<lowDimIdx>> emptyStencil_;

    //! The glue object
    std::shared_ptr<GlueType> glue_;

    //! integration order for coupling source
    int integrationOrder_ = 1;

    //! coloring for multithreaded assembly
    std::tuple<
        std::deque<std::vector<ElementSeed<bulkIdx>>>,
        std::deque<std::vector<ElementSeed<lowDimIdx>>>
    > elementSets_;
};

} // end namespace Dumux

#endif
