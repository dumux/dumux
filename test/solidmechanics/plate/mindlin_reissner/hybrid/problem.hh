// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © DuMux Project contributors, see AUTHORS.md in root folder
// SPDX-License-Identifier: GPL-3.0-or-later
//
/*!
 * \file
 * \brief Sub-problems of the clamped plates for the hybrid Mindlin-Reissner plate
 */
#ifndef DUMUX_MINDLIN_REISSNER_HYBRID_TEST_PROBLEM_HH
#define DUMUX_MINDLIN_REISSNER_HYBRID_TEST_PROBLEM_HH

#include <array>
#include <cmath>
#include <limits>
#include <memory>
#include <string>
#include <vector>

#include <dune/common/exceptions.hh>

#include <dumux/common/parameters.hh>
#include <dumux/common/problem.hh>
#include <dumux/common/properties.hh>
#include <dumux/common/constraintinfo.hh>
#include <dumux/common/indextraits.hh>
#include <dumux/discretization/dirichletconstraints.hh>
#include <dumux/discretization/cvfe/appenddirichletconstraints_.hh>

namespace Dumux {

/*!
 * \brief A plate clamped on its whole boundary
 *
 * `Problem.Case`:
 * - `disk`: the disk of radius `Problem.Radius` centred at the origin under the uniform load
 *   `Problem.Force`, with the closed-form Mindlin-Reissner deflection.
 * - `square`: the unit square under the uniform load `Problem.Force`.
 * - `manufactured`: the unit square with \f$ w = f(x)f(y) \f$, \f$ f = x^2(1-x)^2 \f$, and
 *   \f$ \boldsymbol{\theta} = (1 - s)\nabla w \f$, \f$ s = \f$ `Problem.ShearFraction`
 *   \f$ \cdot\,t^2 \f$, so that the shear strain \f$ s\nabla w \f$ has the size of a thin
 *   plate's. It needs the load \f$ F = \kappa G t\,s\,\Delta w \f$ and the couple
 *   \f$ D(1-s)\nabla\Delta w + \kappa G t\,s\nabla w \f$. Its shear is a gradient, \f$ \psi = 0 \f$.
 * - `potentials`: the unit square with the same \f$ w \f$, \f$ \varphi = a\sin\pi x\sin\pi y + c\,xy \f$,
 *   \f$ \psi = b\cos\pi x\cos\pi y \f$ (`Problem.PhiAmplitude`, `Problem.PhiHarmonic`,
 *   `Problem.PsiAmplitude`), and
 *   \f$ \boldsymbol{\theta} = \nabla w - \varepsilon\mathbf{Q} \f$ with
 *   \f$ \mathbf{Q} = \nabla\varphi + \mathbf{J}\nabla\psi \f$. The compatibility and curl
 *   equations hold without sources; the load is \f$ \Delta\varphi \f$ and the couple
 *   \f$ D(\nabla\Delta w - \varepsilon\nabla\Delta\varphi - \varepsilon\tfrac{1-\nu}{2}\mathbf{J}\nabla\Delta\psi) + \mathbf{Q} \f$.
 *
 * Every field but \f$ \psi \f$ is prescribed on the boundary: \f$ \boldsymbol{\theta} \f$ and
 * \f$ \varphi \f$ their exact values (zero but for `potentials`, whose tangential rotation on the
 * boundary is \f$ -\varepsilon c\,\partial_s(xy) \f$), \f$ w = 0 \f$. The curl potential
 * is pinned to zero at the degree of freedom closest to the centre, where the exact \f$ \psi \f$
 * of `potentials` vanishes. `Problem.KirchhoffLove` sets the shear compliance to zero.
 */
template<class TypeTag>
class MindlinReissnerHybridTestProblem : public Experimental::Problem<TypeTag>
{
    using ParentType = Experimental::Problem<TypeTag>;
    using GridGeometry = GetPropType<TypeTag, Properties::GridGeometry>;
    using GridView = typename GridGeometry::GridView;
    using Element = typename GridView::template Codim<0>::Entity;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using PrimaryVariables = GetPropType<TypeTag, Properties::PrimaryVariables>;
    using NumEqVector = Dumux::NumEqVector<PrimaryVariables>;
    using GlobalPosition = typename Element::Geometry::GlobalCoordinate;
    using CouplingManager = GetPropType<TypeTag, Properties::CouplingManager>;
    using Indices = typename GetPropType<TypeTag, Properties::ModelTraits>::Indices;
    static constexpr int numEq = GetPropType<TypeTag, Properties::ModelTraits>::numEq();
    using ConstraintInfo = DirichletConstraintInfo<numEq>;
    using ConstraintData = DirichletConstraintData<ConstraintInfo, PrimaryVariables,
                                                   typename IndexTraits<GridView>::GridIndex>;

    static constexpr bool isRotation = requires { Indices::rotation0Idx; };
    static constexpr bool isCurlPotential = requires { Indices::shearCurlPotentialIdx; };
    static constexpr bool isDeflection = requires { Indices::transverseBalanceEqIdx; };

public:
    using BoundaryTypes = Experimental::BoundaryTypes<numEq>;

    MindlinReissnerHybridTestProblem(std::shared_ptr<const GridGeometry> gridGeometry,
                                     std::shared_ptr<CouplingManager> couplingManager)
    : ParentType(gridGeometry)
    , couplingManager_(couplingManager)
    , case_(getParam<std::string>("Problem.Case"))
    {
        if (case_ != "disk" && case_ != "square" && case_ != "manufactured" && case_ != "potentials")
            DUNE_THROW(Dune::InvalidStateException, "Unknown Problem.Case " << case_);

        youngsModulus_ = getParam<Scalar>("Problem.E");
        thickness_ = getParam<Scalar>("Problem.Thickness");
        poissonRatio_ = getParam<Scalar>("Problem.PoissonRatio");
        shearCorrectionFactor_ = getParam<Scalar>("Problem.ShearCorrectionFactor", 5.0/6.0);
        force_ = getParam<Scalar>("Problem.Force", 1.0);
        radius_ = getParam<Scalar>("Problem.Radius", 1.0);
        shearFraction_ = getParam<Scalar>("Problem.ShearFraction", 1.0)*thickness_*thickness_;
        phiAmplitude_ = getParam<Scalar>("Problem.PhiAmplitude", 1.0);
        psiAmplitude_ = getParam<Scalar>("Problem.PsiAmplitude", 1.0);
        phiHarmonic_ = getParam<Scalar>("Problem.PhiHarmonic", 0.0);
        bendingStiffness_ = youngsModulus_*thickness_*thickness_*thickness_/(12.0*(1.0 - poissonRatio_*poissonRatio_));
        shearStiffness_ = shearCorrectionFactor_*youngsModulus_*thickness_/(2.0*(1.0 + poissonRatio_));
        shearCompliance_ = getParam<bool>("Problem.KirchhoffLove", false) ? 0.0 : 1.0/shearStiffness_;

        CVFE::appendDirichletConstraints(*this,
            [&](const auto& fvGeometry, const auto&, const auto& localDof)
            {
                PrimaryVariables values(0.0);
                if (case_ != "potentials")
                    return values;
                const auto position = dofPosition_(fvGeometry, localDof);
                if constexpr (isRotation)
                {
                    const auto theta = exactRotation(position);
                    for (int d = 0; d < 2; ++d)
                        values[Indices::rotation0Idx + d] = theta[d];
                }
                if constexpr (isDeflection)
                    values[Indices::shearGradPotentialIdx] = potentials_(position)[0][0];
                return values;
            },
            constraints_);

        if constexpr (isCurlPotential)
        {
            const auto centre = case_ == "disk" ? GlobalPosition(0.0) : GlobalPosition(0.5);
            auto fvGeometry = localView(*gridGeometry);
            Scalar closest = std::numeric_limits<Scalar>::max();
            typename IndexTraits<GridView>::GridIndex pin = 0;
            GlobalPosition pinPosition(0.0);
            for (const auto& element : elements(gridGeometry->gridView()))
            {
                fvGeometry.bindElement(element);
                for (const auto& localDof : localDofs(fvGeometry))
                {
                    const auto distance = (dofPosition_(fvGeometry, localDof) - centre).two_norm();
                    if (distance < closest)
                    {
                        closest = distance;
                        pin = localDof.dofIndex();
                        pinPosition = dofPosition_(fvGeometry, localDof);
                    }
                }
            }
            ConstraintInfo info;
            info.setAll();
            PrimaryVariables pinValue(0.0);
            if (case_ == "potentials")
                pinValue[Indices::shearCurlPotentialIdx] = potentials_(pinPosition)[1][0];
            constraints_.push_back(ConstraintData{info, pinValue, pin});
        }
    }

    BoundaryTypes boundaryTypesAtPos(const GlobalPosition&) const
    {
        BoundaryTypes values;
        if constexpr (isCurlPotential)
            values.setAllFluxBoundary();
        return values;
    }

    NumEqVector sourceAtPos(const GlobalPosition& globalPos) const
    {
        NumEqVector source(0.0);
        if (case_ == "potentials")
        {
            const auto [phi, psi] = potentials_(globalPos);
            if constexpr (isDeflection)
                source[Indices::transverseBalanceEqIdx] = phi[3];
            if constexpr (isRotation)
            {
                const auto [f, g] = profiles_(globalPos);
                const GlobalPosition gradLaplacianW{ f[3]*g[0] + f[1]*g[2], f[2]*g[1] + f[0]*g[3] };
                const GlobalPosition gradPhi{ phi[1], phi[2] };
                const GlobalPosition gradPsi{ psi[1], psi[2] };
                // the Laplacians of the trigonometric parts are -2 pi^2 times those parts
                const auto k = -2.0*M_PI*M_PI;
                const auto eps = shearCompliance_;
                const auto nu = poissonRatio_;
                const GlobalPosition gradLaplacianPhi{ k*(gradPhi[0] - phiHarmonic_*globalPos[1]),
                                                       k*(gradPhi[1] - phiHarmonic_*globalPos[0]) };
                const GlobalPosition shear{ gradPhi[0] + gradPsi[1], gradPhi[1] - gradPsi[0] };
                const GlobalPosition jGradLaplacianPsi{ k*gradPsi[1], -k*gradPsi[0] };
                for (int d = 0; d < 2; ++d)
                    source[Indices::rotation0Idx + d] = bendingStiffness_*(gradLaplacianW[d] - eps*gradLaplacianPhi[d]
                                                        - eps*0.5*(1.0 - nu)*jGradLaplacianPsi[d]) + shear[d];
            }
            return source;
        }
        if (case_ != "manufactured")
        {
            if constexpr (isDeflection)
                source[Indices::transverseBalanceEqIdx] = force_;
            return source;
        }

        const auto [f, g] = profiles_(globalPos);
        if constexpr (isDeflection)
            source[Indices::transverseBalanceEqIdx] = shearStiffness_*shearFraction_*(f[2]*g[0] + f[0]*g[2]);
        if constexpr (isRotation)
        {
            const GlobalPosition gradLaplacian{ f[3]*g[0] + f[1]*g[2], f[2]*g[1] + f[0]*g[3] };
            const GlobalPosition gradient{ f[1]*g[0], f[0]*g[1] };
            for (int d = 0; d < 2; ++d)
                source[Indices::rotation0Idx + d] = bendingStiffness_*(1.0 - shearFraction_)*gradLaplacian[d]
                                                  + shearStiffness_*shearFraction_*gradient[d];
        }
        return source;
    }

    const std::vector<ConstraintData>& constraints() const
    { return constraints_; }

    Scalar D(const GlobalPosition&) const { return bendingStiffness_; }
    Scalar poissonRatio(const GlobalPosition&) const { return poissonRatio_; }
    Scalar shearCompliance(const GlobalPosition&) const { return shearCompliance_; }
    Scalar force() const { return force_; }
    const std::string& plateCase() const { return case_; }

    //! The exact deflection of the disk and of the manufactured squares
    Scalar exactDeflection(const GlobalPosition& globalPos) const
    {
        if (case_ == "manufactured" || case_ == "potentials")
        {
            const auto [f, g] = profiles_(globalPos);
            return f[0]*g[0];
        }
        if (case_ == "disk")
        {
            const auto R = radius_;
            const auto x = globalPos.two_norm()/R;
            const auto tR = thickness_/R;
            const auto shear = shearCompliance_ > 0.0 ? 8.0*tR*tR/(3.0*shearCorrectionFactor_*(1.0 - poissonRatio_)) : 0.0;
            return -force_*R*R*R*R/(64.0*bendingStiffness_)*(1.0 - x*x)*((1.0 - x*x) + shear);
        }
        DUNE_THROW(Dune::InvalidStateException, "No exact deflection for the case " << case_);
    }

    //! The exact rotation of the manufactured squares
    GlobalPosition exactRotation(const GlobalPosition& globalPos) const
    {
        const auto [f, g] = profiles_(globalPos);
        if (case_ == "manufactured")
            return { (1.0 - shearFraction_)*f[1]*g[0], (1.0 - shearFraction_)*f[0]*g[1] };
        if (case_ == "potentials")
        {
            const auto [phi, psi] = potentials_(globalPos);
            const GlobalPosition shear{ phi[1] + psi[2], phi[2] - psi[1] };
            return { f[1]*g[0] - shearCompliance_*shear[0], f[0]*g[1] - shearCompliance_*shear[1] };
        }
        DUNE_THROW(Dune::InvalidStateException, "No exact rotation for the case " << case_);
    }

    //! The exact shear gradient and shear curl potential of the case potentials
    std::array<Scalar, 2> exactPotentials(const GlobalPosition& globalPos) const
    {
        const auto [phi, psi] = potentials_(globalPos);
        return { phi[0], psi[0] };
    }

    const CouplingManager& couplingManager() const
    { return *couplingManager_; }

private:
    template<class FVElementGeometry, class LocalDof>
    static GlobalPosition dofPosition_(const FVElementGeometry& fvGeometry, const LocalDof& localDof)
    {
        if constexpr (requires { ipData(fvGeometry, localDof); })
            return ipData(fvGeometry, localDof).global();
        else
            return fvGeometry.elementGeometry().corner(localDof.index());
    }

    //! \f$ \varphi \f$ and \f$ \psi \f$ of the case potentials: value, gradient and Laplacian
    std::array<std::array<Scalar, 4>, 2> potentials_(const GlobalPosition& p) const
    {
        const auto sx = std::sin(M_PI*p[0]), cx = std::cos(M_PI*p[0]);
        const auto sy = std::sin(M_PI*p[1]), cy = std::cos(M_PI*p[1]);
        const auto a = phiAmplitude_, b = psiAmplitude_, c = phiHarmonic_;
        // the harmonic part c x y adds nothing to the Laplacian
        return {{ { a*sx*sy + c*p[0]*p[1], a*M_PI*cx*sy + c*p[1], a*M_PI*sx*cy + c*p[0], -2.0*M_PI*M_PI*a*sx*sy },
                  { b*cx*cy, -b*M_PI*sx*cy, -b*M_PI*cx*sy, -2.0*M_PI*M_PI*b*cx*cy } }};
    }

    //! \f$ x^2(1-x)^2 \f$ and its first three derivatives, in x and in y
    static std::array<std::array<Scalar, 4>, 2> profiles_(const GlobalPosition& p)
    {
        const auto profile = [](Scalar x) -> std::array<Scalar, 4>
        {
            return { x*x*(1.0 - x)*(1.0 - x),
                     2.0*x - 6.0*x*x + 4.0*x*x*x,
                     2.0 - 12.0*x + 12.0*x*x,
                     -12.0 + 24.0*x };
        };
        return { profile(p[0]), profile(p[1]) };
    }

    std::shared_ptr<CouplingManager> couplingManager_;
    std::string case_;
    Scalar youngsModulus_, thickness_, poissonRatio_, shearCorrectionFactor_, force_, radius_;
    Scalar shearFraction_, phiAmplitude_, phiHarmonic_, psiAmplitude_, bendingStiffness_, shearStiffness_, shearCompliance_;
    std::vector<ConstraintData> constraints_;
};

} // end namespace Dumux

#endif
