# Coupled Free Flow and Porous Medium Flow {#benchmark-ffpm-convergence}

Stokes or Navier-Stokes flow is coupled to Darcy flow across a common interface with suitable coupling conditions.
For all test cases analytical solutions are given such that convergence rates for the different schemes can be investigated.

![Free-flow and porous-medium equations in their subdomains and the coupling conditions on the interface](ffpm_convergence_setup.svg){html: width=80%}

Here $\boldsymbol{D}(\boldsymbol{v}) = \frac{1}{2}(\nabla\boldsymbol{v} + \nabla\boldsymbol{v}^T)$, and $\boldsymbol{n}$ points into the porous medium.
The last interface condition is the Beavers-Joseph (BJ) condition @cite BeaversJoseph1967; the Beavers-Joseph-Saffman (BJS)
condition @cite Saffman1971 drops $\boldsymbol{v}^\text{pm}\cdot\boldsymbol{t}$. Unless stated otherwise, $K = \mu = \alpha = 1$, the
BJS condition holds, and the source terms follow from the analytical solution.

**Boundary conditions.** All boundary values on the outer boundaries are taken from the analytical solution. In the free
flow, Dirichlet conditions prescribe the velocity $\boldsymbol{v}^\text{ff}$ and stress conditions the stress
$\left(2\mu\boldsymbol{D}(\boldsymbol{v}^\text{ff}) - p^\text{ff}\boldsymbol{I}\right)\boldsymbol{n}$. In the porous medium,
Dirichlet conditions prescribe the pressure $p^\text{pm}$ and flux conditions the normal Darcy flux
$\boldsymbol{v}^\text{pm}\cdot\boldsymbol{n}$. Each test case states which conditions apply where.

**Discretization schemes.** The staggered grid scheme couples to a cell-centered TPFA scheme in the porous medium, runs on `Dune::YaspGrid` and
implements only the BJS condition. All other schemes are control-volume finite element (CVFE) schemes with the
Lagrange spaces $\mathbb{P}_k$ of order $k$ on simplices (`Dune::ALUGrid`), $\mathbb{P}_{1+b}$ denoting the bubble-enriched
$\mathbb{P}_1$ space. The superscript states how the equations are tested: $\mathbb{P}^\text{fv}_k$ with a control volume for every degree
of freedom (Box scheme for $k = 1$), $\mathbb{P}^\text{fe}_k$ with the Galerkin method for every degree of freedom, and
$\mathbb{P}^\text{hy}_k$ hybrid, with control volumes for the vertex degrees of freedom and the Galerkin method for the
others. Since the CVFE schemes represent the porous-medium pressure by basis functions, interface quantities such as the
tangential Darcy velocity can be evaluated directly at the interface, which makes the BJ condition straightforward to realize; the TPFA scheme
provides only the normal fluxes over the faces. The labels give the spaces as velocity $\times$ free-flow pressure /
porous-medium pressure.
For the staggered grid scheme, each subdomain is discretized by a structured grid of $n \times n$ squares with uniform
refinement. For the CVFE schemes, each subdomain is discretized by a simplicial grid, which splits each square of this
grid into two triangles along the same diagonal, again with uniform refinement.

Run `python3 plot_results.py --cases <case>` in the build directory of the test to reproduce the results, and
`python3 regenerate_doc_images.py <top-level build directory>` to update the images.

## Beavers-Joseph Channel {#benchmark-ffpm-beavers-joseph}

A pressure gradient drives the flow in both subdomains @cite BeaversJoseph1967, with $p^\text{ff} = p^\text{pm} = 1 - x$,
$\boldsymbol{v}^\text{pm} = (K/\mu, 0)$ and $\boldsymbol{v}^\text{ff} = (u(y), 0)$ with

$$u(y) = u_\mathrm{slip} + \beta\left(u_\mathrm{slip} - u_t\right)(y - 1) - \frac{(y - 1)^2}{2}, \qquad u_\mathrm{slip} = \frac{1/2 + \beta u_t}{1 + \beta}, \qquad \beta = \frac{\alpha}{\sqrt{K}},$$

$u_t = K/\mu$ for BJ and $u_t = 0$ for BJS, $K = 10^{-2}$, and Dirichlet conditions on the outer boundaries.

![Velocity profiles near x = 0.5 and the absolute relative deviation from the analytical velocity at the cell centers; deviations below 1e-4 %, the resolution of the six significant digits of the output, are drawn at 1e-4 %](beaversjoseph_profile.svg){html: width=100%}

The figure shows the profiles on the coarsest grids, $40 \times 40$ cells per subdomain ($20 \times 20$ for
$\mathbb{P}^\text{hy}_{2}$). The orders below are the rates between consecutive grids of four grids up to $320 \times 320$
cells:

- $\mathbb{P}^\text{fv}_{1+b}$ and $\mathbb{P}^\text{hy}_{1+b}$: $\lVert \boldsymbol{v}^\text{ff}_h - \boldsymbol{v}^\text{ff} \rVert_{L^2(\Omega^\text{ff})}$ of order 2, $\lVert \boldsymbol{v}^\text{ff}_h - \boldsymbol{v}^\text{ff} \rVert_{H^1(\Omega^\text{ff})}$ of order 1, $\lVert p^\text{ff}_h - p^\text{ff} \rVert_{L^2(\Omega^\text{ff})}$ of order $1.5$ and $\lVert p^\text{pm}_h - p^\text{pm} \rVert_{L^2(\Omega^\text{pm})}$ of order 2.
- Staggered: order 2 in the discrete norm $\lVert \cdot \rVert_{L^2_h}$ at the degrees of freedom (see the convergence studies); $\lVert p^\text{ff}_h - p^\text{ff} \rVert_{L^2_h(\Omega^\text{ff})}$ ($1.83$ to $1.88$) is limited near the corners where Dirichlet walls meet.
- $\mathbb{P}^\text{hy}_{2}\times\mathbb{P}^\text{fv}_{1} / \mathbb{P}^\text{fv}_{1}$ reproduces the analytical solution exactly, which is why the other higher-order schemes are not considered here.
