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

## Convergence Studies {#benchmark-ffpm-convergence-studies}

The grids have $40 \times 40$ (staggered and $\mathbb{P}_{1+b}$), $20 \times 20$ ($\mathbb{P}_{2}$) and $10 \times 10$
($\mathbb{P}_{3}$) cells per subdomain and are refined three times. The figures show the errors on all four grids over
the largest element diameter $h$ of the free-flow grid. The tables give the largest and smallest error over the
four grids and the rate $\log(e_{3}/e_{4})/\log(h_{3}/h_{4})$ between the two finest grids only, not a mean over all
grids.

The staggered grid scheme gives its errors $e_i$ only at the degrees of freedom, the cell centers for the pressures
and the face centers for the velocity components, with control volumes $V_i$. Its rates, marked with \*, are
therefore those of the discrete norm $\lVert e \rVert_{L^2_h} = \left(\sum_i |V_i|\, e_i^2\right)^{1/2}$;
it has no $H^1$ errors, and its velocity converges with order 2 in $\lVert \cdot \rVert_{L^2_h}$ in all cases. The
figures show its pressure errors in this norm. They do not show the discretizations that reproduce the analytical
solution exactly, whose errors vanish up to round-off; the tables mark them as exact.

The hybrid $\mathbb{P}^\text{hy}_{3}$ velocity is paired with a $\mathbb{P}^\text{hy}_{3}$ porous-medium pressure: a
$\mathbb{P}^\text{hy}_{2}$ pressure converges only with order 2 in $L^2$, and through the interface conditions it limits the
free flow as well, to rates of 1.95 to 2.06 between the two finest grids in the Rybak, Navier-Stokes and second Shiue
cases; in the first Shiue example they still decrease (2.68 for the velocity, 2.51 for the pressure).

### Shiue Examples {#benchmark-ffpm-shiue}

Example 1 @cite Shiue2018, with Dirichlet conditions on the outer boundaries:

$$\boldsymbol{v}^\text{ff} = \begin{pmatrix} -\frac{1}{\pi}e^y\sin(\pi x) \\ (e^y - e)\cos(\pi x) \end{pmatrix}, \qquad p^\text{ff} = 2e^y\cos(\pi x), \qquad p^\text{pm} = (e^y - ye)\cos(\pi x).$$

![Convergence for Shiue example 1](ffpm_shiue1_convergence.svg){html: width=100%}

| Discretization | $\lVert \boldsymbol{v}^\text{ff}_h - \boldsymbol{v}^\text{ff} \rVert_{H^1(\Omega^\text{ff})}$ ||| $\lVert p^\text{ff}_h - p^\text{ff} \rVert_{L^2(\Omega^\text{ff})}$ ||| $\lVert p^\text{pm}_h - p^\text{pm} \rVert_{L^2(\Omega^\text{pm})}$ |||
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| | max | min | rate | max | min | rate | max | min | rate |
| staggered / TPFA | – | – | – | 1.6e-2\* | 4.0e-4\* | 1.83\* | 1.5e-4\* | 2.4e-6\* | 2.00\* |
| $\mathbb{P}^\text{fv}_{1+b}\times\mathbb{P}^\text{fv}_{1} / \mathbb{P}^\text{fv}_{1}$ | 2.1e-1 | 2.7e-2 | 1.00 | 4.6e-2 | 1.9e-3 | 1.52 | 2.4e-4 | 3.8e-6 | 2.00 |
| $\mathbb{P}^\text{hy}_{1+b}\times\mathbb{P}^\text{fv}_{1} / \mathbb{P}^\text{fv}_{1}$ | 2.1e-1 | 2.7e-2 | 1.00 | 5.2e-2 | 2.1e-3 | 1.52 | 2.4e-4 | 3.8e-6 | 2.00 |
| $\mathbb{P}^\text{hy}_{2}\times\mathbb{P}^\text{fv}_{1} / \mathbb{P}^\text{fv}_{1}$ | 9.8e-3 | 1.5e-4 | 2.00 | 1.4e-2 | 2.1e-4 | 2.00 | 9.8e-4 | 1.5e-5 | 2.00 |
| $\mathbb{P}^\text{fe}_{2}\times\mathbb{P}^\text{fv}_{1} / \mathbb{P}^\text{fv}_{1}$ | 9.4e-3 | 1.5e-4 | 2.00 | 8.1e-3 | 1.1e-4 | 2.01 | 9.7e-4 | 1.5e-5 | 2.00 |
| $\mathbb{P}^\text{fe}_{2}\times\mathbb{P}^\text{fe}_{1} / \mathbb{P}^\text{fe}_{1}$ | 9.3e-3 | 1.5e-4 | 2.00 | 7.5e-3 | 1.1e-4 | 2.00 | 1.1e-3 | 1.7e-5 | 2.00 |
| $\mathbb{P}^\text{hy}_{3}\times\mathbb{P}^\text{hy}_{2} / \mathbb{P}^\text{hy}_{3}$ | 1.2e-3 | 2.4e-6 | 3.00 | 1.3e-3 | 2.6e-6 | 3.00 | 2.4e-6 | 5.8e-10 | 4.00 |
| $\mathbb{P}^\text{fe}_{3}\times\mathbb{P}^\text{fe}_{2} / \mathbb{P}^\text{fe}_{3}$ | 1.2e-3 | 2.4e-6 | 3.00 | 1.3e-3 | 2.6e-6 | 3.00 | 2.3e-6 | 5.5e-10 | 4.00 |

Example 2, without sources, with stress and normal Darcy flux at $x = 0$ and Dirichlet conditions elsewhere:

$$\boldsymbol{v}^\text{ff} = \begin{pmatrix} (y - 1)^2 + x(y - 1) + 3x - 1 \\ x(x - 1) - \frac{1}{2}(y - 1)^2 - 3y + 1 \end{pmatrix}, \qquad p^\text{ff} = 2x + y - 1, \qquad p^\text{pm} = x(1 - x)(y - 1) + \frac{1}{3}(y - 1)^3 + 2x + 2y + 4.$$

![Convergence for Shiue example 2](ffpm_shiue2_convergence.svg){html: width=100%}

| Discretization | $\lVert \boldsymbol{v}^\text{ff}_h - \boldsymbol{v}^\text{ff} \rVert_{H^1(\Omega^\text{ff})}$ ||| $\lVert p^\text{ff}_h - p^\text{ff} \rVert_{L^2(\Omega^\text{ff})}$ ||| $\lVert p^\text{pm}_h - p^\text{pm} \rVert_{L^2(\Omega^\text{pm})}$ |||
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| | max | min | rate | max | min | rate | max | min | rate |
| staggered / TPFA | – | – | – | 1.5e-3\* | 3.0e-5\* | 1.89\* | 6.5e-5\* | 1.0e-6\* | 2.00\* |
| $\mathbb{P}^\text{fv}_{1+b}\times\mathbb{P}^\text{fv}_{1} / \mathbb{P}^\text{fv}_{1}$ | 2.9e-2 | 3.6e-3 | 1.00 | 3.7e-3 | 1.6e-4 | 1.50 | 8.3e-5 | 1.3e-6 | 2.00 |
| $\mathbb{P}^\text{hy}_{1+b}\times\mathbb{P}^\text{fv}_{1} / \mathbb{P}^\text{fv}_{1}$ | 2.9e-2 | 3.6e-3 | 1.00 | 4.3e-3 | 1.9e-4 | 1.50 | 8.3e-5 | 1.3e-6 | 2.00 |
| $\mathbb{P}^\text{hy}_{2}\times\mathbb{P}^\text{fv}_{1} / \mathbb{P}^\text{fv}_{1}$ | 1.1e-4 | 1.7e-6 | 1.99 | 9.9e-5 | 1.6e-6 | 2.00 | 2.5e-4 | 3.9e-6 | 2.00 |
| $\mathbb{P}^\text{fe}_{2}\times\mathbb{P}^\text{fv}_{1} / \mathbb{P}^\text{fv}_{1}$ | 1.1e-4 | 1.7e-6 | 2.00 | 9.9e-5 | 1.6e-6 | 2.00 | 2.5e-4 | 3.9e-6 | 2.00 |
| $\mathbb{P}^\text{fe}_{2}\times\mathbb{P}^\text{fe}_{1} / \mathbb{P}^\text{fe}_{1}$ | 1.4e-4 | 2.3e-6 | 2.00 | 1.2e-4 | 2.0e-6 | 2.00 | 2.7e-4 | 4.2e-6 | 2.00 |
| $\mathbb{P}^\text{hy}_{3}\times\mathbb{P}^\text{hy}_{2} / \mathbb{P}^\text{hy}_{3}$ | 2.6e-12 | 7.1e-14 | exact | 5.5e-12 | 1.3e-13 | exact | 3.7e-15 | 1.9e-15 | exact |
| $\mathbb{P}^\text{fe}_{3}\times\mathbb{P}^\text{fe}_{2} / \mathbb{P}^\text{fe}_{3}$ | 4.5e-13 | 5.1e-14 | exact | 3.1e-13 | 3.2e-14 | exact | 2.8e-15 | 1.5e-15 | exact |

- The staggered free-flow pressure is limited near the corners where Dirichlet walls meet.

### Rybak Case {#benchmark-ffpm-rybak}

The solution of Rybak et al. @cite Rybak2015, with $\beta_\text{BJ} = \alpha/\sqrt{K}$ for BJ and $\beta_\text{BJ} = 0$ for BJS:

$$\boldsymbol{v}^\text{ff} = \begin{pmatrix} -\cos(\pi x)\sin(\pi y) + \frac{\pi\beta_\text{BJ}}{2}(y - 1)(2 - y)\cos(\pi x) \\ \sin(\pi x)\cos(\pi y) \end{pmatrix}, \qquad p^\text{ff} = \frac{1}{2}y\sin(\pi x), \qquad p^\text{pm} = \frac{1}{2}y^2\sin(\pi x).$$

With BJS, all outer boundaries have the stress and the normal Darcy flux:

![Convergence for the Rybak case with the BJS condition](ffpm_rybak_convergence.svg){html: width=100%}

| Discretization | $\lVert \boldsymbol{v}^\text{ff}_h - \boldsymbol{v}^\text{ff} \rVert_{H^1(\Omega^\text{ff})}$ ||| $\lVert p^\text{ff}_h - p^\text{ff} \rVert_{L^2(\Omega^\text{ff})}$ ||| $\lVert p^\text{pm}_h - p^\text{pm} \rVert_{L^2(\Omega^\text{pm})}$ |||
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| | max | min | rate | max | min | rate | max | min | rate |
| staggered / TPFA | – | – | – | 8.1e-5\* | 1.3e-6\* | 2.00\* | 3.2e-5\* | 5.0e-7\* | 2.00\* |
| $\mathbb{P}^\text{fv}_{1+b}\times\mathbb{P}^\text{fv}_{1} / \mathbb{P}^\text{fv}_{1}$ | 1.2e-1 | 1.5e-2 | 1.00 | 1.4e-2 | 6.0e-4 | 1.51 | 8.3e-4 | 1.3e-5 | 2.00 |
| $\mathbb{P}^\text{hy}_{1+b}\times\mathbb{P}^\text{fv}_{1} / \mathbb{P}^\text{fv}_{1}$ | 1.2e-1 | 1.5e-2 | 1.00 | 2.0e-2 | 8.7e-4 | 1.50 | 9.4e-4 | 1.5e-5 | 2.00 |
| $\mathbb{P}^\text{hy}_{2}\times\mathbb{P}^\text{fv}_{1} / \mathbb{P}^\text{fv}_{1}$ | 3.8e-1 | 5.9e-3 | 2.00 | 8.1e-3 | 1.3e-4 | 1.99 | 8.7e-3 | 1.4e-4 | 2.00 |
| $\mathbb{P}^\text{fe}_{2}\times\mathbb{P}^\text{fv}_{1} / \mathbb{P}^\text{fv}_{1}$ | 9.3e-3 | 1.5e-4 | 2.00 | 6.6e-4 | 1.0e-5 | 2.00 | 5.6e-4 | 8.8e-6 | 2.00 |
| $\mathbb{P}^\text{fe}_{2}\times\mathbb{P}^\text{fe}_{1} / \mathbb{P}^\text{fe}_{1}$ | 8.8e-3 | 1.4e-4 | 2.00 | 7.4e-4 | 1.1e-5 | 2.00 | 6.5e-4 | 1.0e-5 | 2.00 |
| $\mathbb{P}^\text{hy}_{3}\times\mathbb{P}^\text{hy}_{2} / \mathbb{P}^\text{hy}_{3}$ | 1.5e-3 | 2.3e-6 | 3.02 | 1.2e-4 | 2.0e-7 | 3.02 | 2.1e-5 | 5.3e-9 | 4.00 |
| $\mathbb{P}^\text{fe}_{3}\times\mathbb{P}^\text{fe}_{2} / \mathbb{P}^\text{fe}_{3}$ | 1.2e-3 | 2.3e-6 | 3.00 | 1.1e-4 | 2.0e-7 | 3.00 | 1.1e-6 | 2.7e-10 | 4.00 |

With BJ, all outer boundaries have Dirichlet conditions:

![Convergence for the Rybak case with the BJ condition](ffpm_rybak_bj_convergence.svg){html: width=100%}

| Discretization | $\lVert \boldsymbol{v}^\text{ff}_h - \boldsymbol{v}^\text{ff} \rVert_{H^1(\Omega^\text{ff})}$ ||| $\lVert p^\text{ff}_h - p^\text{ff} \rVert_{L^2(\Omega^\text{ff})}$ ||| $\lVert p^\text{pm}_h - p^\text{pm} \rVert_{L^2(\Omega^\text{pm})}$ |||
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| | max | min | rate | max | min | rate | max | min | rate |
| $\mathbb{P}^\text{fv}_{1+b}\times\mathbb{P}^\text{fv}_{1} / \mathbb{P}^\text{fv}_{1}$ | 1.4e-1 | 1.8e-2 | 1.00 | 1.8e-2 | 7.4e-4 | 1.51 | 2.3e-4 | 3.5e-6 | 2.00 |
| $\mathbb{P}^\text{hy}_{1+b}\times\mathbb{P}^\text{fv}_{1} / \mathbb{P}^\text{fv}_{1}$ | 1.4e-1 | 1.8e-2 | 1.00 | 2.5e-2 | 1.1e-3 | 1.51 | 2.3e-4 | 3.5e-6 | 2.00 |
| $\mathbb{P}^\text{hy}_{2}\times\mathbb{P}^\text{fv}_{1} / \mathbb{P}^\text{fv}_{1}$ | 1.1e-2 | 1.7e-4 | 2.00 | 1.5e-2 | 2.5e-4 | 1.99 | 5.5e-4 | 8.6e-6 | 2.00 |
| $\mathbb{P}^\text{fe}_{2}\times\mathbb{P}^\text{fv}_{1} / \mathbb{P}^\text{fv}_{1}$ | 9.2e-3 | 1.4e-4 | 2.00 | 1.6e-3 | 2.2e-5 | 2.02 | 5.6e-4 | 8.8e-6 | 2.00 |
| $\mathbb{P}^\text{fe}_{2}\times\mathbb{P}^\text{fe}_{1} / \mathbb{P}^\text{fe}_{1}$ | 9.2e-3 | 1.4e-4 | 2.00 | 1.9e-3 | 2.8e-5 | 2.01 | 7.1e-4 | 1.1e-5 | 2.00 |
| $\mathbb{P}^\text{hy}_{3}\times\mathbb{P}^\text{hy}_{2} / \mathbb{P}^\text{hy}_{3}$ | 1.4e-3 | 2.7e-6 | 3.00 | 3.3e-4 | 2.9e-7 | 3.31 | 1.2e-6 | 3.0e-10 | 4.00 |
| $\mathbb{P}^\text{fe}_{3}\times\mathbb{P}^\text{fe}_{2} / \mathbb{P}^\text{fe}_{3}$ | 1.4e-3 | 2.7e-6 | 3.00 | 4.1e-4 | 3.4e-7 | 3.36 | 1.1e-6 | 2.7e-10 | 4.00 |

- With stress on all outer free-flow boundaries, a rigid rotation of the free flow is held only by the Darcy flux; it gives $\mathbb{P}^\text{hy}_{2}\times\mathbb{P}^\text{fv}_{1} / \mathbb{P}^\text{fv}_{1}$ $40$ times the $\lVert \boldsymbol{v}^\text{ff}_h - \boldsymbol{v}^\text{ff} \rVert_{H^1(\Omega^\text{ff})}$ of $\mathbb{P}^\text{fe}_{2}\times\mathbb{P}^\text{fv}_{1} / \mathbb{P}^\text{fv}_{1}$.
- The hybrid pressure errors are up to $15$ times larger than the finite element ones in the $L^2$ norms: a smooth error, visible because the pressure is small compared with the viscous force.
- With BJ, the slip condition uses the discrete Darcy velocity $-\frac{\boldsymbol{K}}{\mu}\nabla p^\text{pm}_h$, which a $\mathbb{P}_1$ pressure gives only to first order; the tabulated norms still converge with the orders of the free-flow spaces.

### Navier-Stokes Flow {#benchmark-ffpm-navier-stokes}

The solution of Schneider et al. @cite Schneider2020 with $\rho = 1$ and $\boldsymbol{K} = \mathrm{diag}(1, e^{-2})$, with stress and
normal Darcy flux at $x = 0$ and Dirichlet conditions elsewhere; the slip condition uses the unsymmetrized velocity gradient.
The momentum equation and the stress on the outer boundaries contain the convective flux
$\rho\boldsymbol{v}^\text{ff}\left(\boldsymbol{v}^\text{ff}\right)^T$:

$$\boldsymbol{v}^\text{ff} = \begin{pmatrix} y \\ -y\sin(\pi x) \end{pmatrix}, \qquad p^\text{ff} = -y^2\sin^2(\pi x), \qquad p^\text{pm} = \left(e^{y + 1} + 2 - e^2\right)\sin(\pi x).$$

![Convergence for the Navier-Stokes case](ffpm_navierstokes_convergence.svg){html: width=100%}

| Discretization | $\lVert \boldsymbol{v}^\text{ff}_h - \boldsymbol{v}^\text{ff} \rVert_{H^1(\Omega^\text{ff})}$ ||| $\lVert p^\text{ff}_h - p^\text{ff} \rVert_{L^2(\Omega^\text{ff})}$ ||| $\lVert p^\text{pm}_h - p^\text{pm} \rVert_{L^2(\Omega^\text{pm})}$ |||
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| | max | min | rate | max | min | rate | max | min | rate |
| staggered / TPFA | – | – | – | 1.6e-3\* | 2.5e-5\* | 2.00\* | 5.8e-4\* | 9.1e-6\* | 2.00\* |
| $\mathbb{P}^\text{fv}_{1+b}\times\mathbb{P}^\text{fv}_{1} / \mathbb{P}^\text{fv}_{1}$ | 7.8e-2 | 9.8e-3 | 1.00 | 1.0e-2 | 4.2e-4 | 1.52 | 1.3e-3 | 2.0e-5 | 2.00 |
| $\mathbb{P}^\text{hy}_{1+b}\times\mathbb{P}^\text{fv}_{1} / \mathbb{P}^\text{fv}_{1}$ | 7.9e-2 | 9.8e-3 | 1.00 | 1.1e-2 | 4.5e-4 | 1.52 | 1.3e-3 | 2.0e-5 | 2.00 |
| $\mathbb{P}^\text{hy}_{2}\times\mathbb{P}^\text{fv}_{1} / \mathbb{P}^\text{fv}_{1}$ | 6.1e-3 | 9.8e-5 | 2.00 | 9.9e-3 | 1.5e-4 | 2.00 | 4.9e-3 | 7.7e-5 | 2.00 |
| $\mathbb{P}^\text{fe}_{2}\times\mathbb{P}^\text{fv}_{1} / \mathbb{P}^\text{fv}_{1}$ | 5.7e-3 | 9.2e-5 | 2.00 | 7.7e-3 | 1.2e-4 | 2.00 | 4.9e-3 | 7.7e-5 | 2.00 |
| $\mathbb{P}^\text{fe}_{2}\times\mathbb{P}^\text{fe}_{1} / \mathbb{P}^\text{fe}_{1}$ | 6.3e-3 | 1.0e-4 | 2.00 | 7.5e-3 | 1.2e-4 | 2.00 | 6.2e-3 | 9.8e-5 | 2.00 |
| $\mathbb{P}^\text{hy}_{3}\times\mathbb{P}^\text{hy}_{2} / \mathbb{P}^\text{hy}_{3}$ | 6.3e-4 | 1.3e-6 | 2.99 | 1.3e-3 | 2.6e-6 | 3.00 | 1.0e-5 | 2.5e-9 | 3.99 |
| $\mathbb{P}^\text{fe}_{3}\times\mathbb{P}^\text{fe}_{2} / \mathbb{P}^\text{fe}_{3}$ | 6.1e-4 | 1.3e-6 | 2.99 | 1.2e-3 | 2.6e-6 | 2.99 | 9.2e-6 | 2.2e-9 | 4.01 |

- The control-volume finite element schemes use `Flux.InterpolateMomentum = true`; with the default, which weights the momenta at the degrees of freedom of both sides with `Flux.UpwindWeight` (0.5 here), $\mathbb{P}^\text{hy}_{3}$ converges with order 2 only.
