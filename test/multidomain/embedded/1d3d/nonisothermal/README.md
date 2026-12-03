# Benchmark: Wellbore Heat Transport (1D–3D Embedded) {#benchmark-wellbore-heat-transport}

## Heat Transport in a Fluid-Filled Wellbore Embedded in Rock

**Problem Description**

The benchmark considers non-isothermal single-phase flow in a vertical wellbore. The wellbore
represents a borehole heat exchanger with a grouted pipe and is embedded as a 1D line in a 3D
rock domain. Cold water is injected at the top of the pipe, gains heat from the surrounding warm
rock as it flows downward, and leaves the pipe at the bottom. Flow is driven by the pressure
gradient; gravity is neglected. The quantities of interest are the outlet temperature over time
and the fluid temperature profile along the pipe at the final simulation time.

The setup is based on the
[wellbore heat transport benchmark](https://www.opengeosys.org/6.5.9/docs/benchmarks/heat-transport-bhe/pipe_flow_ebhe/)
of OpenGeoSys (OGS). The DuMux implementation is compared with an analytical reference solution
for the benchmark problem without axial heat conduction (`analyticalsolution.hh`; see
Analytical Reference Solution). The OGS numerical results are included in the test
(`ogs_solution.py`), allowing the DuMux results, OGS results and analytical reference to be
compared in the same plots.

Two methods for coupling the 1D wellbore to the 3D rock domain are compared: surface coupling
and kernel coupling (see @ref EmbeddedCoupling). Both methods use the same `main.cc`. They
differ in where the rock temperature for the exchange is evaluated, in how the exchange is
distributed in the rock domain, and in the rock grid. The convergence study shows that, at
refinement 3, both methods closely approach the embedded analytical reference (Figure 3) and
agree with each other (Figures 1 and 2).

**Model**

The 1D pipe domain $\Lambda$ uses the non-isothermal one-phase model (@ref OnePModel with
@ref NIModel), i.e. a mass and an energy balance. With gravity switched off they read

$$\frac{\partial (\phi \varrho_f)}{\partial t}
- \nabla\cdot\left(\varrho_f \frac{\mathbf{K}}{\mu_f}\nabla p\right) = q_m$$

$$\frac{\partial (\phi \varrho_f u_f)}{\partial t}
- \nabla\cdot\left(\varrho_f h_f \frac{\mathbf{K}}{\mu_f}\nabla p\right)
- \nabla\cdot\left(\lambda_f\nabla T\right) = q_e$$

Here, $u_f$ and $h_f$ are the specific internal energy and enthalpy of the fluid, respectively.
The terms $q_m$ and $q_e$ denote mass and energy sources. There is no mass exchange between the
domains ($q_m = 0$); the energy source $q_e$ contains the coupling term $q_h$. The
one-dimensional pipe equations are scaled by the pipe cross-sectional area $\pi r_i^2$ to
represent the corresponding quantities per unit wellbore length. The pipe is represented as a
porous medium with porosity $\phi = 1$, so storage and heat conduction are attributed to the
fluid only. The Hagen–Poiseuille-equivalent permeability $\mathbf{K} = r_i^2/8$
(`spatialparams_well.hh`) makes the Darcy flux equivalent to laminar pipe flow.

The 3D rock domain $\Omega$ is impermeable, so heat is transported by conduction only. It uses
the energy balance of a solid (@ref SolidEnergyModel)

$$\frac{\partial (\varrho_s c_s T)}{\partial t} - \nabla\cdot\left(\lambda_s\nabla T\right) = -q_e$$

The source $-q_e$ represents the same coupling exchange term with the opposite sign, ensuring
that energy transferred from the pipe is added to the rock. Storage and conduction are scaled by
the solid fraction $1 - \phi$. For the impermeable rock, $\phi = 0$, so this factor is one
(`spatialparams_rock.hh`).

**Coupling**

The two domains exchange energy but not mass. At each integration point of the 1D–3D coupling,
the energy exchange per unit wellbore length is evaluated as follows
(`exchangefluxcalculator.hh`):

$$q_h = 2\pi r_o\, U_o\, \left(T_\Lambda - T_\Omega\right)\, \Xi\ \qquad [\mathrm{W/m}]$$

Here, $T_\Lambda$ is the pipe-fluid temperature and $T_\Omega$ is the rock temperature
evaluated by the coupling method. The factor $\Xi$ is a correction applied only in the kernel
coupling. The effective heat transfer coefficient $U_o$ combines the convective resistance
between the fluid and the pipe wall with the conductive resistance of the pipe wall and grout.
Both resistances are expressed with respect to the outer radius $r_o$:

$$\frac{1}{U_o} = \frac{r_o}{r_i\, h_c} + \frac{r_o \ln(r_o/r_i)}{\lambda_{pg}},
\qquad h_c = \frac{\lambda_f\, \mathrm{Nu}}{2 r_i}$$

where $h_c$ is the convective heat transfer coefficient of the pipe flow.

For the benchmark flow rate, the pipe Reynolds number is $\mathrm{Re} \approx 865$,
which corresponds to laminar flow. The Nusselt number for fully developed laminar flow with
constant wall heat flux, $\mathrm{Nu} = 4.364$, is therefore used. The parameter
$\lambda_{pg} = 0.962\ \mathrm{W/(m\,K)}$
(`MixedDimension.PipeWallThermalConductivity`) is an equivalent conductivity for the pipe wall
and grout annulus. It is chosen so that the resulting radial resistance,
$\ln(r_o/r_i)/\lambda_{pg}$, equals the sum of the pipe-wall and grout resistances in
the OGS setup, $\ln(r_{po}/r_i)/\lambda_{pi} + \ln(r_o/r_{po})/\lambda_g$, where
$r_{po} = r_i + t_{pi}$ is the outer pipe radius.

The coupling method is selected at compile time by the definition `COUPLINGMODE`
(`properties.hh`); the coupling manager (`wellborecouplingmanager.hh`) extends
@ref Dumux::Embedded1d3dCouplingManager by an `innerRadius()` accessor.

- *Surface coupling* (`Embedded1d3dCouplingMode::Surface`): the exchange term of each 1D
  integration point is carried by `MixedDimension.NumCircleSegments` point sources placed on
  the borehole circumference of radius $r_o$. The rock temperature $T_\Omega$ is the average
  over these points, and each point source puts its share of the exchange term into the rock
  cell it falls into. The benchmark uses 400 segments.
- *Kernel coupling* (`Embedded1d3dCouplingMode::Kernel`): the rock temperature $T_\Omega$ is
  evaluated at the wellbore centreline. The exchange term is distributed in the rock over a
  kernel support of width $w = 2 r_o = 0.28\ \mathrm{m}$
  (`MixedDimension.KernelWidthFactor = 2`) around the wellbore (`problem_rock.hh`, `source()`);
  the kernel weights are integrated by the coupling manager with
  `MixedDimension.KernelIntegrationCRL = 0.001`.
  Since the rock temperature seen by the coupling is then not the temperature at the borehole
  wall, the exchange term is scaled such that it matches the radially symmetric steady
  solution around the wellbore @cite Koch2020 :

  $$\Xi = \begin{cases}
  \left[1 + \theta\left(\dfrac{d^2}{2w^2} + \ln\dfrac{w}{r_o} - \dfrac{1}{2}\right)\right]^{-1}
  & d \leq w \\[4pt]
  \left[1 + \theta \ln\dfrac{d}{r_o}\right]^{-1} & d > w
  \end{cases}, \qquad
  \theta = \frac{r_o U_o}{\lambda_s}$$

  where $d$ is the average distance between the wellbore segment and the rock cell
  (`ExchangeFluxCalculator::energyFluxScalingFactor`). This scaling assumes a steady radial
  temperature profile within the kernel support. The simulated period is short, so the rock
  around the wellbore does not reach a steady state. The kernel width is therefore chosen small
  to keep the error of this assumption minimal.

**Parameters**

| Parameter | Symbol | Value | Unit |
|-----------|--------|-------|------|
| Borehole length | $L$ | 30 | m |
| Pipe inner radius | $r_i$ | 0.12913 | m |
| Borehole (outer) radius | $r_o$ | 0.14 | m |
| Pipe wall thickness | $t_{pi}$ | 0.00587 | m |
| Volumetric flow rate | $q$ | $2\times10^{-4}$ | m³/s |
| Inlet temperature | $T_\mathrm{in}$ | 20 | °C |
| Undisturbed rock temperature | $T_{s,0}$ | 55 | °C |
| Fluid density | $\varrho_f$ | 1000 | kg/m³ |
| Fluid heat capacity | $c_{p,f}$ | 4190 | J/(kg·K) |
| Fluid dynamic viscosity | $\mu_f$ | $1.14\times10^{-3}$ | Pa·s |
| Fluid thermal conductivity | $\lambda_f$ | 0.59 | W/(m·K) |
| Rock density | $\varrho_s$ | 1800 | kg/m³ |
| Rock heat capacity | $c_s$ | 1778 | J/(kg·K) |
| Rock thermal conductivity | $\lambda_s$ | 2.78018 | W/(m·K) |
| Pipe wall thermal conductivity | $\lambda_{pi}$ | 1.3 | W/(m·K) |
| Grout thermal conductivity | $\lambda_g$ | 0.73 | W/(m·K) |
| Equivalent conductivity of pipe wall and grout | $\lambda_{pg}$ | 0.962 | W/(m·K) |
| Simulation time | $t_\mathrm{end}$ | 5 | d |

The fluid properties are constant (`[Component]` in `params.input`), matching the OGS benchmark
setup. The radii are read per element from the parameters of `grids/pipe.dgf`.

**Analytical Reference Solution**

The reference solution implemented in `analyticalsolution.hh` is the exact solution of the
benchmark problem under three simplifying assumptions, evaluated with a numerical inversion of
the Laplace transform. These assumptions remove axial heat conduction and reduce the rock
problem to independent radial heat-transfer problems at each depth. The resulting solution
retains transient heat storage in both the fluid and the rock.

1. *Negligible axial heat conduction in the fluid and rock.* Heat is transported along the
   wellbore by advection in the fluid and radially by conduction in the rock. The temperature
   difference between fluid and rock decays along the wellbore over a characteristic length of
   approximately $L_c = 200\ \mathrm{m}$. The ratio of axial fluid conduction to fluid
   advection is then of order $\alpha_f/(v L_c) \approx 2\cdot 10^{-7}$. The ratio of axial to
   radial rock conduction is of order $(\delta/L_c)^2 \approx 9\cdot 10^{-6}$, where
   $\delta = \sqrt{\alpha_s t_\mathrm{end}} = 0.61\ \mathrm{m}$ is the rock thermal
   penetration depth at the final time. Here, $\alpha_f$ and $\alpha_s$ are the thermal
   diffusivities of the fluid and rock, respectively.
2. *Radially infinite rock.* The rock is treated as radially unbounded, with
   $T_s \to T_{s,0}$ as $r \to \infty$. In the numerical model, the lateral boundaries are
   located 5 m from the wellbore, approximately eight thermal penetration depths away at the
   final simulation time. They therefore approximate the far-field condition over the simulated
   period (see Setup below).
3. *Plug flow and constant heat transfer coefficient.* The fluid velocity is uniform and
   equal to the cross-sectional mean, $v = q/(\pi r_i^2)$. The effective heat transfer
   coefficient $U_o$ is constant, as in the numerical model.

*Problem formulation.* With axial conduction neglected, each depth position is coupled to
the rock only through radial heat transfer. Define $\ell = -z$ as the distance measured downward
from the inlet, so that $0 \le \ell \le L$. Let $T_f(\ell,t)$ denote the fluid temperature,
$T_s(r,\ell,t)$ the rock temperature at radial distance $r$ from the wellbore axis, and
$T_w = T_s(r_o,\ell,t)$ the rock temperature at the wellbore wall. The corresponding fluid and
rock energy balances are

$$\varrho_f c_{p,f}\,\pi r_i^2\,\frac{\partial T_f}{\partial t} + q\,\varrho_f c_{p,f}\,\frac{\partial T_f}{\partial \ell} = -q_h, \qquad q_h = \frac{T_f - T_w}{R_U}, \qquad R_U = \frac{1}{2\pi r_o U_o},$$

$$\frac{\partial T_s}{\partial t} = \frac{\alpha_s}{r}\frac{\partial}{\partial r}\left(r\frac{\partial T_s}{\partial r}\right).$$

Here, $q$ is the volumetric flow rate and $q_h$ is the heat-transfer rate per unit wellbore
length, defined as positive from the fluid to the rock. The resistance $R_U$ represents the
combined fluid-side convective, pipe-wall and grout resistances per unit length. Two treatments
of the region inside the outer radius, $r < r_o$, are considered:

- *(a) Benchmark:* pipe wall and grout are resistances without heat capacity (they enter
  $U_o$), and the rock occupies $r \ge r_o$ only. The exchange enters the rock through the flux
  condition $-2\pi r_o \lambda_s\,\partial T_s/\partial r = q_h$ at $r = r_o$.
- *(b) Embedded:* the rock also occupies $r < r_o$, because the 3D rock domain of the 1D–3D
  model covers the borehole volume. The exchange is a source distributed on the circle
  $r = r_o$, as in the surface coupling.

Initially, the fluid is at the injection temperature $T_\mathrm{in}$ and the rock is at
its undisturbed temperature $T_{s,0}$. The inlet temperature is held at
$T_f(0,t) = T_\mathrm{in}$, while the far-field rock temperature satisfies
$T_s \to T_{s,0}$ as $r \to \infty$.

*Solution in the Laplace domain.* Apply the Laplace transform in time,
$\hat T(\sigma) = \int_0^\infty T(t)\, e^{-\sigma t}\, \mathrm{d}t$. It converts each time
derivative according to $\partial T/\partial t \mapsto \sigma \hat T - T(0)$ and removes the
explicit time dependence from the governing equations. Subtracting the transformed initial rock
temperature, $T_{s,0}/\sigma$, gives the following equation for the transformed rock
temperature change:

$$\frac{1}{r}\frac{\mathrm{d}}{\mathrm{d}r}\left(r\frac{\mathrm{d}}{\mathrm{d}r}\left(\hat T_s - \frac{T_{s,0}}{\sigma}\right)\right) - \frac{\sigma}{\alpha_s}\left(\hat T_s - \frac{T_{s,0}}{\sigma}\right) = 0.$$

This is the modified Bessel equation of order zero, with independent variable
$r\sqrt{\sigma/\alpha_s}$. Dividing the transformed fluid balance by
$q\varrho_f c_{p,f}$ gives

$$\frac{1}{v}\left(\sigma \hat T_f - T_\mathrm{in}\right) + \frac{\mathrm{d}\hat T_f}{\mathrm{d}\ell} = -\frac{\hat q_h}{q\varrho_f c_{p,f}} .$$

*Rock solution.* The far-field condition requires the solution outside $r_o$ to decay as
$r \to \infty$, which selects the modified Bessel function $K_0$. For variant (b), the solution
inside the circle must remain finite at the axis, which selects $I_0$:

$$\hat T_s - \frac{T_{s,0}}{\sigma} = \begin{cases} A\, K_0\bigl(r\sqrt{\sigma/\alpha_s}\bigr), & r \ge r_o, \quad \text{(a), (b)},\\[1ex] B\, I_0\bigl(r\sqrt{\sigma/\alpha_s}\bigr), & r < r_o, \quad \text{(b)}. \end{cases}$$

The constants $A$ and $B$ are determined by the conditions at $r = r_o$. In variant (a), the
radial conductive flux balances the imposed exchange flux $\hat q_h$. In variant (b),
temperature is continuous across the circle and the radial heat flow jumps by $\hat q_h$, the
source distributed on the circle. Evaluating the resulting solution at the wall gives, for both
variants,

$$\hat T_w - \frac{T_{s,0}}{\sigma} = R_s(\sigma)\, \hat q_h, \qquad
R_s(\sigma) = \begin{cases} \dfrac{K_0(\rho)}{2\pi\lambda_s\, \rho\, K_1(\rho)} & \text{(a)},\\[2ex] \dfrac{I_0(\rho)\, K_0(\rho)}{2\pi\lambda_s} & \text{(b)}, \end{cases} \qquad \rho = r_o\sqrt{\sigma/\alpha_s}.$$

The function $R_s(\sigma)$ is the Laplace-domain transient thermal resistance of the rock per
unit wellbore length. For variant (b), it is the transformed temperature on a circle of radius
$r_o$ that carries a unit source per unit length in an infinite medium. The two expressions
differ because variant (a) excludes the borehole interior from the rock domain, whereas
variant (b) includes it.

*Fluid solution.* The wall temperature can now be eliminated using the pipe-and-grout
resistance relation, $\hat q_h = (\hat T_f - \hat T_w)/R_U$. Combining this relation with
the rock response, $\hat T_w - T_{s,0}/\sigma = R_s\hat q_h$, yields
$\hat q_h = (\hat T_f - T_{s,0}/\sigma)/(R_U + R_s)$. Substitution into the transformed
fluid balance gives a first-order ordinary differential equation in $\ell$. Define

$$\kappa(\sigma) = \frac{1}{q\varrho_f c_{p,f}\,\bigl(R_U + R_s(\sigma)\bigr)}.$$

The quantity $\kappa(\sigma)$ is the inverse characteristic length over which the fluid-to-rock
temperature difference decays along the wellbore in the Laplace domain. With
$\Delta T = T_\mathrm{in} - T_{s,0}$, the equation becomes

$$\frac{\mathrm{d}\hat T_f}{\mathrm{d}\ell} = -\left(\frac{\sigma}{v} + \kappa\right)\left(\hat T_f - \frac{T_{s,0}}{\sigma}\right) + \frac{\Delta T}{v}, \qquad \hat T_f(0,\sigma) = \frac{T_\mathrm{in}}{\sigma}.$$

The coefficients are independent of $\ell$, so this equation can be solved directly using the
inlet condition $\hat T_f(0,\sigma) = T_\mathrm{in}/\sigma$. The resulting
Laplace-domain fluid temperature is

$$\hat T_f(\ell,\sigma) = \frac{T_{s,0}}{\sigma} + \frac{\Delta T}{\sigma + v\kappa} + \Delta T\left(\frac{1}{\sigma} - \frac{1}{\sigma + v\kappa}\right) e^{-\kappa\ell}\, e^{-\sigma\ell/v}.$$

*Back transformation.* The factor $e^{-\sigma\ell/v}$ represents a delay by the fluid
travel time from the inlet to position $\ell$, $\tau(\ell) = \ell/v$. Applying the time-shift
theorem gives

$$T_f(\ell,t) = T_{s,0} + \Delta T\, \mathcal{L}^{-1}\!\left[\frac{1}{\sigma + v\kappa}\right]\!(t) + H(t-\tau)\, \Delta T\, \mathcal{L}^{-1}\!\left[\left(\frac{1}{\sigma} - \frac{1}{\sigma + v\kappa}\right)e^{-\kappa\ell}\right]\!(t-\tau).$$

Here, $H$ is the Heaviside step function. The solution separates the response of the fluid
initially present in the pipe from the response to the injected water. Before the inlet water
reaches a given position ($t < \tau$), the local fluid consists of the initial pipe content and
is heated in place; consequently, its temperature is independent of $\ell$. At $t = \tau$,
the first injected water reaches that position. At the outlet, the arrival time is
$\tau(L) = \pi r_i^2 L/q = 2.18\ \mathrm{h}$. At this time, the outlet temperature
reaches its maximum; afterwards, the injected water replaces the pipe content that was heated
in place and the outlet temperature decreases.

The two inverse Laplace transforms are evaluated numerically using the fixed Talbot method
@cite AbateValko2004 with 24 nodes. The implementation is checked against transforms with known
inverse functions, including an exponential, the complementary error function and the
exponential integral associated with the line-source solution. In these tests, the numerical
inversion reproduces the known inverse with a relative error of $10^{-12}$ in double precision.
An independent finite-volume solution of the same radial problem provides a further check. It
uses second-order spatial discretization in $\ell$ and $r$, second-order backward differentiation
in time, and the far-field boundary condition $T_s = T_{s,0}$ at $r = 5\ \mathrm{m}$. The
finite-volume and Laplace-domain solutions differ by at most
$4\cdot 10^{-5}\ {}^\circ\mathrm{C}$ at the outlet for $t \ge 8\ \mathrm{h}$ and
$2\cdot 10^{-5}\ {}^\circ\mathrm{C}$ along the wellbore at $t = 5\ \mathrm{d}$.

*Reference values.* Outlet temperature in °C:

| Variant | $t = \tau(L) = 2.18$ h | 4 h | 8 h | 1 d | 2 d | 5 d |
|---|---|---|---|---|---|---|
| (a) benchmark | 27.029 | 26.558 | 26.112 | 25.460 | 25.084 | 24.635 |
| (b) embedded | 27.395 | 26.969 | 26.436 | 25.605 | 25.159 | 24.665 |

Variant (b) is the analytical solution of the continuous embedded problem represented by the
surface coupling. Its numerical error should therefore decrease towards zero under spatial and
temporal refinement, provided the discretization remains consistent and stable. The kernel
coupling instead evaluates the exchange using the 3D rock temperature at the wellbore
centreline and applies the correction factor $\Xi$. This factor is derived from a steady radial
temperature profile. Because the simulated rock temperature is transient, the steady-state
correction introduces an additional modelling approximation. Its effect is expected to be most
pronounced at early times, before the thermal front has extended across the kernel support.

The difference between variants (a) and (b) quantifies the modelling effect of embedding the
wellbore in the 3D rock domain. In variant (b), the rock occupying the borehole volume is
initially at $T_{s,0}$ and can store heat; in the original benchmark, this volume is occupied by
the pipe and grout, which are represented only through the resistance $R_U$ and have no heat
capacity. The resulting difference in outlet temperature is $0.41\ {}^\circ\mathrm{C}$ at 4 h
and $0.030\ {}^\circ\mathrm{C}$ at 5 d.

**Setup**

The wellbore is vertical and lies on the $z$-axis: the inlet is at the surface ($z = 0$) and
the bottom of the borehole, where the outlet temperature is recorded, is at
$z = -30\ \mathrm{m}$. The distance along the borehole used in the plots and in the analytical
solution is therefore $-z$. The rock domain is the box
$[-5, 5] \times [-5, 5] \times [-30, 0]\ \mathrm{m}$ around it.

The rock domain uses cell-centered two-point flux approximation on a YaspGrid, while the pipe
uses the box method on a FoamGrid. Both domains are assembled and solved monolithically. The
rock grid depends on the coupling method; `params.input` contains both grid specifications in
`[Rock.Grid]`:

- *Surface coupling*: `TensorProductCoordinates` with $28 + 16 + 28$ cells in each lateral
  direction and a single cell over the depth. A cell face lies at the borehole wall
  ($\pm r_o$), so that the wall keeps the same position relative to the cells on all
  refinements. Inside the borehole the 16 cells are uniform (17.5 mm), outside they are graded
  away from the wall with a factor of 1.14 (from 17.8 mm at the wall to 0.61 m at the lateral
  boundary).
- *Kernel coupling*: `EquidistantOffsetCoordinates` (compile definition `COORDINATETYPE`) with
  $72 \times 72 \times 1$ cells, i.e. a lateral cell width of 0.139 m, so that the kernel radius
  $2 r_o$ spans two cells.

Both rock grids thus have the same number of cells. The pipe grid `grids/pipe.dgf` consists of a
single 30 m element.

A plain run of the executables, as in the CTest, uses these grids (refinement 0). The
convergence script refines them by passing the refinement as command line arguments (see Grid
Convergence below).

Boundary conditions:

| Domain | Boundary | Condition |
|--------|----------|-----------|
| Pipe | inlet ($z = 0$) | Neumann: mass influx $q\varrho_f/(\pi r_i^2)$ and the corresponding enthalpy influx at $T_\mathrm{in}$ |
| Pipe | outlet ($z = -L$) | Dirichlet pressure $10^5$ Pa; Neumann energy: advective outflow plus Fourier conduction evaluated from the local gradients |
| Rock | top and bottom ($z = 0$, $z = -L$) | no-heat-flux Neumann |
| Rock | lateral faces | Dirichlet at the initial state ($T_{s,0}$) |

The rock domain is wide enough that the thermal disturbance around the wellbore does not reach
the lateral boundaries during the simulation. The rock temperature adjacent to these boundaries
remains within 0.001 °C of $T_{s,0}$. The resulting temperature gradient at the lateral faces is
therefore negligible, so the imposed Dirichlet condition does not measurably affect the solution.

The initial conditions are $T = T_\mathrm{in} = 20\ ^\circ\mathrm{C}$ in the pipe
(`Well.Problem.InjectionTemperature`) and $p = 10^5\ \mathrm{Pa}$ throughout the pipe.
The rock initially has $T = T_{s,0} = 55\ ^\circ\mathrm{C}$
(`Rock.Problem.InitialTemperature`). The simulation runs for five days and starts with a
time step of 1 s (`TimeLoop.DtInitial`). The time step is restricted so that the fluid
temperature changes by no more than 0.02 K per step (`TimeLoop.MaxTemperatureChange`). This
criterion resolves the flushing of the initially cold pipe content with time steps of about
20 s. An additional upper limit of 300 s (`TimeLoop.MaxTimeStepSize`) keeps the implicit-Euler
time-discretization error at late times below the spatial errors on the fine grids. The outlet
temperature and both domain solutions are written every 20 min (`TimeLoop.EpisodeLength`).
The output of the 3D rock solution can be switched off with `Vtk.EnableBulkOutput = false`.

**Grid Convergence**

`convergence.py` runs both coupling methods on a sequence of grids and plots the results
together with analytical references (a) and (b) and the OGS results. At refinement level $n$, the
rock grid has $72 \cdot 2^n \times 72 \cdot 2^n \times 2^n$ cells and the pipe grid has $2^n$
elements. The script starts from the grids specified in `params.input` and runs each refinement
using `runLevels` from the convergence test driver
`bin/testing/dumux_convergencetest.py`. Each run writes its maximum errors and pipe-element
length to `<method>_refinement_<n>-errors.csv`, which the driver reads. Refinement is
applied to both grids by passing `-Rock.Grid.Refinement n` and `-Well.Grid.Refinement n` on
the command line; neither parameter is set in `params.input`.

| Refinement | Rock cells | Pipe elements | Lateral rock cell width at the borehole wall, surface / kernel |
|------------|------------|---------------|-----------------------------------------------------------------|
| 0 | $72 \times 72 \times 1$ | 1 | 17.8 mm / 138.9 mm |
| 1 | $144 \times 144 \times 2$ | 2 | 8.9 mm / 69.4 mm |
| 2 | $288 \times 288 \times 4$ | 4 | 4.5 mm / 34.7 mm |
| 3 | $576 \times 576 \times 8$ | 8 | 2.2 mm / 17.4 mm |

**Results**

![Figure 1: Outlet temperature over time](wellbore_outlet_temperature.png)

![Figure 2: Temperature profile along the borehole at the final time](wellbore_temperature_profile.png)

Figures 1 and 2 compare both coupling methods on the finest grid (refinement 3) with the OGS
results and the two analytical references: variant (a) is shown as a dotted line and variant (b)
as a dash-dotted line. Figure 1 shows the outlet temperature at 30 m over the five-day
simulation; Figure 2 shows the fluid-temperature profile along the wellbore at $t = 5$ days. In
each figure, the upper panel displays the temperature and the lower panel the absolute error
relative to reference (b) on a logarithmic scale. The difference between references (a) and (b), also shown in the
lower panel, represents the modelling effect of embedding (see Analytical Reference Solution).

At refinement 3, both coupling methods closely reproduce reference (b). Their largest outlet
errors occur during flushing of the initial pipe content, near the arrival of the first injected
water at $\tau(L) = 2.18\ \mathrm{h}$. The maximum errors in this period are
$0.23\ {}^\circ\mathrm{C}$ for surface coupling (at 3 h) and
$0.33\ {}^\circ\mathrm{C}$ for kernel coupling (at 2 h). From 1 d onwards, the outlet
errors remain below $1.3\cdot 10^{-3}\ {}^\circ\mathrm{C}$ for surface coupling and
$3.2\cdot 10^{-3}\ {}^\circ\mathrm{C}$ for kernel coupling. At 5 d, they are
$1.2\cdot 10^{-4}\ {}^\circ\mathrm{C}$ and
$2.5\cdot 10^{-4}\ {}^\circ\mathrm{C}$, respectively. In the 5 d profile (Figure 2),
the error increases from zero at the inlet to its maximum at the outlet. At that time, both
coupling errors are approximately two orders of magnitude smaller than the embedding effect,
(a) − (b) $= -0.030\ {}^\circ\mathrm{C}$ at the outlet. The OGS results differ from
reference (b) by up to $1.3\ {}^\circ\mathrm{C}$ at the outlet and
$4.9\cdot 10^{-3}\ {}^\circ\mathrm{C}$ at 5 d.

*Grid convergence.*

![Figure 3: Maximum error with regard to the reference solution (b)](wellbore_refinement_convergence.png){html: width=70%}

Figure 3 shows the maximum error with regard to the reference solution (b) over the refinement:
for the outlet temperature the maximum over all outputs in time, once over the whole simulated
period and once from 1 d on, and for the temperature profile at 5 d the maximum along the
borehole. The dotted line marks second-order convergence. `convergence.py` also prints these
errors with the convergence rates of the convergence test driver.

The discretization error of the surface coupling should vanish under refinement. The kernel
coupling retains an additional error due to the steady-state assumption used in its flux scaling
$\Xi$. This error is expected to be largest at early times: at $t = 4$ h, the thermal front in
the rock has penetrated only about 0.1 m, which is less than the kernel width of 0.28 m.
Considering the outlet error only from 1 d onward therefore helps separate this early-time
approximation error from the discretization error. The same early-time effect motivates the
choice of a relatively small kernel width (see the coupling section above).

Maximum errors in °C with regard to reference (b), and in parentheses the convergence rates
between consecutive refinements:

| Refinement | Surface, outlet | Surface, outlet from 1 d | Surface, profile | Kernel, outlet | Kernel, outlet from 1 d | Kernel, profile |
|---|---|---|---|---|---|---|
| 0 | 1.08 | $5.2\cdot 10^{-3}$ | $5.2\cdot 10^{-3}$ | 1.31 | $2.7\cdot 10^{-2}$ | $2.3\cdot 10^{-2}$ |
| 1 | 0.74 (0.54) | $3.4\cdot 10^{-3}$ (0.62) | $7.7\cdot 10^{-4}$ (2.75) | 0.88 (0.57) | $4.8\cdot 10^{-3}$ (2.49) | $4.7\cdot 10^{-3}$ (2.27) |
| 2 | 0.43 (0.79) | $2.4\cdot 10^{-3}$ (0.51) | $6.4\cdot 10^{-4}$ (0.26) | 0.54 (0.70) | $2.0\cdot 10^{-3}$ (1.23) | $7.2\cdot 10^{-4}$ (2.71) |
| 3 | 0.23 (0.91) | $1.3\cdot 10^{-3}$ (0.88) | $1.3\cdot 10^{-4}$ (2.34) | 0.33 (0.70) | $3.3\cdot 10^{-3}$ (−0.68) | $2.5\cdot 10^{-4}$ (1.55) |

All errors of the surface coupling decrease with every refinement. The maximum outlet error
over the whole period, which is set by the flushing of the initial pipe content, converges with
rates below one for both coupling methods. The outlet error of the surface coupling from 1 d on
converges with rates between 0.5 and 0.9, its profile error irregularly with 1.8 on average over
the three refinements. For the kernel coupling, the profile error at 5 d converges with 2.2 on
average, while the outlet error from 1 d on grows again from refinement 2 to 3. Its maximum lies
at the beginning of this period, at 1 d. This may be the error of the flux scaling $\Xi$, which
is expected to decrease with time.

**Running the Benchmark**

Navigate to the source directory of the benchmark and run the convergence test:

```bash
cd dumux/test/multidomain/embedded/1d3d/nonisothermal
python3 convergence.py
```

The script builds both executables and runs every coupling method at refinements 0 to 3 in the
matching build directory, `dumux/build-cmake/test/multidomain/embedded/1d3d/nonisothermal`.
The output files of each run start with `<method>_refinement_<n>`, and the figures are saved in
the same directory as `outlet_temperature.png`, `temperature_profile.png` and
`refinement_convergence.png` (Figures 1 to 3). The 3D rock output is not used and would take
several GB per run on the fine grids, so the script switches it off
(`-Vtk.EnableBulkOutput false`).

The script needs the Python packages `numpy` and `matplotlib`, which can be installed
e.g. with `python3 -m pip install numpy matplotlib`.
