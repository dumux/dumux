# Axisymmetric solid mechanics with rotational extrusion

These tests verify the hyperelastic and the linear elastic model for solids of revolution: bodies, loads and boundary
conditions that do not depend on the angle $\Theta$ around a fixed axis, without torsion. Such a problem is solved on
the two-dimensional cross-section $\omega$ in a plane $\Theta = \text{const}$, the meridian plane, with the radial
coordinate $x = R$ and the axial coordinate $y = Z$; the axis is $R = 0$. Three cases check the model against exact
and reference solutions: a homogeneous patch, a thick-walled cylinder (annulus) and a clamped circular plate.

## Model

### Integrals over the solid of revolution

The solid $\Omega$ is the cross-section $\omega$ rotated about the axis, and all fields are independent of $\Theta$, so
volume and surface integrals reduce to integrals over $\omega$ and its boundary with the weight $2\pi R$:

$$\int_\Omega (\cdot) \, \mathrm{d}V = \int_\omega (\cdot) \, 2\pi R \, \mathrm{d}A, \qquad
\int_{\partial\Omega} (\cdot) \, \mathrm{d}S = \int_{\partial\omega} (\cdot) \, 2\pi R \, \mathrm{d}s.$$

For a scalar balance this weight is all that changes: the divergence of a flux $\mathbf{q}$ with components in the
meridian plane is $\frac{1}{R}\partial_R(R q_R) + \partial_Z q_Z$, and its integral over a part of $\omega$ with the
weight $2\pi R$ is the flux over the boundary with the same weight. The example `examples/1protationsymmetry` shows
this for single-phase flow. For the momentum balance of a solid, the unknown is a vector and the basis vector
$\mathbf{e}_R$ turns with $\Theta$; this adds the hoop terms below, which the weight does not provide.

### Hyperelastic model

The @ref Hyperelastic "hyperelastic model" solves $\varrho_0 \ddot{\mathbf{d}} - \nabla \cdot \mathbf{P} = \mathbf{f}$
for the displacement $\mathbf{d} = \mathbf{x} - \mathbf{X}$, with the deformation gradient
$\mathbf{F} = \mathbf{I} + \nabla \mathbf{d}$ and the first Piola-Kirchhoff stress $\mathbf{P}(\mathbf{F})$ of the
material law, all with respect to the reference configuration $\mathbf{X} = (R, \Theta, Z)$.

Without torsion, $\mathbf{d} = d_R(R, Z) \, \mathbf{e}_R + d_Z(R, Z) \, \mathbf{e}_Z$. In the basis
$(\mathbf{e}_R, \mathbf{e}_Z, \mathbf{e}_\Theta)$ the deformation gradient is

$$\mathbf{F} = \begin{pmatrix} 1 + \partial_R d_R & \partial_Z d_R & 0 \\ \partial_R d_Z & 1 + \partial_Z d_Z & 0 \\
0 & 0 & \underbrace{1 + d_R/R}_{F_{\Theta\Theta}} \end{pmatrix}.$$

The in-plane block is the deformation gradient of the cross-section. The hoop stretch $F_{\Theta\Theta}$ appears because a
material ring of radius $R$ moves to the radius $r = R + d_R$, so its circumference grows by the factor $r/R$, also if
nothing changes in the cross-section. For an isotropic material, $\mathbf{P}$ has the same block structure: an in-plane
block $\mathbf{P}_{\omega}$ and the hoop stress $P_{\Theta\Theta}$, which depends on all three stretches (e.g. through
$J = \det \mathbf{F}$), so the material law has to be evaluated with the full $3 \times 3$ tensor.

The divergence in cylindrical coordinates gives the two balance equations

$$\varrho_0 \ddot{d}_R - \left[ \frac{1}{R} \partial_R (R P_{RR}) + \partial_Z P_{RZ}
\underbrace{- \frac{P_{\Theta\Theta}}{R}}_{\text{hoop}} \right] = f_R, \qquad
\varrho_0 \ddot{d}_Z - \left[ \frac{1}{R} \partial_R (R P_{ZR}) + \partial_Z P_{ZZ} \right] = f_Z.$$

The terms with $\frac{1}{R}\partial_R(R\,\cdot)$ and $\partial_Z$ form the divergence of $\mathbf{P}_\omega$ in the
meridian plane with the weight $R$, i.e. the flux $\mathbf{P}_\omega \mathbf{N}$ over the boundary with the weight
$2\pi R$, as in the scalar case. The term $-P_{\Theta\Theta}/R$ is new: on the two faces $\Theta$ and
$\Theta + \mathrm{d}\Theta$ of a wedge, the hoop stress acts in the directions $\mathbf{e}_\Theta(\Theta)$ and
$\mathbf{e}_\Theta(\Theta + \mathrm{d}\Theta)$, and their resultant points to the axis, as the tension of a ring pulls
it inwards. The axial balance has no such term.

On the axis $d_R = 0$ by symmetry. $d_R/R$ stays finite there (it tends to $\partial_R d_R$), so the terms are regular.

### Small-strain limit

For small displacement gradients, $\mathbf{P} \approx \boldsymbol{\sigma}$ and $\mathbf{F} - \mathbf{I} \approx \nabla
\mathbf{u}$. The @ref Elastic "linear elastic model" solves $\nabla \cdot \boldsymbol{\sigma} + \mathbf{f} = 0$
(quasi-static, without gravity) for the displacement $\mathbf{u}$ with
$\boldsymbol{\sigma} = \lambda \operatorname{tr}(\boldsymbol{\varepsilon}) \mathbf{I} + 2G \boldsymbol{\varepsilon}$.
The strain contains the hoop strain, the linearization of $F_{\Theta\Theta} - 1$:

$$\boldsymbol{\varepsilon} = \begin{pmatrix} \partial_R u_R & \frac{1}{2}(\partial_Z u_R + \partial_R u_Z) & 0 \\
\frac{1}{2}(\partial_Z u_R + \partial_R u_Z) & \partial_Z u_Z & 0 \\ 0 & 0 & \underbrace{u_R/R}_{\varepsilon_{\Theta\Theta}}
\end{pmatrix}, \qquad
\operatorname{tr}(\boldsymbol{\varepsilon}) = \partial_R u_R + \partial_Z u_Z + \frac{u_R}{R}, \qquad
\sigma_{\Theta\Theta} = \lambda \operatorname{tr}(\boldsymbol{\varepsilon}) + 2G \frac{u_R}{R},$$

and the balance equations are

$$-\left[ \frac{1}{R} \partial_R (R \sigma_{RR}) + \partial_Z \sigma_{RZ} \underbrace{- \frac{\sigma_{\Theta\Theta}}{R}}_{\text{hoop}}
\right] = f_R, \qquad -\left[ \frac{1}{R} \partial_R (R \sigma_{ZR}) + \partial_Z \sigma_{ZZ} \right] = f_Z.$$

Both models use the same Lamé parameters $\lambda$ and $\mu = G$ (from $E$ and $\nu$), and the tests use the
compressible Neo-Hookean solid
$\psi = \frac{\mu}{2}(\operatorname{tr}\mathbf{C} - 3 - 2\ln J) + \frac{\lambda}{2}(\ln J)^2$ with
$\mathbf{P} = \mu(\mathbf{F} - \mathbf{F}^{-\top}) + \lambda \ln J \, \mathbf{F}^{-\top}$, whose small-strain limit is
this linear elastic law. All cases are quasi-static without body force ($\mathbf{f} = 0$).

### Mixed displacement-pressure model

The @ref HyperelasticVolIso "hyperelastic model with volumetric-isochoric split" writes the stress as
$\mathbf{P}_\text{iso}(\mathbf{F}) + p_s J \mathbf{F}^{-\top}$ and solves for the pressure $p_s$ in a second subdomain
with the constraint $p_s = p_s^\text{eq}(J)$. With the rotational extrusion, $J = \det \mathbf{F}$ of the $3 \times 3$
deformation gradient contains the hoop stretch, and $\mathbf{F}^{-\top}$ has the entry $1/F_{\Theta\Theta}$, so the
volumetric stress also contributes to the hoop stress. The tests use the energy of the incompressible block in
`test/solidmechanics/hyperelastic_voliso`,
$\psi = \frac{\mu}{2}(\operatorname{tr}\mathbf{C} - 3 - 2\ln J) + \frac{\lambda}{2}(J - 1)^2$, with
$\mathbf{P}_\text{iso} = \mu(\mathbf{F} - \mathbf{F}^{-\top})$ and $p_s^\text{eq}(J) = \lambda (J - 1)$, whose
small-strain limit is the linear elastic law above with $p_s = \lambda \operatorname{tr}(\boldsymbol{\varepsilon})$.

## Cases

There is one test per model (`hyperelastic`, `elastic` and, for the patch and the annulus, `hyperelastic_voliso`), case
and discretization, `test_<model>_rotationalextrusion_<case>_<scheme>`, each case in its own folder. The mixed model
uses the Taylor-Hood pairs of a PQ2 hybrid displacement with a Box pressure (`pq2`) and of a PQ2FE displacement with a
PQ1FE pressure (`pq2fe`). The material is $E = 10^6$ Pa, $\nu = 0.3$ in all cases except the mixed model in the
annulus.

### Patch (`patch/`)

![patch sketch](results/patch_sketch.svg)

**Setup.** The cross-section $[0, 1] \times [-0.5, 0.5]$ touches the axis. On the axis only $u_R = 0$ is prescribed
(symmetry); on the three other faces both components are set to the homogeneous state

$$u_R = \varepsilon_R R, \qquad u_Z = \varepsilon_Z Z, \qquad \varepsilon_R = 10^{-2}, \quad \varepsilon_Z = -5 \cdot
10^{-3}.$$

**Exact solution.** The state is homogeneous: $\mathbf{F} = \operatorname{diag}(1 + \varepsilon_R, 1 + \varepsilon_Z,
1 + \varepsilon_R)$ is constant, hence $\mathbf{P}$ is constant for any material law, and $F_{\Theta\Theta} = F_{RR}$
because $u_R \propto R$ stretches the ring as much as the radius; for an isotropic material $P_{\Theta\Theta} = P_{RR}$.
The radial balance then reads $\frac{1}{R}\partial_R(R P_{RR}) - \frac{P_{\Theta\Theta}}{R} = \frac{P_{RR} -
P_{\Theta\Theta}}{R} = 0$, so the state is in equilibrium without body force. It is exact only if both hoop terms are
present: without $-P_{\Theta\Theta}/R$ the residual $P_{RR}/R$ remains, and without the hoop stretch $P_{\Theta\Theta}$
differs from $P_{RR}$. Since the exact displacement is linear, every discretization has to reproduce it up to
round-off, in both regimes (the hyperelastic model at the finite strains above).

**Check.** The largest nodal error relative to $\max(|\varepsilon_R|, |\varepsilon_Z|)$ is below $10^{-9}$. The
Neo-Hookean law itself is already tested elsewhere: by the hyperelastic tests in `test/solidmechanics/hyperelastic` and
by the annulus and plate cases, whose hyperelastic runs reproduce the linear elastic references. For the mixed model,
the exact pressure is $p_s = \lambda (J - 1)$ with $J = (1 + \varepsilon_R)^2 (1 + \varepsilon_Z)$, which contains the
hoop stretch, and the largest nodal pressure error relative to it is below $10^{-9}$ as well. The displacement alone
does not check $J$: with Dirichlet conditions on all faces but the axis, every constant pressure is in equilibrium.

**Results.** All models and schemes reproduce the state up to round-off (largest nodal error relative to the strain):

| | Box | PQ2 hybrid | PQ2FE |
| --- | --- | --- | --- |
| Neo-Hookean | $2.3 \cdot 10^{-15}$ | $2.5 \cdot 10^{-15}$ | $1.4 \cdot 10^{-15}$ |
| linear elastic | $4.4 \cdot 10^{-17}$ | $1.1 \cdot 10^{-16}$ | $1.1 \cdot 10^{-16}$ |

The mixed model reproduces the displacement and the pressure up to round-off with both pairs.

### Annulus (`annulus/`)

![annulus sketch](results/annulus_sketch.svg)

**Setup.** A thick-walled cylinder with inner radius $R_i = 1$, outer radius $R_o = 2$ and height $0.5$: the
cross-section $[R_i, R_o] \times [0, 0.5]$ does not touch the axis. The inner face carries the pressure $p$ (traction
$-p\,\mathbf{n}$), the outer face is traction-free, and the top and bottom faces have $u_Z = 0$ with free radial
displacement and no shear traction (plane strain, a section of an infinitely long tube).

**Regime and exact solution.** The case is a small-strain problem: $p/E = 10^{-8}$. In plane strain with
$u_Z = 0$, the radial balance $\frac{\mathrm{d}\sigma_{RR}}{\mathrm{d}R} + \frac{\sigma_{RR} - \sigma_{\Theta\Theta}}{R}
= 0$ with $\varepsilon_{RR} = u_R'$ and $\varepsilon_{\Theta\Theta} = u_R/R$ gives $u_R = A R + B/R$. The conditions
$\sigma_{RR}(R_i) = -p$ and $\sigma_{RR}(R_o) = 0$ give the Lamé solution

$$u_R = \frac{(1 + \nu) p R_i^2}{E (R_o^2 - R_i^2)} \left( (1 - 2\nu) R + \frac{R_o^2}{R} \right), \qquad u_Z = 0,$$

$$\sigma_{RR} = \frac{p R_i^2}{R_o^2 - R_i^2} \left( 1 - \frac{R_o^2}{R^2} \right), \qquad
\sigma_{\Theta\Theta} = \frac{p R_i^2}{R_o^2 - R_i^2} \left( 1 + \frac{R_o^2}{R^2} \right), \qquad
\sigma_{ZZ} = \nu (\sigma_{RR} + \sigma_{\Theta\Theta}).$$

The hoop stress $\sigma_{\Theta\Theta}$ is the largest stress component, and the radius in the hoop terms is the
absolute coordinate $R \in [1, 2]$, not the distance to the inner face. For the hyperelastic model, the deviation from
this linear solution is of order $p/E$, far below the discretization error, so the same reference applies.

**Check.** A convergence test against the exact displacement in the $L^2$ norm of the cross-section, on
$n \times n$ cells with $n = 2, 4, 8, 16$. The mean rate has to be at least 1.8 (Box, PQ2 hybrid) or 2.8 (PQ2FE).

**Results.** The error converges with order 2 (Box, PQ2 hybrid) and 3 (PQ2FE); both models give the same errors, since
the case is in the linear regime. In the figures, the color and marker shape denote the scheme, filled markers with
solid lines the linear elastic and open markers with dashed lines the Neo-Hookean model.

The PQ2 hybrid scheme is not more accurate than Box here, although its displacement is quadratic: the balance of each
vertex degree of freedom is the balance of its control volume, i.e. it is tested with a piecewise constant function,
which limits the $L^2$ error to second order. The same holds without rotational extrusion, e.g. in
`test/solidmechanics/hyperelastic/dynamic_manufactured_solution` (rate 2 for PQ2 hybrid, 3 for PQ2FE). The quadratic
displacement pays off where bilinear elements lock, as in the plate below.

**Mixed model.** The mixed model runs the annulus nearly incompressible, $\nu = 0.49$, with $p/E = 10^{-7}$, which keeps
$J - 1$ well above the round-off of $\det \mathbf{F}$. Its small-strain pressure is
$p_s = \lambda \operatorname{tr}(\boldsymbol{\varepsilon}) = 2 \lambda A$ with the coefficient
$A = \frac{(1 + \nu)(1 - 2\nu) p R_i^2}{E (R_o^2 - R_i^2)}$ of $u_R = A R + B/R$. Without the hoop strain, the trace
would be $A - B/R^2$ instead of $2A$, and $\lambda$ amplifies the difference. The displacement has to converge with a
mean rate of at least 1.8 (`pq2`) or 2.8 (`pq2fe`), the pressure with at least 1.8 for both pairs. The displacement
converges with order 2 (`pq2`) and 3 (`pq2fe`) as for the single-field models, the pressure with order 2 (`pq2`) and
3 or higher (`pq2fe`).

![annulus results](results/annulus_results.svg)

### Plate (`plate/`)

![plate sketch](results/plate_sketch.svg)

**Setup.** The clamped circular plate of `test/solidmechanics/plate/mindlin_reissner`, here resolved through its
thickness as a three-dimensional solid: radius $R_p = 1$ m, thickness $t$ ($0.05$ m by default), cross-section
$[0, R_p] \times [-t/2, t/2]$ touching the axis. A uniform load $F$ per area acts on the top face in $-z$
($1 \, \mathrm{N/m^2}$ by default), the bottom face is traction-free, $u_R = 0$ on the axis, and the edge face
$R = R_p$ is clamped, $\mathbf{u} = 0$.

**Reference.** The Mindlin-Reissner plate (shear correction factor $\kappa = 5/6$) gives the midplane deflection

$$w(R) = -\frac{F R_p^4}{64 D} (1 - \xi^2) \left[ (1 - \xi^2) + \frac{8}{\kappa} \frac{(t/R_p)^2}{3(1 - \nu)}
\right], \qquad \xi = \frac{R}{R_p}, \qquad D = \frac{E t^3}{12 (1 - \nu^2)}.$$

The first term in the brackets is the Kirchhoff-Love plate, the second the shear deformation: at the centre it adds
$\frac{8 (t/R_p)^2}{3 \kappa (1 - \nu)}$ relative to Kirchhoff-Love, i.e. $18.3\,\%$, $4.6\,\%$, $1.14\,\%$ and
$0.29\,\%$ for $t/R_p = 0.2$, $0.1$, $0.05$ and $0.025$. With $t/R_p = 0.05$ and the default load,
$w(0) = -1.381 \cdot 10^{-3}$ m.

**Boundary conditions compared with plate theory.** The plate clamp $w = 0$, $\boldsymbol{\theta} = 0$ is the edge
face held fixed: plate theory assumes $u_R = -Z\,\theta_R(R)$ and $u_Z = w(R)$, so $w = \theta_R = 0$ means
$\mathbf{u} = 0$ on the whole face. The load on the top face has the same resultant as the area load of the plate.

**Why the solid differs from plate theory.** Plate theory reduces the solid to its midplane: it neglects the normal
stress $\sigma_{ZZ}$ through the thickness, replaces the shear stress distribution by the factor $\kappa$, and enforces
the clamp only through the midplane kinematics. At the clamped face, the solid also suppresses the transverse normal
strain and the warping of the cross-section, which disturbs the stress in a zone of width of order $t$ along the edge.
These differences vanish for $t/R_p \to 0$ and cannot be reduced by refining the mesh. The observed deviation of $w(0)$
from Mindlin-Reissner decreases linearly with $t/R_p$, consistent with the edge zone; the solid lies between the
Kirchhoff-Love and the Mindlin-Reissner plate, close to the latter:

| $t/R_p$ | $w(0)$ vs. Mindlin-Reissner | $w(0)$ vs. Kirchhoff-Love | midplane deflection, rel. $L^2$ error |
| --- | --- | --- | --- |
| 0.2 | $-0.94\,\%$ | $+17.2\,\%$ | $1.20\,\%$ |
| 0.1 | $-0.46\,\%$ | $+4.1\,\%$ | $0.56\,\%$ |
| 0.05 | $-0.23\,\%$ | $+0.91\,\%$ | $0.27\,\%$ |
| 0.025 | $-0.12\,\%$ | $+0.17\,\%$ | $0.14\,\%$ |

(linear elastic, PQ2FE, $320 \times 4$ cells; negative: stiffer than the reference, positive: softer.)

**Check.** For PQ2FE, a convergence test in the thickness: $t/R_p = 0.2, 0.1, 0.05, 0.025$ with the load
$0.1 \, (t/0.05)^3 \, \mathrm{N/m^2}$, which keeps $w(0)$ at about $1.4 \cdot 10^{-4}$ m and $w/t \le 6 \cdot
10^{-3}$, so the hyperelastic model stays in the small-strain regime. The rate of the relative deviation of $w(0)$ has
to lie in $[0.9, 1.1]$ and the rate of the relative $L^2$ error of the midplane deflection on $R \le 0.9 R_p$ in
$[0.9, 1.2]$ between all levels. For Box and the PQ2 hybrid scheme, whose discretization error grows for thinner
plates on fixed meshes, one run at $t/R_p = 0.05$ has to stay within $2\,\%$ ($w(0)$) and $3\,\%$ (profile) of
Mindlin-Reissner.

**Results.** Left: the midplane deflection at $t/R_p = 0.05$ for all models and schemes (Box $320 \times 16$, PQ2
hybrid $160 \times 16$, PQ2FE $320 \times 4$ cells) lies on the Mindlin-Reissner curve, within $0.13$ to $0.25\,\%$
for the quadratic schemes and $0.7\,\%$ for Box with twice as many cells in the radial direction: the bilinear Box
elements lock in bending (they cannot represent the linear variation of the radial displacement through the thickness
together with a curved deflection without spurious shear), the quadratic displacement of PQ2 hybrid and PQ2FE does not.
The Neo-Hookean solid is about $0.02\,\%$ stiffer than the linear elastic one at this load ($w/t \approx 0.03$).
Right: the deviation of $w(0)$ from Mindlin-Reissner vanishes linearly with $t/R_p$ (PQ2FE, both models).

![plate results](results/plate_results.svg)

## Reproducing the results

Build the tests and run, in the build folder of this test,

```bash
make build_rotationalextrusion_tests
ctest -L rotationalextrusion
python3 visualize.py
python3 sketch.py
```

`ctest` prints the convergence tables. `visualize.py` reruns the executables of the three cases (with the levels of
the tests), prints the patch errors and writes `results/annulus_results.svg` and `results/plate_results.svg` into the
source folder, `sketch.py` writes `results/<case>_sketch.svg`.

