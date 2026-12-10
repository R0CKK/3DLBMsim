# D3Q19 Three-Dimensional Lattice Boltzmann Fluid Simulator

A browser-based, multithreaded computational fluid dynamics (CFD) solver and real-time volumetric visualization engine built on the Three-Dimensional Nineteen-Velocity (**D3Q19**) Lattice Boltzmann Method (**LBM**). The system couples a Two-Relaxation-Time (**TRT**) and Bhatnagar–Gross–Krook (**BGK**) kinetic collision solver with a Smagorinsky Large Eddy Simulation (**LES**) subgrid-scale turbulence model, executed across a distributed Web Worker slab architecture and rendered via a custom WebGL2 volume raymarching pipeline.

---

## 1. Mathematical Formulation

### 1.1 The Discrete Boltzmann Equation
Rather than directly discretizing the macroscopic Navier–Stokes equations, the Lattice Boltzmann Method models fluid dynamics at the mesoscopic scale through the evolution of single-particle velocity distribution functions $f_q(\mathbf{x}, t)$ along a discrete set of lattice velocity vectors $\mathbf{c}_q$ ($q \in \{0, 1, \dots, 18\}$). In lattice units ($\Delta x = 1$, $\Delta t = 1$, speed of sound $c_s = 1/\sqrt{3}$), the discrete Boltzmann equation splits into a local **collision** step followed by a linear **streaming** step:

$$f_q(\mathbf{x} + \mathbf{c}_q \Delta t, t + \Delta t) = f_q(\mathbf{x}, t) + \Omega_q(\mathbf{x}, t)$$

### 1.2 The D3Q19 Lattice Stencil
The three-dimensional cubic lattice employs 19 discrete velocity vectors grouped into three isotropic shells:

$$\mathbf{c}_q = \begin{cases} (0, 0, 0), & q = 0 \quad (w_0 = \frac{1}{3}) \\ (\pm 1, 0, 0), (0, \pm 1, 0), (0, 0, \pm 1), & q \in \{1,\dots,6\} \quad (w_q = \frac{1}{18}) \\ (\pm 1, \pm 1, 0), (\pm 1, 0, \pm 1), (0, \pm 1, \pm 1), & q \in \{7,\dots,18\} \quad (w_q = \frac{1}{36}) \end{cases}$$

### 1.3 Macroscopic Moments and Equilibrium Distribution
At each lattice node $\mathbf{x}$, the macroscopic fluid density $\rho$ and momentum density $\rho\mathbf{u}$ are recovered from the zeroth- and first-order velocity moments of the distribution function:

$$\rho(\mathbf{x}, t) = \sum_{q=0}^{18} f_q(\mathbf{x}, t), \qquad \rho\mathbf{u}(\mathbf{x}, t) = \sum_{q=0}^{18} \mathbf{c}_q f_q(\mathbf{x}, t)$$

The local Maxwell–Boltzmann equilibrium distribution $f_q^{\text{eq}}(\rho, \mathbf{u})$ is approximated via a second-order Hermite polynomial expansion in Mach number $\text{Ma} = |\mathbf{u}| / c_s$:

$$f_q^{\text{eq}}(\rho, \mathbf{u}) = w_q \rho \left[ 1 + \frac{\mathbf{c}_q \cdot \mathbf{u}}{c_s^2} + \frac{(\mathbf{c}_q \cdot \mathbf{u})^2}{2 c_s^4} - \frac{\mathbf{u} \cdot \mathbf{u}}{2 c_s^2} \right] = w_q \rho \left[ 1 + 3(\mathbf{c}_q \cdot \mathbf{u}) + \frac{9}{2}(\mathbf{c}_q \cdot \mathbf{u})^2 - \frac{3}{2}(\mathbf{u} \cdot \mathbf{u}) \right]$$

Through a Chapman–Enskog multiscale expansion in the low-Mach limit, this discrete system recovers the weakly compressible isothermal Navier–Stokes equations with kinematic shear viscosity $\nu$:

$$\nu = c_s^2 \left( \tau_0 - \frac{1}{2} \right) \Delta t = \frac{1}{3} \left( \tau_0 - \frac{1}{2} \right)$$

Given a target Reynolds number $\text{Re} = U L / \nu$, characteristic inlet velocity $U$, and characteristic obstacle length $L$, the baseline relaxation time is determined as:

$$\tau_0 = \frac{3 U L}{\text{Re}} + \frac{1}{2}$$

### 1.4 Two-Relaxation-Time (TRT) and BGK Collision Operators
To overcome the numerical dispersion and viscosity-dependent boundary slip characteristic of single-relaxation-time BGK at high Reynolds numbers ($\tau_0 \to 0.5^+$), the solver implements a unified **TRT** collision operator. Each opposing velocity pair $(q, \bar{q})$ satisfying $\mathbf{c}_{\bar{q}} = -\mathbf{c}_q$ is decomposed into symmetric ($+$) and antisymmetric ($-$) components:

$$f_q^+ = \frac{1}{2}(f_q + f_{\bar{q}}), \qquad f_q^- = \frac{1}{2}(f_q - f_{\bar{q}})$$

$$f_q^{\text{eq},+} = \frac{1}{2}(f_q^{\text{eq}} + f_{\bar{q}}^{\text{eq}}), \qquad f_q^{\text{eq},-} = \frac{1}{2}(f_q^{\text{eq}} - f_{\bar{q}}^{\text{eq}})$$

The post-collision populations $f_q^*$ relax independently along even and odd parity modes:

$$f_q^* = f_q - \omega^+ (f_q^+ - f_q^{\text{eq},+}) - \omega^- (f_q^- - f_q^{\text{eq},-})$$

where $\omega^+ = 1 / \tau_{\text{eff}}$ controls the physical kinematic viscosity, and $\omega^-$ is governed by the magic parameter $\Lambda$:

$$\Lambda = \left( \frac{1}{\omega^+} - \frac{1}{2} \right) \left( \frac{1}{\omega^-} - \frac{1}{2} \right) = \frac{1}{4}$$

To prevent high-wavenumber grid-scale oscillations when $\tau_{\text{eff}} \to 0.5$, the antisymmetric relaxation rate is lower-bounded via $\omega^- = \max\left(1.0,\; \left[0.5 + \Lambda / (\tau_{\text{eff}} - 0.5)\right]^{-1}\right)$. Setting $\omega^- = \omega^+$ recovers the standard BGK operator.

### 1.5 Smagorinsky Large Eddy Simulation (LES) Subgrid Model
For under-resolved high-Reynolds-number turbulent wakes, an eddy viscosity $\nu_t = (C_s \Delta)^2 |\mathbf{S}|$ is added locally through an effective relaxation time $\tau_{\text{eff}}$. The local strain-rate tensor magnitude is evaluated directly from the second-order non-equilibrium momentum flux tensor $\boldsymbol{\Pi}^{\text{neq}}$ without requiring finite-difference velocity gradients:

$$\Pi_{\alpha\beta}^{\text{neq}} = \sum_{q=0}^{18} c_{q\alpha} c_{q\beta} \left( f_q - f_q^{\text{eq}} \right), \qquad Q = \sqrt{2 \sum_{\alpha,\beta} \Pi_{\alpha\beta}^{\text{neq}} \Pi_{\alpha\beta}^{\text{neq}}}$$

The effective relaxation time is solved analytically from the quadratic closure relation:

$$\tau_{\text{eff}} = \frac{1}{2} \left( \tau_0 + \sqrt{\tau_0^2 + \frac{18 C_s^2 Q}{\rho}} \right)$$

where $C_s \in [0, 0.25]$ is the Smagorinsky constant.

---

## 2. Boundary Conditions

1. **No-Slip and Moving-Wall Bounce-Back (Ladd Method):**
   During the pull-streaming step, if a fluid node $\mathbf{x}$ pulls along direction $q$ from a solid node $\mathbf{x} - \mathbf{c}_q$, the outgoing post-collision population in the opposite direction $\bar{q}$ is reflected back with a momentum correction for moving walls (such as the lid-driven cavity or moving wind-tunnel ground plane) translating at velocity $\mathbf{u}_w$:
   $$f_q(\mathbf{x}, t + \Delta t) = f_{\bar{q}}^*(\mathbf{x}, t) + \frac{2 w_q \rho_0}{c_s^2} (\mathbf{c}_q \cdot \mathbf{u}_w) = f_{\bar{q}}^*(\mathbf{x}, t) + 6 w_q (\mathbf{c}_q \cdot \mathbf{u}_w)$$

2. **Non-Equilibrium Extrapolation Inlet and Outlet (Guo et al.):**
   * **Inlet ($x = 0$):** Velocity is prescribed to $\mathbf{u}_{\text{in}}$, while density $\rho_1$ and non-equilibrium perturbations are extrapolated from the adjacent interior fluid layer ($x = 1$):
     $$f_q(0, y, z) = f_q^{\text{eq}}(\rho_1, \mathbf{u}_{\text{in}}) + \left[ f_q^*(1, y, z) - f_q^{\text{eq}}(\rho_1, \mathbf{u}_1) \right]$$
   * **Outlet ($x = N_x - 1$):** Reference pressure is anchored at $\rho_{\text{out}} = 1.0$, while velocity $\mathbf{u}_{N_x - 2}$ and non-equilibrium components are extrapolated from $x = N_x - 2$ to minimize acoustic wave reflections.

3. **Outlet Viscous Sponge Layer:**
   Over the final $14\%$ of the streamwise domain ($x \ge 0.86 N_x$), the baseline relaxation time $\tau_0$ is smoothly ramped quadratically toward $\tau_{\text{sponge}} = 0.90$ to dissipate vortical structures prior to exit.

4. **Transverse Periodicity:**
   The transverse axes ($y, z$) wrap periodically via precomputed modular index lookup tables unless capped by solid boundary flags.

---

## 3. Software Architecture and Parallel Execution

### 3.1 Spatial Slab Decomposition (`MessageChannel` Pipeline)
Because cross-origin isolation (`SharedArrayBuffer`) is frequently restricted in sandboxed browser environments, parallel execution is implemented via **1D spatial domain decomposition** along the longest axis ($x$).

* The global grid of dimensions $N_x \times N_y \times N_z$ is partitioned into $T$ contiguous slabs of width $w_i$ ($i \in \{0, \dots, T-1\}$), each flanked by a 1-cell ghost halo layer ($x_{\text{local}} \in \{0, w_i + 1\}$).
* Adjacent Web Workers communicate directly over dedicated `MessageChannel` ports without routing halo data through the main UI thread.
* **Minimal Halo Packing:** At each timestep, only the **5 populations** whose lattice velocity vector crosses the slab interface are packed and transferred using zero-copy `ArrayBuffer` ownership transfer (`postMessage(..., [buffer])`) with buffer pool recycling:
  * Left boundary ($x_{\text{local}} = 1 \to$ left neighbor): $q \in \{2, 8, 10, 12, 14\}$ ($c_{qx} = -1$)
  * Right boundary ($x_{\text{local}} = w_i \to$ right neighbor): $q \in \{1, 7, 9, 11, 13\}$ ($c_{qx} = +1$)
* **Event-Driven Step Synchronization:** Each worker maintains per-neighbor FIFO arrival queues (`qL`, `qR`). A worker advances timestep $n$ strictly when halo packets for step $n$ are available on both interfaces, ensuring bit-exact numerical equivalence regardless of thread count $T$.

### 3.2 Automatic Worker Probe and Main-Thread Fallback
At initialization, `probeWorkers()` constructs an inline `Blob` URL from the serialized solver core and executes a 2-second `ping`/`pong` handshake. If Content Security Policy (CSP) directives prohibit `blob:` workers, the engine seamlessly falls back to executing a single full-domain slab on the main thread using asynchronous batch yielding.

### 3.3 Custom Geometry Ingestion and Voxelization
* **Analytic Signed Distance Fields (SDF):** Built-in geometries (Sphere, Cylinder, Yawed Cube, NACA Airfoil, and the composite Formula 1 vehicle) evaluate exact or smooth-minimum (`smin`) signed distances $\phi(\mathbf{x})$. Nodes with $\phi(\mathbf{x}) \le 0$ are flagged solid, while a continuous surface mask $M(\mathbf{x}) = \text{clamp}(128 - 70\phi(\mathbf{x}), 0, 255)$ is uploaded for sub-voxel surface reconstruction.
* **3D Mesh Voxelization (`.STL` / `.OBJ`):** Uploaded triangle meshes are normalized to the unit bounding cube, rotated, and scan-converted along $x$-rays using Möller–Trumbore barycentric intersection tests per $(y, z)$ column, followed by a two-pass separable 3D box filter to generate smooth surface normals.
* **2D Silhouette Extrusion:** Rasterized canvas drawings are extruded symmetrically along the spanwise $z$-axis and mapped onto the lattice grid.

---

## 4. Derived Fields and Visualization Pipeline

### 4.1 Derived Scalar Quantities
At the completion of each simulation batch, the main thread computes spatial derivatives via second-order central finite differences on the interleaved $(\mathbf{u}, \rho)$ macroscopic field and quantizes the chosen scalar into an 8-bit `R8` 3D texture:

1. **Velocity Magnitude:** $|\mathbf{u}| = \sqrt{u_x^2 + u_y^2 + u_z^2}$
2. **Vorticity Magnitude:** $|\boldsymbol{\omega}| = |\nabla \times \mathbf{u}| = \sqrt{\left(\frac{\partial u_z}{\partial y} - \frac{\partial u_y}{\partial z}\right)^2 + \left(\frac{\partial u_x}{\partial z} - \frac{\partial u_z}{\partial x}\right)^2 + \left(\frac{\partial u_y}{\partial x} - \frac{\partial u_x}{\partial y}\right)^2}$
3. **Q-Criterion (Vortex Core Identification):** Decomposing $\nabla \mathbf{u} = \mathbf{S} + \boldsymbol{\Omega}$ into symmetric strain-rate and antisymmetric rotation-rate tensors, coherent vortex tubes are isolated where rotation dominates strain:
   $$Q = \max\left(0,\; \frac{1}{2}\left(\|\boldsymbol{\Omega}\|_F^2 - \|\mathbf{S}\|_F^2\right)\right)$$
4. **Pressure Perturbation:** $\Delta p = c_s^2 (\rho - \bar{\rho})$, mapped symmetrically around $0.5$ using a diverging colormap.

Dynamic range compression is maintained automatically via a 256-bin histogram that tracks an exponential moving average of the **99.6th percentile** field value.

### 4.2 WebGL2 Volumetric Raymarcher
The 3D fluid domain is rendered in a single fragment pass over a full-screen triangle:
1. **Ray–Box Intersection:** View rays $\mathbf{r}(t) = \mathbf{o} + t\mathbf{d}$ are reconstructed by unprojecting normalized device coordinates through $(\mathbf{P}\mathbf{V})^{-1}$ and intersected against the domain's axis-aligned bounding box $[-\mathbf{H}, +\mathbf{H}]$.
2. **Jittered Front-to-Back Compositing:** Starting at $t_{\text{enter}} + \Delta t \cdot \xi$ (with screen-space white-noise jitter $\xi \in [0,1)$ to suppress wood-grain banding), the ray marches through the `R8` scalar texture (`uVol`) and `R8` obstacle mask (`uMask`), accumulating color $\mathbf{C}$ and opacity $\alpha$ via Beer–Lambert absorption:
   $$\alpha_i = 1 - \exp\left(-\tau_{\text{tf}}(s_i) \cdot \rho_{\text{scale}} \cdot \Delta t\right), \qquad \mathbf{C} \leftarrow \mathbf{C} + (1 - \alpha)\alpha_i \mathbf{c}_i, \qquad \alpha \leftarrow \alpha + (1 - \alpha)\alpha_i$$
3. **Sub-Voxel Obstacle Surface Reconstruction:** When $M(\mathbf{r}(t)) > 0.5$, five iterations of interval bisection refine the iso-surface intersection $t_{\text{hit}}$. Surface normals are computed from the central-difference gradient of the smoothed 3D mask texture, $\mathbf{n} = -\nabla M / \|\nabla M\|$, and shaded with dual directional diffuse lighting and a Fresnel rim term.
4. **Depth-Consistent Slice Planes and RK2 Tracers:** Orthogonal $X$, $Y$, and $Z$ cross-sectional planes are composited analytically at their exact ray intersection distances. The fragment shader writes `gl_FragDepth` from the nearest solid or opaque slice hit, allowing 3D Lagrangian tracer particles—advected via second-order Runge–Kutta (**RK2** midpoint) integration with trilinear velocity interpolation—to be hardware depth-tested and occluded behind solid obstacles.

---

## 5. Verification and Numerical Stability

Prior to deployment, the solver kernel was validated against analytical and decomposition benchmarks:
* **Domain Decomposition Invariance:** Comparing $T = 1$, $T = 3$, and $T = 5$ slab partitions over 40 timesteps across wind-tunnel, cavity, and periodic domains confirmed a maximum floating-point deviation of $0.0$ across all macroscopic fields.
* **Taylor–Green Vortex Decay:** On a periodic $32^3$ lattice at $\nu = 0.02$, the kinetic energy decay ratio $E(t)/E(0)$ matched the analytical Navier–Stokes dissipation law $E(t) = E(0)\exp(-6\nu k^2 t)$ within $1.8\%$.
* **High-Reynolds Stability:** With the TRT odd-mode clamp ($\omega^- \ge 1.0$) and Smagorinsky closure ($C_s = 0.12$), simulations at $\text{Re} = 1200$ ($\tau_0 \approx 0.503$) remain stable over multi-thousand-step runs without acoustic divergence.