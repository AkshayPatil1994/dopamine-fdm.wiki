# Lagrangian Particles

One-way coupled Lagrangian point particles ([particles.f90](https://github.com/AkshayPatil1994/dopamine-fdm/blob/main/src/particles.f90)): passive tracers and inertial particles (sediment grains, bubbles, droplets, floating debris) carried by the resolved flow. The input reference is the [`&PARTICLES`](Input-Parameters#particles) table; this page gives the model, the numerics, how to set a case up and what the solver writes. Particles are off unless `particles_active = 1`, and then the solver is untouched (a strict no-op).

## 1. Model

### 1.1 What is and is not modelled

- **One-way coupling.** The particles feel the fluid; the fluid does not feel them. There is no momentum feedback, no particle–particle collision and no volume displacement, so the model is meant for dilute suspensions.
- **Point particles.** The particle is smaller than the grid cell (`particle_diam` ≪ Δ). Its size enters only through the response time and the drag correlation.
- **Frozen carrier field.** Particles advance once per full time step, after the final pressure projection, against the post-step velocity `U, V, W`. The fluid velocity is not interpolated in time within the step.
- **Gravity** acts along −y with the single `grav` of `&PHYSICS` (the same value used by sediment, Boussinesq buoyancy and the VOF solver).

### 1.2 Fluid velocity at the particle

`U`, `V` and `W` live on the staggered MAC grid (U on x-faces, V on y-faces, W on z-faces). Each component is interpolated trilinearly from its own staggered nodes to the particle position `x_p`:

```math
\mathbf{u}_f(\mathbf{x}_p) = \big(\,\mathcal{I}_U[U],\ \mathcal{I}_V[V],\ \mathcal{I}_W[W]\,\big)(\mathbf{x}_p).
```

The fields are padded by one extra plane on each x and z side (from the neighbouring rank, the periodic partner or by clamping at a non-periodic edge) so the value at a position displaced by up to about one step of travel does not depend on the rank layout.

### 1.3 Tracers (`particle_mode = 0`)

A tracer moves with the fluid, $`d\mathbf{x}_p/dt = \mathbf{u}_f(\mathbf{x}_p)`$, integrated with a self-contained third-order Runge–Kutta scheme (Kutta's RK3, stage velocities at $`\mathbf{x}_0`$, $`\mathbf{x}_0 + \tfrac{\Delta t}{2}\mathbf{k}_1`$ and $`\mathbf{x}_0 - \Delta t\,\mathbf{k}_1 + 2\Delta t\,\mathbf{k}_2`$):

```math
\mathbf{x}^{n+1} = \mathbf{x}^n + \tfrac{\Delta t}{6}\,(\mathbf{k}_1 + 4\mathbf{k}_2 + \mathbf{k}_3).
```

The stored particle velocity is $`\mathbf{k}_1`$ and the stored acceleration is $`(\mathbf{k}_3-\mathbf{k}_1)/\Delta t`$, the convective acceleration along the trajectory. The inertial parameters (`particle_diam`, `particle_rho`, `particle_rho_f`) play no role for a tracer.

### 1.4 Inertial particles (`particle_mode = 1`)

The reduced Maxey–Riley equation keeps Stokes drag with the Schiller–Naumann finite-Reynolds correction and the buoyancy-reduced weight:

```math
\frac{d\mathbf{v}_p}{dt} = \frac{\mathbf{u}_f - \mathbf{v}_p}{\tau_{\mathrm{eff}}} + \mathbf{a},
\qquad
\mathbf{a} = -g\Big(1 - \frac{\rho_f}{\rho_p}\Big)\hat{\mathbf{y}} \;[+\ \text{added mass}],
```

with

```math
\tau_p = \frac{\rho_p d_p^2}{18\,\rho_f\,\nu},
\qquad
\mathrm{Re}_p = \frac{\lVert\mathbf{u}_f - \mathbf{v}_p\rVert\,d_p}{\nu},
\qquad
\tau_{\mathrm{eff}} = \frac{\tau_p}{1 + 0.15\,\mathrm{Re}_p^{0.687}}.
```

$`\rho_p`$ = `particle_rho`, $`\rho_f`$ = `particle_rho_f`, $`d_p`$ = `particle_diam`, $`\nu`$ = `nu` of `&PHYSICS` (`vof_nu_l` when `vof_flow = 1`). The Schiller–Naumann form is valid for $`\mathrm{Re}_p \lesssim 1000`$.

**Exact integrator.** $`\mathbf{u}_f`$, $`\tau_{\mathrm{eff}}`$ and $`\mathbf{a}`$ are frozen at the start of the step, which makes the ODE linear. Its exact solution over $`\Delta t`$ is used for each component:

```math
\mathbf{v}_t = \mathbf{u}_f + \mathbf{a}\tau_{\mathrm{eff}},\qquad
\mathbf{v}^{n+1} = \mathbf{v}_t + (\mathbf{v}^n-\mathbf{v}_t)\,e^{-\Delta t/\tau_{\mathrm{eff}}},
```
```math
\mathbf{x}^{n+1} = \mathbf{x}^n + \mathbf{v}_t\Delta t + \tau_{\mathrm{eff}}(\mathbf{v}^n-\mathbf{v}_t)\big(1-e^{-\Delta t/\tau_{\mathrm{eff}}}\big).
```

It is unconditionally stable, so there is no sub-cycling and no time-step limit from $`\tau_p \ll \Delta t`$ (the particle then follows $`\mathbf{v}_t`$, the fluid velocity plus the settling velocity $`\mathbf{a}\tau_{\mathrm{eff}}`$). Particles are released at rest ($`\mathbf{v}_p = 0`$), not at the local fluid velocity. The stored acceleration is the exact total acceleration at the start of the step.

The response time against the flow time scales is the usual guide: $`\mathrm{St} = \tau_p/\tau_f`$ ≪ 1 tracks the flow, ≈ 1 gives preferential concentration and turbophoresis, ≫ 1 ignores the turbulence. For wall flows use $`\mathrm{St}^+ = \tau_p u_\tau^2/\nu`$ (the bundled `particle_channel_turbophoresis` case has $`\mathrm{St}^+ \approx 25`$).

**Options on top of the drag and weight**

- `particle_added_mass = 1`: adds $`\tfrac12(\rho_f/\rho_p)\,(\mathbf{u}_f - \mathbf{u}_{f,\mathrm{old}})/\Delta t`$ to $`\mathbf{a}`$, with $`\mathbf{u}_{f,\mathrm{old}}`$ the start-of-previous-step field at the particle. This is the local $`\partial \mathbf{u}/\partial t`$ only: the convective $`(\mathbf{u}\cdot\nabla)\mathbf{u}`$ term of the material derivative and the $`(1+\tfrac12\rho_f/\rho_p)`$ factor on the particle inertia are deliberately omitted, so it is a first correction for light particles, not the full added-mass force.
- `particle_brownian = 1`: isotropic Stokes–Einstein random kick added to the position: $`D = k_B T/(3\pi\mu_f d_p)`$ with $`T`$ = `particle_temp_abs` and $`\mu_f = \rho_f \nu`$; each axis gets a Gaussian displacement of standard deviation $`\sqrt{2D\Delta t}`$. Matters below about a micron.
- `particle_boussinesq_coupling = 1`: the buoyancy term uses the local fluid density $`\rho_f(1-\beta_T (T-T_{ref}))`$ at the particle (needs `boussinesq_flag >= 1`). Drag and $`\tau_p`$ keep `particle_rho_f`. One-way.
- `sgs_particle_model = 1`: adds an SGS velocity fluctuation to $`\mathbf{u}_f`$ in the drag (or in the tracer velocity); see 1.5.

Not modelled: Saffman–Mei lift, Basset history, Faxén corrections, particle rotation, finite-size effects.

### 1.5 Sub-grid dispersion (`sgs_particle_model = 1`)

With LES the resolved velocity lacks the sub-grid fluctuation, which under-disperses particles. Each particle carries a persistent fluctuation $`\mathbf{u}'`$ evolved by a simplified isotropic Langevin equation (Thomson / Weil–Sullivan–Moeng):

```math
d\mathbf{u}' = -\frac{\mathbf{u}'}{T_L}\,dt + \sqrt{C_0\,\varepsilon_{sgs}}\;d\mathbf{W},\qquad T_L = \frac{2\,k_{sgs}}{C_0\,\varepsilon_{sgs}},
```

with $`C_0`$ = `particle_langevin_C0` (2.1). The SGS kinetic energy and dissipation come from the eddy viscosity of the active closure at the particle through a mixing-length relation, $`k_{sgs} = (\nu_t/(C_k\Delta))^2`$ and $`\varepsilon_{sgs} = C_\varepsilon k_{sgs}^{3/2}/\Delta`$ with $`C_k = 0.1`$, $`C_\varepsilon = 1`$ and $`\Delta`$ the filter width (cube root of the cell volume). The update is explicit Euler (it assumes $`\Delta t \ll T_L`$). $`\mathbf{u}'`$ is zero where $`\nu_t`$ vanishes and is held constant over the sub-stages of a step. Needs `sgs_model /= 0` (aborts otherwise). It is a simple model and is not tuned to a specific flow; use it for LES only.

### 1.6 Domain boundaries

Handled per direction (`bc_particle_x/y/z`) after the position update:

| Code | Name | Action |
|---|---|---|
| `0` | periodic | the position wraps to the other side (and across ranks) |
| `1` | exit | the particle is removed (counted as *exited*) |
| `2` | reflect | the position is mirrored about the wall and the matching velocity component changes sign (specular, no energy loss) |
| `3` | absorb | the particle is removed (counted as *deposited*) |

`-1` (default) picks automatically: periodic where the fluid BC is periodic, otherwise exit in x and reflect in y and z. A particle older than `particle_max_age` is removed (counted as *exited*).

For an open inflow/outflow (`x_bc_type = 1`, `bc_particle_x = 1`) the population decays as particles leave. `particle_reinit_on_exit = 1` replaces each particle that leaves through the outflow by a new one at the inlet plane, at rest, with y uniform in the seed range and z uniform over the span, so the number of particles stays constant. The replacements are chosen from a hash of the new particle ID, so the result does not depend on the rank layout.

### 1.7 Immersed bodies

With an immersed body (`ibm_input_mode >= 1`) a particle with signed distance $`\phi<0`$ has penetrated the solid. It is pushed out along the interpolated unit normal $`\mathbf{n}=\nabla\phi/\lVert\nabla\phi\rVert`$ by the penetration depth plus half a cell, and then treated according to `particle_ibm_bc(id)` for the solid ID at that point:

- `1`: absorb: the particle is removed and added to the deposition profile
- `2`: reflect: $`\mathbf{v}\leftarrow \mathbf{v} - (1+e)(\mathbf{v}\cdot\mathbf{n})\mathbf{n}`$ with restitution $`e=\min(1,\tau_p/\tau_{crit})`$ and $`\tau_{crit}`$ = `particle_ibm_tau_crit`
- `3`: reflect (as `2`) if $`\lvert\mathbf{v}\rvert`$ exceeds `particle_resuspend_ucrit`, else absorb; a crude proxy for a pickup threshold

The restitution is a heuristic: small, light particles (small $`\tau_p`$) lose their normal velocity at the wall, heavy ones bounce. $`\tau_p`$ is computed from `particle_diam`, `particle_rho` and `particle_rho_f` also for tracers, so tracers with `particle_ibm_bc = 2` use those values (default `1e-4`, `2650`, `1000`) for the restitution. Use `particle_ibm_bc = 1` or set the parameters if that matters.

The collision runs before the domain boundary check. Absorbed particles are counted per streamwise cell in the deposition profile (see section 3).

### 1.8 Two-fluid flows (`vof_flow = 1`)

With the VOF solver the carrier fluid is the liquid (`particle_rho_f` must equal `vof_rho_l`, the viscosity is `vof_nu_l`). The phase at a particle is read from the liquid fraction $`C`$ interpolated to its position: $`C\ge 0.5`$ is liquid.

- **Default (`particle_free_surface = 0`)**: particles are liquid-only. They must be seeded where $`C\ge0.5`$ (otherwise the run aborts). A step that would end in the gas is cancelled: the particle returns to its start position and an outward normal velocity is mirrored about $`\mathbf{n} = -\nabla C/\lVert\nabla C\rVert`$ (evaluated at the start position). The particle stays under the surface.
- **`particle_free_surface = 1`** (inertial particles only): buoyant particles may leave the liquid, fly and re-enter. In the gas the particle is in free fall, $`d\mathbf{v}/dt = -g\hat{\mathbf{y}}`$ with an exact position update; there is no drag, no gas velocity, no SGS velocity and no Brownian motion by design. A liquid step that ends in the gas is redone: the $`C = 0.5`$ crossing is bisected on the start–end segment, the liquid model advances the particle to the crossing and the rest of $`\Delta t`$ is ballistic. The liquid model resumes at the first step that starts with $`C\ge0.5`$. There is no phase flag, so nothing is added to the restart file or the MPI payload, and seeds may lie in the gas. There is no surface-tension or Weber-number barrier: a light particle reaching the surface leaves with its rise speed $`w`$ and hops by about $`w^2/(2g)`$, with shrinking hops until it bobs at the surface. Details and checks: [Two-Phase-VOF.md](Two-Phase-VOF#particles-at-the-free-surface-particle_free_surface).

Particles do not alter the interface. Coupling the particle density to a mixture density is not done.

### 1.9 Parallel implementation

- A rank owns a particle if its (x, z) lies in the rank's cell-centre interior; y is never decomposed. Particles are exchanged with the halo neighbours (or the periodic partner) after every step, first in x and then in z.
- Particle IDs are unique and persist for the whole run. Seeds take IDs `0 ... n_particles_init-1`, replacements get the next global IDs.
- Seeding, reinjection and the order of events depend only on the particle ID, so the trajectories do not depend on the number of ranks or the layout (verified by the regression suite). The stochastic models (Brownian, SGS Langevin) use a per-rank random stream and so are statistically, not bitwise, rank independent.
- On a GPU build the particles run on the host: each step copies `U, V, W` (and the liquid fraction with `vof_flow = 1`, `Tscal` with the Boussinesq coupling, `Uo/Vo/Wo` with added mass) to the host.

## 2. Setting up a case

### 2.1 Choosing the model

| Want | Set |
|---|---|
| passive flow visualisation / Lagrangian statistics | `particle_mode = 0` |
| settling or inertial grains | `particle_mode = 1` with `particle_diam`, `particle_rho`, `particle_rho_f` |
| bubbles or light particles (`particle_rho < particle_rho_f`) | `particle_mode = 1`; they rise by buoyancy; with VOF add `particle_free_surface = 1` if they should break the surface |
| LES dispersion | add `sgs_particle_model = 1` (needs `sgs_model /= 0`) |
| sub-micron particles | add `particle_brownian = 1` and `particle_temp_abs` |
| stratified flow | add `particle_boussinesq_coupling = 1` (needs `boussinesq_flag >= 1`) |

The time step is limited by the flow only; the exponential integrator does not need $`\Delta t < \tau_p`$.

### 2.2 Seeding

`n_particles_init` particles are placed uniformly at random in the box `particle_seed_[xyz]min` to `particle_seed_[xyz]max` (an upper bound `< 0` means the full domain; a periodic direction is cut at its period). `particle_seed_seed` fixes the random sequence. Inertial particles start at rest and tracers take the local flow velocity on their first step. Seeds inside an immersed body are pushed out on the first step. With `vof_flow = 1` seeds must be in the liquid unless `particle_free_surface = 1`.

### 2.3 Minimal inputs

Tracers in a periodic channel:

```fortran
&PARTICLES
  particles_active = 1,
  n_particles_init = 5000,
  particle_seed_ymin = 0.05, particle_seed_ymax = 1.95,
  bc_particle_x = 0, bc_particle_y = 2, bc_particle_z = 0,
  particle_mode = 0,
/
```

Inertial sediment grains with LES dispersion and a no-slip floor (`examples/particle_channel_turbophoresis` is the full case):

```fortran
&PARTICLES
  particles_active = 1,  n_particles_init = 3000,
  particle_seed_ymin = 0.05, particle_seed_ymax = 1.95,
  bc_particle_x = 0, bc_particle_y = 2, bc_particle_z = 0,
  particle_mode = 1,
  particle_diam = 1.7e-3, particle_rho = 1000.0, particle_rho_f = 1.0,
  sgs_particle_model = 1,
/
```

Buoyant particles in a VOF tank that leave and re-enter the water:

```fortran
&PARTICLES
  particles_active = 1, n_particles_init = 12,
  particle_mode = 1, particle_diam = 5.0e-3, particle_rho = 200.0, particle_rho_f = 1000.0,
  particle_free_surface = 1, bc_particle_y = 2,
/
```

Particles in a flow with an inflow/outflow, kept at constant number:

```fortran
&PARTICLES
  particles_active = 1, n_particles_init = 20000,
  bc_particle_x = 1, particle_reinit_on_exit = 1,
  particle_mode = 1, particle_diam = 1.0e-4, particle_rho = 2650.0, particle_rho_f = 1000.0,
/
```

### 2.4 Checks the solver makes

The run aborts for `particle_mode` or `sgs_particle_model` outside 0–1; inertial particles with a non-positive diameter or density; `particle_added_mass` or `particle_brownian` with `particle_mode = 0`; `sgs_particle_model = 1` without an eddy-viscosity closure; `particle_boussinesq_coupling = 1` without `boussinesq_flag >= 1`; `particle_free_surface = 1` without `particle_mode = 1` and `vof_flow = 1`; and (`vof_flow = 1`, default mode) particles seeded in the gas. With `particles_active = 0` any particle switch that was set is listed in a warning and ignored, and `particle_ibm_bc` without an IBM is ignored with a warning.

### 2.5 Restart

At every full snapshot the solver also writes the latest state to `particle_restart_file`. With `restart = 1` and `particle_restart_load = 1` the particles are read back and redistributed to whichever ranks own them, so a restart may use a different rank layout (the regression `vof_part_restart` compares the state by ID). If the file is missing, fresh particles are seeded and a message is printed. `particle_restart_load = 0` always seeds fresh. Particle age is kept; the SGS fluctuation restarts from zero.

## 3. Output

| File | Content | When |
|---|---|---|
| `fields/<fileout>_particles.<step>` | binary snapshot: `int32` count N, then N `int32` IDs, then 10N `real64`: per particle `x y z u v w ax ay az age` | each full snapshot (`nsave` / `tsave`), with the field snapshot of the same step |
| `particle_restart_file` | same layout, latest state | overwritten at each full snapshot |
| `fields/particle_count.dat` | CSV `istep,t,exited,deposited,reinjected,active` (counts since the previous row) | every `nmonitor` steps |
| `particle_deposit_file` | CSV, one row `istep,t,` then the number of particles absorbed by the IBM in each streamwise cell since the previous row | IBM runs, every `nmonitor × particle_deposit_freq` steps |

`ax, ay, az` is the solver's acceleration (inertial: exact $`d\mathbf{v}/dt`$ at the start of the step; tracer: convective acceleration; free fall: $`-g`$). `u, v, w` is the particle velocity.

The Python tools read these files directly. `dopamine-post particles ...` and `dopamine_post.particles` (Tools: [`dopamine_post.particles`](Tools#dopamine_postparticles)) load the snapshots, plot tracks and clouds, make animations, and write an XDMF series for ParaView. `postProcessing/examples/xmf_particles.py` shows the particles with the flow field, and `xmf_time_synced.py` aligns fields and particles on physical time (see [Tools](Tools)).

## 4. Verification

| Test (regression suite) | What it checks |
|---|---|
| `part_tracer_small` | tracer RK3 path |
| `part_inertial_small` | exponential integrator, drag and settling |
| `part_ibm_small` | IBM collision and deposition |
| `part_outflow_small` | exit and inflow reinjection |
| `part_bouss_small` | Boussinesq buoyancy coupling |
| `vof_part_slosh`, `vof_part_buoy` | particles in a sloshing / buoyancy-driven two-fluid flow |
| `vof_part_jump` | free-surface mode: heavy particles seeded in the gas fall in and sink |
| `vof_part_restart`, `vof_restart_particles` | particle state by ID after a hot restart |
| all of the above | identical results on different rank layouts (`compare_particles.py`) |

Analytical checks documented in [Two-Phase-VOF.md](Two-Phase-VOF#particles-at-the-free-surface-particle_free_surface): a buoyant particle leaves a flat tank at its terminal rise speed, decelerates in air at exactly $`g`$ and reaches the apex $`w^2/(2g)`$.
