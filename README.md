# diode_sim

1D drift-diffusion simulator for a silicon p-n diode, written in Julia.

It solves Poisson's equation together with the electron and hole continuity equations on a uniform grid, and gives the potential, field, carrier densities, charge and current density along the device, plus the I-V curve.

A follow-up to my earlier project, mos-cv (on my profile). The current-calculation issues noted in earlier versions of this README are fixed.

![Equilibrium state at 0 V](docs/state_0V.png)

![|J| vs applied voltage](docs/iv_curve.png)

## Model

- Abrupt junction at the middle of the device: p-side doped `N_A`, n-side doped `N_D`.
- Potential `v` referenced to the intrinsic level, so in equilibrium `n = n_i exp(v/Vt)`.
- Ohmic contacts: carrier densities fixed at their equilibrium values, contact potentials `∓Vt ln(N/n_i)` plus the applied voltage.
- Currents by Scharfetter-Gummel discretisation.
- SRH recombination with a midgap trap and lifetime `tau`; optional uniform generation `Gr`.
- Constant mobilities, constant permittivity, 300 K. SI units throughout (doping in m⁻³).
- Backward-Euler time stepping with growing `dt`, run until steady state.

## Solvers

- **Gummel** (default): decoupled. Nonlinear Poisson, then electron and hole continuity, repeated until the potential stops changing. Stalls when `dt` is much smaller than about 1e-7 s, and needs extra iterations at high forward bias.
- **Fully coupled Newton** (`coupled=true`): solves `v`, `n`, `p` together using a sparse Jacobian. Works for any `dt` and any bias tried (−2 V to +2 V).

Both give the same steady state, to about 1e-15.

## Usage

```julia
using diode_sim

params = diode_sim.Parameters(n=256, dx=1e-6, N_A=2.1e18, N_D=2.1e18, tau=1e-6, Gr=0.0)

s = diode_sim.run_sim(params, 0.4, 0.0; coupled=true)   # 0.4 V on the p contact
diode_sim.plotstate(params, s)                          # opens a plot window, waits for Enter

v, J = diode_sim.iv_curve(params; coupled=true)         # sweep v_start:v_end in v_steps points
```

Or run the example script:

```sh
julia --project=. scripts/run.jl
```

`iv_curve` runs the bias points on separate threads: start Julia with `-t auto`.

### Parameters

| Field | Default | Meaning |
|---|---|---|
| `n` | 128 | grid nodes |
| `dx` | 1e-6 | grid spacing (m) |
| `N_A`, `N_D` | 2.1e18 | doping (m⁻³) |
| `tau` | 1e-6 | SRH lifetime (s) |
| `Gr` | 1e16 | uniform generation rate (m⁻³ s⁻¹) |
| `dt`, `dt_growth`, `dt_max` | 1e-6, 1.5, 1e-3 | first time step (s), growth factor, cap |
| `t_steps` | 30 | time steps |
| `v_start`, `v_end`, `v_steps` | -2, 2, 20 | I-V sweep |

## Accuracy

With the device length fixed at 256 µm, the current at `dx = 1 µm` (n=256) is within 1% of the result at `dx = 0.125 µm` (n=2048). Use n=1024 if you need about 0.1%. Error falls roughly in proportion to `dx`.

Only the steady-state results are checked. Transients don't include displacement current and haven't been validated.

## Tests

```sh
julia --project=. -e 'using Pkg; Pkg.test()'
```

The tests check the coupled Jacobian against finite differences, check that the coupled and Gummel steady states agree at several biases, and check that the coupled solver converges from `dt = 1e-12` across −2 V to +2 V.

## Layout

| File | Contents |
|---|---|
| `src/definations.jl` | constants, `Parameters`, `State`, doping, initial state, SRH, current densities |
| `src/poisson.jl` | Poisson residual and Gummel nonlinear Poisson step |
| `src/continuity.jl` | continuity residuals and Jacobians, Gummel continuity step |
| `src/coupled.jl` | fully coupled Newton solver |
| `src/diode_sim.jl` | `run_sim`, `iv_curve` |
| `src/io.jl` | `plotstate` |
