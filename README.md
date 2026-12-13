# diode_sim

1D drift-diffusion simulator for a silicon p-n diode, written in Julia.

It solves Poisson's equation together with the electron and hole continuity equations on a uniform grid, and gives the potential, field, carrier densities, charge and current density along the device, plus the I-V curve.

A follow-up to my earlier project, mos-cv (on my profile). The current-calculation issues noted in earlier versions of this README are fixed.

![Potential, field, carriers and current of the default diode at -1, 0 and 0.4 V](docs/bias_states.png)

Full results and plots: [Results](#results).

## Model

- Any 1D doping profile, given as a function `doping(x) = N_D - N_A` (m⁻³). Default: abrupt junction at the middle, p-side `N_A`, n-side `N_D`.
- Potential `v` referenced to the intrinsic level, so in equilibrium `n = n_i exp(v/Vt)`.
- Ohmic contacts: carrier densities fixed at their equilibrium values for the local doping. The contact potential is `Vt asinh(C/2n_i)` (C = net doping there) plus the applied voltage.
- Currents by Scharfetter-Gummel discretisation.
- SRH recombination with a midgap trap and lifetime `tau`; optional uniform generation `Gr`.
- Constant mobilities, constant permittivity, 300 K. SI units throughout (doping in m⁻³).
- Backward-Euler time stepping with growing `dt`, run until steady state.

## Solvers

- **Gummel** (default): decoupled. Nonlinear Poisson, then electron and hole continuity, repeated until the potential stops changing. Stalls when `dt` is much smaller than about 1e-7 s, and needs extra iterations at high forward bias.
- **Fully coupled Newton** (`coupled=true`): solves `v`, `n`, `p` together using a sparse Jacobian. Works for any `dt` and any bias tried (−2 V to +2 V). Start it with a small first step, `dt=1e-12`, and `t_steps=60` so `dt` grows to steady state. Larger first steps can fail: 1e-6 fails at forward bias on p-i-n, and 1e-9 fails above about 1 V when doping is 1e23 m⁻³ or more (dielectric relaxation time there is ~1e-14 s).

Both give the same steady state, to about 1e-15.

## Usage

```julia
using diode_sim

params = diode_sim.Parameters(n=256, dx=1e-6, N_A=2.1e18, N_D=2.1e18, tau=1e-6, Gr=0.0)

s = diode_sim.run_sim(params, 0.4, 0.0; coupled=true)   # 0.4 V on the p contact
diode_sim.plotstate(params, s)                          # opens a plot window, waits for Enter

v, J = diode_sim.iv_curve(params; coupled=true)         # sweep v_start:v_end in v_steps points
```

### Custom devices

Pass `doping`, a function of position `x` in metres measured from the left contact, that returns `N_D - N_A` in m⁻³. Nodes sit at `x = (i-1)*dx`, so the device is `(n-1)*dx` long. Put abrupt steps between nodes: a step placed exactly on a node can fall on either side because of floating-point rounding.

```julia
base = (n=256, dx=1e-6, tau=1e-6, Gr=0.0, dt=1e-12, t_steps=60)

pin    = diode_sim.Parameters(; base..., doping = x -> x < 100.5e-6 ? -1e21 : x > 155.5e-6 ? 1e21 : 0.0)
graded = diode_sim.Parameters(; base..., doping = x -> 1e22 * (x - 127.5e-6) / 127.5e-6)
nnp    = diode_sim.Parameters(; base..., doping = x -> x < 60.5e-6 ? 1e22 : x < 127.5e-6 ? 1e20 : -1e21)

s = diode_sim.run_sim(pin, 0.5, 0.0; coupled=true)
```

`run_sim(params, v_left, v_right)` applies voltage to the contacts: positive current flows left to right. On a device whose left contact is n-type, positive `v_left` is reverse bias.

Or run the example script:

```sh
julia --project=. scripts/run.jl
```

Regenerate every figure in `docs/` and print the result tables below (about 2.5 min):

```sh
julia -t auto --project=. scripts/make_figures.jl
```

`iv_curve` runs the bias points on separate threads: start Julia with `-t auto`.

### Parameters

| Field | Default | Meaning |
|---|---|---|
| `n` | 128 | grid nodes |
| `doping` | abrupt junction at mid-device | net doping `N_D - N_A` as a function of `x` (m⁻³) |
| `dx` | 1e-6 | grid spacing (m) |
| `N_A`, `N_D` | 2.1e18 | doping for the default profile (m⁻³); not used by a custom `doping` |
| `tau` | 1e-6 | SRH lifetime (s) |
| `Gr` | 1e16 | uniform generation rate (m⁻³ s⁻¹) |
| `dt`, `dt_growth`, `dt_max` | 1e-6, 1.5, 1e-3 | first time step (s), growth factor, cap |
| `t_steps` | 30 | time steps |
| `v_start`, `v_end`, `v_steps` | -2, 2, 20 | I-V sweep |

## Results

All results from `scripts/make_figures.jl`, coupled solver, `tau = 1e-6` s, `Gr = 0`. Currents are in A/m²: 1 A/m² = 1e-4 A/cm².

### Default diode

N_A = N_D = 2.1e18 m⁻³ (2.1e12 cm⁻³), 256 µm long, n=256, dx=1 µm. Built-in voltage 0.2715 V.

The figure at the top shows the internal state. At reverse bias the depletion region widens and the peak field grows. At 0.4 V forward, minority carriers are injected across the whole device, and the total current is constant along x while it shifts between electrons and holes.

![I-V curve, coupled and Gummel](docs/iv_curve.png)

| V (V) | J (A/m²) |
|---|---|
| -2.0 | -0.03408 |
| -1.5 | -0.02858 |
| -1.0 | -0.0222 |
| -0.5 | -0.0143 |
| 0.0 | 0 |
| 0.5 | 45.99 |
| 1.0 | 272.2 |
| 1.5 | 666.6 |
| 2.0 | 1168 |

Gummel and coupled agree to 1.9e-08 (relative) at every bias point. Reverse current is generation in the depletion region and grows as the depletion region widens with reverse bias. Forward current is exponential up to about Vbi, then limited by high injection and the resistance of the lightly doped bulk.

### Grid convergence

Device length fixed at 256 µm, error relative to n=4096.

![Grid convergence](docs/grid_convergence.png)

| n | dx (µm) | -1.0 V | 0.2 V | 0.6 V | 1.0 V |
|---|---|---|---|---|---|
| 128 | 2 | 0.29% | 0.53% | 1.9% | 1.6% |
| 256 | 1 | 0.071% | 0.3% | 0.92% | 0.84% |
| 512 | 0.5 | 0.016% | 0.15% | 0.43% | 0.4% |
| 1024 | 0.25 | 0.0033% | 0.065% | 0.18% | 0.17% |
| 2048 | 0.125 | 0.0005% | 0.022% | 0.061% | 0.058% |

Error falls roughly in proportion to `dx`. The likely cause is the grid layout, not the discretisation of the equations: the junction position and device length shift by a fraction of `dx` as the grid changes. n=256 is within 1%; use n=1024 for about 0.2%.

### Doping sweep

Symmetric abrupt junctions, n=512, `dx` = ¼ of the Debye length, so heavier doping means a shorter device.

![Forward I-V vs doping](docs/doping_sweep.png)

| N_A = N_D (m⁻³) | length (µm) | Vbi (V) | J(0.5 V) (A/m²) | J(1.2 V) (A/m²) |
|---|---|---|---|---|
| 1e+21 | 16.5 | 0.590 | 2671 | 3.538e+06 |
| 1e+22 | 5.22 | 0.709 | 904.9 | 7.712e+07 |
| 1e+23 | 1.65 | 0.828 | 289.8 | 1.514e+09 |
| 1e+24 | 0.522 | 0.947 | 92.6 | 2.528e+10 |

Heavier doping raises Vbi and lowers the low-bias current. At high bias, heavier doping gives far more current because the devices are shorter and less resistive.

From about 1e23 m⁻³ upward, reverse and near-zero currents are below the solver's rounding noise (~1e-3 to 1e-2 A/m²), so they are not shown. The kink at low voltage for 1e24 m⁻³ is that noise. Forward currents above that level are reliable.

### Custom devices

Equilibrium carrier densities of each device, and forward I-V (bias on the p contact, current sign flipped where the p contact is on the right).

![Devices](docs/devices.png)

| device | reverse J at −1 V (A/m²) | J(0.5 V) (A/m²) | J(1.2 V) (A/m²) |
|---|---|---|---|
| abrupt p-n | 0.0222 | 45.84 | 412.3 |
| one-sided p⁺n | 0.001901 | 444.8 | 2.901e+04 |
| p-i-n | 0.03587 | 644.7 | 9.605e+04 |
| linear graded | 0.00203 | 363.6 | 5.116e+05 |
| n⁺-n-p | 0.0019 | 597.7 | 1.682e+05 |

### Cost

Time per bias point at 0.4 V, one thread, device length 256 µm. The coupled solver here starts at `dt=1e-12` and takes 60 time steps; Gummel starts at `dt=1e-6` and takes 30. `iv_curve` runs bias points in parallel.

| n | Gummel (s) | coupled (s) |
|---|---|---|
| 256 | 0.10 | 0.37 |
| 1024 | 0.36 | 1.45 |
| 4096 | 1.42 | 5.83 |

Time and memory grow faster than linearly in n: each Newton step rebuilds the Jacobian and copies arrays.

### Limits

- Constant mobilities, no band-gap narrowing, Boltzmann statistics: results above about 1e24 m⁻³ (1e18 cm⁻³) show trends, not accurate numbers.
- Only steady state is checked. Transients don't include displacement current.
- At heavy doping, reverse current is lost in rounding noise (see doping sweep).

## Tests

```sh
julia --project=. -e 'using Pkg; Pkg.test()'
```

The tests check the coupled Jacobian against finite differences, check that the coupled and Gummel steady states agree at several biases, check that the coupled solver converges from `dt = 1e-12` across −2 V to +2 V, and check that a custom doping profile mirrored left-to-right gives the opposite current.

## Layout

| File | Contents |
|---|---|
| `src/definations.jl` | constants, `Parameters`, `State`, doping profile, equilibrium densities and contacts, initial state, SRH, current densities |
| `src/poisson.jl` | Poisson residual and Gummel nonlinear Poisson step |
| `src/continuity.jl` | continuity residuals and Jacobians, Gummel continuity step |
| `src/coupled.jl` | fully coupled Newton solver |
| `src/diode_sim.jl` | `run_sim`, `iv_curve` |
| `src/io.jl` | `plotstate` |
| `scripts/run.jl` | example run |
| `scripts/make_figures.jl` | regenerates `docs/*.png` and the result tables |
