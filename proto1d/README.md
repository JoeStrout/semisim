# 1D prototype

A small MiniScript prototype of the engine in `../notes/semiconductor_simulation_design.md`,
reduced to one dimension. It is the float64 reference for the later C++ (float32) code; see
`../notes/gpu_compute.md`.

- `semi1d.ms`: the solver: finite volumes, Scharfetter-Gummel fluxes, SRH recombination,
  ohmic and gate contacts, Gummel and fully coupled Newton iteration, backward Euler with
  step rejection.
- `tests.ms`: headless validation (stages 1-4 of the design doc, plus a transient).
  Run with `../raylib-miniscript tests.ms`; takes about 1.5 s.
- `view.ms`: interactive viewer (`../raylib-miniscript view.ms`). Keys are listed at the top of
  the file. `view.ms --shot out.png [device] [bias]` saves a screenshot and quits.

Linear solves use the `semisim` plugin's `bandSolve` when the engine has it (the build in
`../build/`), and fall back to `Matrix.solve` (dense: fine at 1D sizes) otherwise. Setting
`semi1d.params.single = 1` makes the Newton solves float32; see `../notes/gpu_compute.md` for
what that showed. Apart from the solves, everything
else is plain loops, since `Matrix` has no elementwise `exp` or neighbor stencils. Note
that MiniScript has no `exp` (the code uses `E^x`), and `log(x)` is base 10 (`log(x, E)` is
the natural log).

## Units and parameters

Scaled units: potential in VT, density in the moderate doping N0, length in Debye lengths,
permittivity relative to silicon, time in LD^2/(mu0 VT). See the header of `semi1d.ms`.

| Parameter | Value | Why |
|---|---|---|
| `ni` | 1e-5 | Built-in potential 23 VT (about 0.6 V). With 1e-4, generation current swamped diffusion current and junctions barely rectified. |
| `tau` | 1000 | Diffusion length about 30 LD, longer than the test devices. |
| `mun`, `mup` | 1, 0.35 | Roughly silicon's mobility ratio. |
| Oxide | 0.5 LD, 2 cells | Cox / eps_si = 0.67 LD^-1; threshold about 22 VT on NA = 1. |
| Mesh | 0.5 LD (0.25 in MOS) | A few cells per Debye length. |

## What the tests show

- Capacitor: Q/V matches eps/L exactly.
- Resistor: R = L/(mu n) to 4 digits; zero current at zero bias (about 1e-14).
- P-N junction: correct built-in potential; zero equilibrium current; rectification about
  5000:1 at +/-16 VT; ideality factor about 1.26 (recombination plus diffusion), reverse
  current nearly saturated.
- MOS capacitor: accumulation, depletion and inversion appear by themselves; the
  low-frequency C-V curve dips to about 0.21 Cox and recovers to about 0.88 Cox.
- Transient: total current (conduction plus displacement) agrees at both contacts to
  about 1e-10, and the transient settles to the DC solution.

## Solver lessons for the C++ version

- Gummel iteration is fine for DC from a poor start, but it stalls in strong inversion and
  crawls when the time step is shorter than the dielectric relaxation time. The coupled
  Newton solve fixed both; the C++ engine should plan on Newton (or Newton-Krylov) for
  transients from the start, with Gummel only as a DC starting method.
- Convergence must check carrier densities as well as potential: minority carriers can
  still be moving when the potential has settled, and the current mismatch shows it.
- An instant voltage step gives an (accurate) huge displacement-current spike; ramp biases
  over a short time when measuring.
