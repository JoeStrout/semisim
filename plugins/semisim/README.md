# semisim plugin: the C++ reference engine

The simulator's native code, compiled into raylib-miniscript (see `../README.md` for how
plugins work).

| File | What |
|---|---|
| `engine.h`, `engine.cpp` | The reference engine. Plain C++17, no MiniScript dependencies |
| `plugin.cpp` | MiniScript bindings: the `semisim` module |
| `test.ms` | Tests of `semisim.bandSolve` |

The engine is a port of `proto2d/semi2d.ms`, function by function, and the script stays
as its float64 oracle: `proto2d/tests_native.ms` runs both on the same devices and compares
every field. Scripts normally use the engine through `semi2d.ms`'s `Device` interface, not
these functions directly.

## The engine

- Rectangular 2D grid (column widths, row heights); materials silicon, oxide, vacuum and
  metal; net doping per cell.
- Metal is grouped into conductors by connectivity, and conductors into nodes by name.
  Nodes are driven or floating (KCL in DC if ohmic, fixed charge if not; charge balance in
  time steps).
- Equilibrium start (nonlinear Poisson), then fully coupled Newton on (phi, n, p) with
  Scharfetter-Gummel fluxes and SRH recombination; floating-node voltages are eliminated
  with a Schur complement. DC bias continuation with step halving; backward-Euler time
  steps, split in halves on failure.
- Precision: state and residuals in double; linear solves in float (the default from
  script) or double. With float64 residuals, a float32 linear solve still converges as
  fully as a float64 one on every test so far.

## The `semisim` module

| Function | Purpose |
|---|---|
| `create(hx, hz, mat, doping, names, workFn, params)` | Make a device from per-cell lists; labels metal, solves equilibrium; returns a handle |
| `nodes(dev)` | List of node maps: name, v, floating, q0, ohmic |
| `pieces(dev)` | Conductors, as lists of metal cell indexes |
| `setNode(dev, name, v, floating, charge)` | Set a node's voltage, make it floating or driven |
| `solveDC(dev, biases, maxStep)` | Steady state at new driven voltages (map of name: V) |
| `step(dev, dt)` | One backward-Euler time step |
| `current(dev, name, conductionOnly)` | Terminal current (with displacement current after a step) |
| `charge(dev, name)` | Charge on a node's metal |
| `fields(dev)` | Map of lists phi, n, p |
| `currentDensity(dev, carrier)` | [Jx, Jz] per cell |
| `status(dev)` | time, lastDt, newtonTotal, lastIterations, message, and solver timings |
| `setSingle(dev, single)` | float32 (1) or float64 (0) linear solves |
| `bandSolve(rows, cols, vals, rhs, single)` | General banded solve from triplets |

`info semisim.create` (and so on) shows each function's full note.

## Speed, and what next

Jacobian assembly is cheap (0.35 ms for the 16.5k-unknown inverter). The banded LU
factorization is nearly all of the time: about 16 ms per iteration in double and 10 ms in
float on the inverter, and it grows as unknowns x (3 x rows)^2, so linearly with device
width. On the same matrices Apple's Accelerate (`dgbtrf`/`sgbtrf`) is about 3x faster in
double but only about 1.5x in float. That isn't enough to justify a platform-specific
dependency.

Bigger gains need a different linear solver:

- **Parallel direct.** Split the device into vertical strips and factor them on separate
  cores (SPIKE or substructuring). Exact, and suited to wide, shallow devices like a ring
  oscillator; costs some extra arithmetic for the coupling between strips.
- **Iterative.** Krylov (GMRES or BiCGStab) preconditioned by multigrid or incomplete LU.
  This is the route to 3D and to the GPU (design doc section 7), but it is a project in
  itself.
