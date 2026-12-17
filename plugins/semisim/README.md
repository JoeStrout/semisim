# semisim plugin: the C++ reference engine

The simulator's native code, compiled into raylib-miniscript (see `../README.md` for how
plugins work).

| File | What |
|---|---|
| `engine.h`, `engine.cpp` | The reference engine. Plain C++17, no MiniScript dependencies |
| `band.h` | Banded LU with partial pivoting (float or double) |
| `strips.h` | Parallel strip solver for the Newton systems (exact LU, one thread per strip) |
| `sparse.h` | Sparse solvers for 3D: Accelerate sparse LU, GMRES + block ILU, GMRES + tiles (float32 tile factors; see proto3d/bench/README.md) |
| `plugin.cmake` | Links Apple's Accelerate framework on macOS |
| `plugin.cpp` | MiniScript bindings: the `semisim` module |
| `test.ms` | Tests of `semisim.bandSolve` |
| `tests/strip_test.cpp` | Standalone test and benchmark of the strip solver (build command inside) |

The engine is a port of `proto2d/semi2d.ms`, function by function, and the script stays
as its float64 oracle: `proto2d/tests_native.ms` runs both on the same devices and compares
every field. Scripts normally use the engine through `semi2d.ms`'s `Device` interface, not
these functions directly.

## The engine

- Rectangular grid: 2D (column widths, row heights; a slice of unit depth), or 3D
  (column widths, depths, row heights; a tensor-product grid), or a column mesh (x-y
  rectangles of any sizes, each a stack of the same rows; faces between unequal columns
  are split over their shared segments). A 2D device is the 3D case
  with one cell of depth 1, and computes exactly the same numbers. Materials silicon, oxide,
  vacuum and metal; net doping per cell.
- Metal is grouped into conductors by connectivity, and conductors into nodes by name.
  Nodes are driven or floating (KCL in DC if ohmic, fixed charge if not; charge balance in
  time steps).
- Equilibrium start (nonlinear Poisson), then fully coupled Newton on (phi, n, p) with
  Scharfetter-Gummel fluxes and SRH recombination; floating-node voltages are eliminated
  with a Schur complement. DC bias continuation with step halving; backward-Euler time
  steps, split in halves on failure.
- The Newton systems are solved exactly, by banded LU in vertical strips factored on
  separate threads (`strips.h`; see below).
- Precision: state and residuals in double; linear solves in float (the default from
  script) or double. With float64 residuals, a float32 linear solve still converges as
  fully as a float64 one on every test so far.

## The `semisim` module

| Function | Purpose |
|---|---|
| `create(hx, hz, mat, doping, names, workFn, params)` | Make a device from per-cell lists (cell (ix*Ny + iy)*Nz + iz); labels metal, solves equilibrium; returns a handle. `params.hy`, a list of depths, makes it 3D |
| `createColumns(columns, hz, mat, doping, names, workFn, params)` | The same on a column mesh: columns a flat list [x0, y0, wx, wy, ...], each a stack of the rows hz (cell k*Nz + iz); neighbors are found from shared edges |
| `nodes(dev)` | List of node maps: name, v, floating, q0, ohmic |
| `pieces(dev)` | Conductors, as lists of metal cell indexes |
| `setNode(dev, name, v, floating, charge)` | Set a node's voltage, make it floating or driven |
| `solveDC(dev, biases, maxStep)` | Steady state at new driven voltages (map of name: V) |
| `step(dev, dt)` | One backward-Euler time step |
| `current(dev, name, conductionOnly)` | Terminal current (with displacement current after a step) |
| `charge(dev, name)` | Charge on a node's metal |
| `fields(dev)` | Map of lists phi, n, p |
| `currentDensity(dev, carrier)` | [Jx, Jz] per cell ([Jx, Jy, Jz] in 3D) |
| `status(dev)` | time, lastDt, newtonTotal, lastIterations, message, solver timings, iteration and factorization counts (Gummel: outer iterations, scalar factorizations, linearCount), solver (band, sparse LU, tiles or GMRES+ILU), gmresIterations, gmresTotal (cumulative), tiles, activeUnknowns (tiles: unknowns solved in the last time step; the rest were idle), separator (the cells a plane across the mesh's narrower middle cuts; see tilesAbove) |
| `setSingle(dev, single)` | float32 (1) or float64 (0) linear solves |
| `setThreads(dev, threads)` | Strips (threads) for the Newton solver; 0: automatic (2) |
| `setSolver(dev, options)` | Any of single, threads, tol (Newton tolerance, default 1e-8), maxDphi (Newton's largest potential change per iteration, default 4 VT), reuse (0: factor every iteration; r: keep the factored Jacobian until an iteration shrinks the step by less than r); linear (0 automatic: banded in 2D; in 3D sparse LU, or tiles when the mesh's separator, the cells a plane across its narrower middle cuts, exceeds tilesAbove, default 500; 1 banded; 2 sparse: direct LU on macOS 15.5+, else GMRES + ILU(2); 3 GMRES + ILU; 4 GMRES + tiles), linearTol (GMRES tolerance, default 1e-8), tileSize and tileOverlap (default 24 and 2 columns), skipIdle (tiles, in transients: 1, the default, solves only the tiles whose scaled residual is above idleTol, default 0.05, holding the rest fixed, along with any floating node whose charge is in balance; 0: solve everything), tileRefactorIters (refactor the tiles once stale factors have cost this many GMRES iterations beyond fresh ones, default 20), repeatable (1: analyze the tiles one at a time so that runs repeat exactly; 0, the default: in parallel, a faster setup, with results that vary at about the solver tolerances), predict (1: start each time step, and each DC continuation step, from the last one's change, extrapolated); experimental: gummel (1: Gummel iteration instead of Newton), gummelRelax (1: Poisson step with the carriers' conductivity; needed for transients), gummelDtDC (its pseudo time step in DC with a floating output, default 1000), gummelInner, gummelMax; for solver experiments, dumpPath and dumpCount (write the next dumpCount Newton Jacobians to dumpPath_K.bin; see proto3d/bench) |
| `bandSolve(rows, cols, vals, rhs, single)` | General banded solve from triplets |

`info semisim.create` (and so on) shows each function's full note.

With the environment variable `SEMISIM_TRACE` set, the engine prints each Newton
iteration's step sizes, damping and GMRES iterations (and where the largest potential
step is: in a floating node, or in which cell), and each DC continuation step with the
node voltages, to stderr.

## Speed, and what next

Jacobian assembly is cheap (0.35 ms for the 16.5k-unknown inverter); the LU
factorization is nearly all the rest. Its cost grows as unknowns x (3 x rows)^2, so
linearly with device width. Per Newton iteration on an Apple M6:

| Device | Unknowns | float64, 1 strip | float64, 2 strips | float32, 1 strip | float32, 2 strips |
|---|---|---|---|---|---|
| MOSFET | 7680 | 8.2 ms | 4.5 ms | 4.4 ms | 2.4 ms |
| Inverter | 16.5k | 19.9 ms | 11.1 ms | 9.7 ms | 5.6 ms |

### The strip solver

The grid columns form a block-tridiagonal matrix. Separator columns split it into strips;
each strip is factored on its own thread, carrying its coupling to the separators along,
and the small separator system is solved last. It is exact: results agree with one strip
to about 1e-14 (`proto2d/tests_native.ms` checks 1 to 6 strips on the inverter).

- **Two strips** (the default) are eliminated toward the one separator between them, so
  neither does more arithmetic than plain band LU: factorization takes half the time.
- **More strips** add middle strips, which have separators on both sides. The far
  separator's coupling fills in all along the strip, so a middle strip costs about 4x per
  column; the layout makes them a quarter as wide as the end strips. Run one after
  another, the strips then balance well. In parallel, though, on an M6 (2 "super" cores, 4
  performance cores, 6 efficiency cores) the strips beyond the first two run 30-50%
  slower, and 3 to 6 strips are all slower than 2. On a machine with more equally fast
  cores, try `setThreads` with 4; the best case there is about 2.3x.

### What next

- **A faster kernel per core.** The band LU updates one pivot column at a time (rank-1),
  which is memory-bound: it runs at about 10 GFMA/s in float, a fraction of one core's
  peak. Blocking several pivot columns into a small matrix-matrix update, as LAPACK's
  `xgbtrf` does, should be worth 2x or more, and it compounds with the strips. (Apple's
  Accelerate `sgbtrf` was only 1.5x faster than ours, though, so measure first.)
- **Fewer unknowns per column.** Oxide and metal cells carry dummy n and p unknowns (and
  metal a dummy phi). Numbering only real unknowns would shrink the band about 10% on the
  MOSFET rows, and the cost about 25%.
- **Iterative.** Krylov (GMRES or BiCGStab) preconditioned by multigrid or incomplete LU.
  This is the route to 3D and to the GPU (design doc section 7), but it is a project in
  itself.
