# Linear-solver benchmark (3D)

The 3D engine's exact solver (banded LU in parallel strips) costs seconds per
Newton iteration on a modest 3D transistor.  This benchmark times other ways to
solve the same Newton systems, on real Jacobians dumped from the engine.

    cd proto3d
    ../raylib-miniscript dumpjac.ms            # writes bench/dumps/*.bin (about 16 minutes)
    cd bench
    ./build.sh                                 # macOS 15.5+ (Accelerate sparse LU)
    ./bench dumps/nmos8_0.bin dumps/inv4_0.bin dumps/inv8_0.bin
    cd ..; ../raylib-miniscript scale3d.ms 2 2 --dump bench/dumps   # the inverter arrays (10 minutes)
    cd bench; ./bench --only tiles --tile 24 --tol 1e-6 dumps/array2x2_0.bin

Options: `--only` (methods), `--tile` and `--overlap` (tiles), `--tol` (GMRES),
`--threads`; see the top of bench.cpp.

Every method solves the same system, scaled so that the unknowns are dphi
(VT), dn/n and dp/p (the measure Newton's convergence test uses) and each
row's largest entry is 1.  "error" is the largest difference from the
reference solution in that measure; "residual" is the relative residual.

## Cases

| Case | Device | Cells | Unknowns |
|---|---|---|---|
| nmos8 | NMOS L=8, W=8, default mesh, DC step gate 24 to 28, drain 20 | 48x18x17 = 14.7k | 44k |
| inv4 | CMOS inverter extruded 4 cells deep (6 LD), mid-switch transient, output floating | 172x4x32 = 22k | 66k |
| inv8 | the same, 8 cells deep (12 LD) | 172x8x32 = 44k | 132k |
| array1x1 | one 3D inverter (design3d.designInverterArray, L=8, W=8), mid-switch | 114x18x21 = 43k | 129k |
| array2x2 | 2 rows of 2-stage inverter chains | 238x46x21 = 230k | 690k |

## Results (Apple M6, double unless noted)

Seconds per factorization (numeric only; ordering and symbolic analysis are
done once per device) and per solve:

| Method | nmos8 factor | solve | inv4 factor | solve | inv8 factor | solve |
|---|---|---|---|---|---|---|
| band (engine, 2 strips) | 2.37 | 0.031 | 0.62 | 0.019 | 5.39 | 0.10 |
| Accelerate LU, METIS | 0.084 | 0.003 | 0.037 | 0.002 | 0.20 | 0.006 |
| Accelerate LU, AMD | 0.20 | 0.005 | 0.060 | 0.003 | 0.42 | 0.011 |
| Accelerate LU, METIS, float32 (+GMRES) | 0.041 | 0.006 (2 it) | 0.021 | 0.006 (2 it) | 0.082 | 0.018 (3 it) |
| GMRES + block ILU(0) | 0.001 | 0.08 (60 it) | 0.002 | 0.24 (141 it) | 0.005 | 0.50 (141 it) |
| GMRES + block ILU(1) | 0.002 | 0.040 (37 it) | 0.002 | 0.12 (66 it) | 0.005 | 0.26 (68 it) |
| GMRES + block ILU(2) | 0.003 | 0.032 (29 it) | 0.004 | 0.10 (51 it) | 0.009 | 0.22 (53 it) |
| GMRES + x-z planes (block SGS) | 0.016 | 0.21 (45 it) | 0.079 | 0.39 (33 it) | 0.16 | 0.88 (33 it) |

METIS symbolic analysis, once per device: 0.3 s (nmos8, inv4), 0.9 s (inv8).
GMRES runs to a relative residual of 1e-10; its errors are 1e-9 to 6e-8.

Findings:

- Sparse direct LU with nested dissection is the clear winner: 25-30x faster
  than the banded solver per factorization, and its solves cost only
  milliseconds, so factorization reuse across Newton iterations and time
  steps (`reuse`) pays off even more than before.
- float32 sparse LU is accurate to about 1e-4 on its own (float32 banded LU was
  useless in 3D), and two or three GMRES iterations bring it to full double
  accuracy, at about half the factor time.  This is the shape a GPU solver
  would take.
- Block ILU(2) + GMRES is the best iterative method: portable, single-threaded
  here, and a solve costs about the same as an Accelerate factorization plus
  solve.  But it pays that cost on every Newton iteration, and its iteration
  count grows with device size (29 to 53).
- The plane preconditioner (exact 2D factors of each x-z slice, swept in y)
  needs few iterations but each one is expensive; it loses to ILU everywhere.
- Not tried: Gummel with multigrid.  Gummel lost to Newton in 2D on outer
  iteration counts, and the direct solver above already removes the linear
  bottleneck.
- Accelerate is macOS only (15.5+).  Other platforms need another sparse direct
  solver or the ILU fallback.

## Tiles (restricted additive Schwarz)

The grid's x-y columns are split into tiles (full depth), each extended by an
overlap of a few columns and factored by sparse LU; GMRES iterates on the
whole system with all tile solves as the preconditioner.  The substrate's
ground contact under everything makes potential disturbances decay over
about the slab thickness, so no coarse (global) correction is needed: the
iteration count hardly grows with the device.

GMRES iterations (tiles of 32 columns, overlap 2):

| tolerance | array1x1 (4 tiles) | array2x2 (16 tiles) |
|---|---|---|
| 1e-4 | 10 | 9 |
| 1e-6 | 15 | 17 |
| 1e-8 | 19 | 24 |

On array2x2, tolerance 1e-6 (12 threads):

| Tile size | Tiles | Unknowns incl. overlap | Factor (numeric) | GMRES | Solve |
|---|---|---|---|---|---|
| 16 | 45 | 1.45x | 1.37 s | 22 it | 0.94 s |
| 24 | 20 | 1.25x | 2.17 s | 16 it | 0.75 s |
| 32 | 7 | 1.10x | 4.17 s | 13 it | 0.74 s |
| (one sparse LU) | 1 | 1x | 11.3 s | - | 0.09 s |

More overlap trades factor time for iterations (32/1: 31 it; 32/4: 18 it).
Threads: Accelerate already parallelizes each factorization, so factoring
tiles side by side gains nothing (2.2 s with 1 or 12 threads); a GMRES
iteration (all tile solves, a matrix product, orthogonalization) is limited
by memory bandwidth, about 45 ms here (1 thread: 100 ms).

In the engine (`linear` 4, or automatically above 50k cells), each Newton
iteration solves the whole system, cells and floating-node voltages
together, by GMRES with the current Jacobian; the tile factors are kept as
the preconditioner until GMRES slows down (see Device::TileStep).  The
2x2 array (proto3d/scale3d.ms), DC to VDD 40 then 10 steps of the input ramp:

| Solver | Per time step | Newton it. per step | Factorizations (10 steps) |
|---|---|---|---|
| one sparse LU | 18 s | 10 | 15 |
| tiles (24) | 14.6 s | 7 | 1 |
| tiles, coarse mesh (`--coarse`: cells up to 2 LD) | 6.8 s | 7 | 1 |

Solves dominate: 2.3 s per Newton iteration against 0.75 s with fresh tile
factors in the benchmark, so the refactoring policy (now: when GMRES needs
twice the iterations it took after the last factorization) is too lax.

Then "good enough" settings and the column mesh (design3d.meshColumns; see
../README.md).  scale3d.ms now defaults to Newton tolerance 1e-3, GMRES
tolerance 1e-3 and the step predictor (`predict`), which give the same
output voltages to 3 digits:

| 2x2 array | Cells | DC | Per time step | Newton it. per step | GMRES it. per step |
|---|---|---|---|---|---|
| tensor mesh, old settings | 230k | - | 14.6 s | 7 | - |
| tensor mesh, new settings | 230k | 331 s | 7.8 s | 4.1 | 58 |
| column mesh, old settings | 137k | 126 s | 8.6 s | 7.2 | - |
| column mesh, new settings | 137k | 69 s | 2.5 s | 4.4 | 79 |

The predictor saves most: Newton starts each step from the last step's
change, extrapolated, and takes 4-5 iterations instead of 7-9.  GMRES
iterations cost about 30 ms each on the column mesh (412k unknowns), and
are still most of the time.
