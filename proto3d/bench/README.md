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

In the engine (`linear` 4, or automatically when the mesh's separator is
over 500 cells: see `../bench_solver.ms`), each Newton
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

### The cost of a GMRES iteration

Timed per part on array2x2_0 (tiles 24/2, GMRES tolerance 1e-3, fresh
factors, 6 iterations; the bench prints this line for tiles):

| Tile factors | Apply (all tile solves) | Matrix product | Rest | Factors in all | Refactor |
|---|---|---|---|---|---|
| double (before) | 35 ms | 0.9 ms | 7 ms | 3.8 GB | 1.4 s |
| float32 (now) | 19.4 ms | 0.9 ms | 2.0 ms | 1.9 GB | 0.54 s |

- Applying the tiles is memory-bound: every iteration reads all the
  factors, 3.8 GB in 35 ms (about 108 GB/s; 12 threads are only 2.2x faster
  than one).  So the factors are now float32 (`--double` for the old way):
  half the bytes, half the time, the same GMRES iterations, and refactoring
  2.6x faster.  Smaller tiles or less overlap barely help (16/1: 14 ms, but
  more iterations).
- "Rest" was mostly GMRES allocating and zeroing all 60 restart vectors (670
  MB here) on every call; the basis now grows as needed.
- Accelerate's METIS orderings, computed for several tiles at once, differ
  from run to run, and at a GMRES tolerance of 1e-3 that sent Newton down
  slightly different paths every run (e.g. 88 or 101 DC iterations).  That
  is good enough, so it stays the default; setSolver `repeatable` 1 analyzes
  the tiles one at a time instead (bench: the default; `--parallel-setup` for
  the engine's way), which makes the first factorization slower (6.7 s
  against 1.4 s here, once per device) and runs repeat exactly.  GMRES adds
  its parallel dot products in a fixed order either way.  (A nested-dissection ordering of our own, from the tiles'
  geometry, repeats and runs in parallel, but gave 1.5-1.6x METIS's fill.)
- Tiles are refactored once the stale factors have cost `tileRefactorIters`
  (default 20) GMRES iterations beyond what fresh ones took, about the cost
  of a refactorization (was: when one solve took twice the iterations).

In the engine (scale3d.ms 2 2 --columns, the new settings above):

| Column mesh, 2x2 array | DC | Per time step | GMRES it. per step |
|---|---|---|---|
| before (double factors) | 69 s | 2.5 s | 79 |
| float32 factors | 46 s | 1.57 s | 79 |
| + refactor rule | 71 s | 1.13 s | 44 |

The time steps gained 2.2x.  DC's Newton count swung with any change to
the preconditioner (74 to 92 iterations for refactor thresholds 20 to 80,
and 74 with the old rule): its continuation steps were often heavily damped
(alpha 0.02), and that, not GMRES, was DC's real cost.

### DC

Traced with SEMISIM_TRACE: below VDD of about 10 VT both transistors of an
inverter are off and its output sits near 0; between VDD 10 and 19 the PMOS
turns on and the output jumps about 18 VT to follow VDD.  Newton, linearized
at a transistor in subthreshold, asks for 30-160 VT at once, and with every
update scaled down to 1 VT it crawled there in 15-20 iterations (each one a
full solve).  Two changes:

- Newton's largest potential change per iteration is now 4 VT
  (setSolver `maxDphi`; was 1).  All the tests pass at 4 and at 8, and run
  faster (tests_columns 53 s to 32 s, tests3d 9 s to 6 s).
- Relative density changes count down to a floor of 1e-6 ni^2: depleted
  regions hold densities of 1e-28 and less, whose meaningless changes kept
  Newton iterating (about 5 extra iterations per continuation step).

| scale3d --columns | DC before | DC after | Per time step after |
|---|---|---|---|
| 1x1 (sparse LU) | 6.5 s, 69 Newton it. | 4.1 s, 47 | 0.33 s |
| 2x2 (tiles) | 71-96 s, 88-95 | 21 s, 40 | 0.95 s |

Tried and not kept: a GMRES tolerance of 1e-4 or 1e-5 (fewer Newton
iterations, 34 and 32, but 25 s and 31 s); scaling the floating-node rows
of the bordered system (no change); larger first continuation steps
(`--dcstep` 8: 22 s; 20: 19 s; 40: fails once, 52 s).

### Idle regions

In a transient, most of a circuit sits still while one gate switches.  With
skipIdle (the default), each time step's first Newton iteration marks a tile
active when any of its own unknowns has a scaled residual above idleTol
(default 0.05); later iterations can only add tiles.  GMRES then solves only
the active unknowns (the idle ones are fixed boundaries), and only the
active tiles are factored and applied.  A floating node is solved only when
its own charge is out of balance (its residual over its capacitance, as a
voltage, above idleTol), and then so are all the tiles it touches: moving a
node while its contacts stay fixed goes badly wrong.  DC solves everything.

`scale3d.ms 4 2 --columns --one` (4 rows of 2 inverters, 32 tiles; only row
0's input ramps), per time step:

| options             | ramp   | held   | active    | r0n2 at end |
|---------------------|--------|--------|-----------|-------------|
| --noskip            | 2.53 s | 2.79 s | 100%      | -4.04       |
| --idle 0.05         | 1.54 s | 1.96 s | 36%, 44%  | -4.17       |
| --idle 0.2          | 1.21 s | 1.80 s | 23%, 37%  | -5.29       |
| --tile 12 --idle 0.05 | 1.25 s | 1.72 s | 25%, 32% | -4.48     |

The gain is smaller than the active fraction suggests: idle boundaries cost
some extra Newton and GMRES iterations, and assembly is still done for the
whole device.  idleTol 0.2 drifts by more than 1 VT; 0.05 stays near the
full solve.  Smaller tiles idle more but make DC (which solves everything)
much slower: 239 s for tile 12 against 94 s for 24.

Where a time step goes (4x2 --one, per step: about 4.3 Newton and 48 GMRES
iterations): assembly 0.24-0.28 s, factoring 0.27 s, solve 0.84 s.  Of the
solve, GMRES was about 0.6 s and the Schur setup (Y = M^-1 B, one tile sweep
per floating node, redone whenever the active set changes, about every
other Newton iteration) about 0.2 s.  Assembly is only about 17%, so
assembling only the active tiles could save at most about 0.15 s per step.

- Tiles of 12 (or 16) for the time steps only (`--ttile`, after DC at 24):
  25% active against 37%, but 73 GMRES iterations per step against 48; no
  faster (1.45 s against 1.42 s).
- Y in one sweep: each tile solves all the floating nodes' columns at once
  (one multi-RHS SparseSolve), and only those that are nonzero on it (B is
  nonzero only beside a node's contacts).  Y's setup 60-120 ms to about
  11 ms; with `--repeatable`, the same iterations and outputs, and the
  solve per step 1.03 s to 0.82 s (ramp), 1.21 s to 0.96 s (held).
- Assembly: adds now stream straight into the matrix values through the
  pattern's slot map (falling back to triplets if the add sequence ever
  differs), and the Bernoulli functions are computed for all faces first,
  in parallel (2 expm1 per face instead of 4).  Both give bitwise the same
  matrix.  The keepScale reassembly per iteration 12 to 6 ms; the
  Bernoulli functions 1 ms.  What remains (about 35 ms per Newton
  iteration on 4x2) is the serial face loop's scattered adds, about 20 per
  face.
- The face loop in parallel (sparse solvers): every add has its own slot
  (each face's first add is known from its kind), so faces run side by
  side; each face's residual terms are kept per face and gathered per cell
  in face order; Assemble sums each matrix entry's adds in order, in
  parallel (as is the row scaling); the faces of floating nodes (rhs, C,
  D, G) follow serially.  The result is bitwise the serial loop's with
  floating-point contraction off (checked on 1x1's Newton trace); with it
  on, the serial loop's fused `R += t*u` rounds differently in the last
  bit.  Assembly per step on 4x2 --one 0.20 s to 0.075 s (0.25 s to
  0.08 s held); Assemble, with the gather, stays about 5 ms.  The banded
  solvers, Jacobian dumps and any change in the add sequence use the
  serial loop.

Together, 4x2 --one: 1.42-1.65 s per step to 1.29 s (ramp), 1.68-1.9 s to
1.50 s (held), on a machine with other load (load average 14-22), so
the times are rough.  `repeatable` turned out not to repeat exactly:
the same build gave 58 and 59 DC Newton iterations.

