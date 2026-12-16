# Linear-solver benchmark (3D)

The 3D engine's exact solver (banded LU in parallel strips) costs seconds per
Newton iteration on a modest 3D transistor.  This benchmark times other ways to
solve the same Newton systems, on real Jacobians dumped from the engine.

    cd proto3d
    ../raylib-miniscript dumpjac.ms            # writes bench/dumps/*.bin (about 16 minutes)
    cd bench
    ./build.sh                                 # macOS 15.5+ (Accelerate sparse LU)
    ./bench dumps/nmos8_0.bin dumps/inv4_0.bin dumps/inv8_0.bin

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
