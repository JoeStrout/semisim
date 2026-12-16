# 3D prototype

3D devices on the C++ reference engine (`../plugins/semisim/`), with the same physics,
scaled units and parameters as the 2D prototype, whose native-device interface it reuses
(`../proto2d/semi2d.ms`). Run scripts from this folder with the engine built in this
project (`../raylib-miniscript tests3d.ms`).

This is step 1 of the 3D plan: the engine on a 3D tensor-product grid, still with the
exact banded solver, which is affordable only for small devices. It is the reference that
faster 3D solvers (step 2) will be checked against.

- `semi3d.ms`: `Device3`, a 3D device: `make(hx, hy, hz)` (x across, y back, z down; cell
  `(ix*Ny + iy)*Nz + iz`), `paint` boxes, `build`; then `solveDC`, `step`, `setFloating`,
  `terminalCurrent`, `nodeCharge` and the rest, as for a native semi2d device.
  `currentDensity` returns [Jx, Jy, Jz]. `extrude(d2, hy)` makes a 3D device from a 2D
  one; `slice` cuts a field along one axis. There is no script engine in 3D.
- `design3d.ms`: 3D designs on a coarse grid of square design cells (a layer stack, as in
  `design2d.ms`, crossed with columns and rows), and the mesher: `design2d`'s rules applied
  to x, y and z. `extrude(design2d, rows)`; `designMOSFET(kind, L, W)`: a MOSFET whose
  wells, contacts and gate run W in y, with body silicon beyond the channel's side edges.
- `tests3d.ms`: the tests below.
- `dumpjac.ms`: writes Newton Jacobians from 3D devices for the solver benchmark in
  `bench/` (see `bench/README.md`).
- `view3d.ms`: slice viewer for a 3D NMOS: plan view (x-y) at one depth, and sections
  along (x-z) and across (y-z) the channel; click a panel to move the other slices there.
  Gate and drain controls, fields as in `view2d.ms`.
  `view3d.ms --shot out.png [field] [Vg] [Vd] [W]` saves a screenshot.

## What changed in the engine

Only the grid. `Device` takes column widths, depths and row heights; cells are numbered
`(ix*Ny + iy)*Nz + iz`, so a grid column (one ix) is a y-z plane, and faces are generated
in x, z, then y order. A 2D slice is the case `hy = [1]`, and then every face, area,
volume and sum is the 2D engine's, in the same order: the 2D engine is not a separate code
path, and its tests (`tests_native`, `tests_cmos`, `tests_ring` in `../proto2d/`) pass
unchanged.

The Newton half-bandwidth is 3 x Ny x Nz, and the strip solver needed no change.

## Tests (`tests3d.ms`)

About 70 s. All in float64.

1. **One cell deep.** The same MOSFET design meshed by `design2d` and, extruded one unit
   deep, by `design3d`: the meshes agree, and after a DC solve and floating-drain transient
   steps every field, node voltage and current is identical to the last bit.
2. **Extrusion.** The CMOS inverter (172 x 32) extruded through three uneven y cells (0.5,
   1.5, 3): DC fields equal the 2D ones in every plane to 1e-14, and the supply current is
   exactly 5x. An input ramp with the output floating: the output follows the 2D one to
   5e-14 VT, the ground current and the charge on `out` are 5x, and Newton takes the same
   iterations. This exercises the y faces in Poisson, transport, floating nodes and
   transients, since any error there would break the y uniformity.
3. **Resistor along y** (current only through y faces): I = V A / (L rho) to 5 digits for
   lengths 10 and 20.
4. **Parallel plates**, 6 x 6 LD, gap 2, in oxide: ideal 6.00, 2D cross-section (x 6)
   8.37, 3D 11.34. The fringe excess is 2.37 with two edges and 5.34 with four: 2.25x
   (a little over 2, because the corners add their own fringe).
5. **3D NMOS**, L = 8, W = 4 and 8 (45 x 8 x 17 and 45 x 11 x 17 cells): terminal
   currents sum to 1e-11 or better; on/off ratio over 1e5; the potential is mirror
   symmetric in y to 1e-14; 97-98% of the channel current flows under the gate's width.
   Current per LD of width at Vg = 24, Vd = 20 VT: 6.43 (W = 4), 8.06 (W = 8), and 9.88
   for the same transistor in 2D (infinitely wide). That is the **narrow-width effect**,
   as in real MOSFETs: at the channel's side edges the gate's fringe field also has to
   deplete the body beyond them, so the edges invert less, and a narrow device carries
   less current per width. Nothing in the engine knows about it; it comes from the
   geometry.

## Cost, and float32

The exact solver costs about unknowns x (3 Ny Nz)^2 per factorization, float64, two
strips (Apple M6):

| Device | Cells | Half-bandwidth | Per Newton iteration |
|---|---|---|---|
| Inverter, 2D | 5.5k | 96 | 8.6 ms |
| Inverter extruded 2 cells | 11k | 192 | 0.08 s |
| NMOS, W = 4 (coarse lateral mesh) | 6.1k | 408 | 0.17 s |
| Inverter extruded 3 cells | 16.5k | 288 | 0.25 s |
| Inverter extruded 4 cells | 22k | 384 | 0.58 s |
| NMOS, W = 8, default mesh | 14.7k | 918 | 2.3 s |

So a 3D transistor is a few seconds per DC point, and a 3D inverter or ring oscillator
is out of reach: step 2 (an iterative or nested-dissection solver) is needed.

**float32 linear solves fail in 3D.** With wider bands, float32 banded LU (with float64
residuals) loses enough accuracy that Newton converges linearly: the extruded inverter's
first DC step takes 21 Newton iterations instead of 8 with two planes, and with four the
DC continuation stalls. So `semi3d` defaults to float64 (`--single` to try float32). Any
float32 3D solver (the GPU) will need its float32 parts inside an iteration that corrects
them, such as a Krylov method or iterative refinement, not a float32 direct solve used as
Newton's step.

The same effect shows, more mildly, in 2D: the inverter's DC step to VDD = 4 VT takes 24
Newton iterations with float32 solves and 8 with float64 (both reach the same answer), so
there float32's 2x faster factorization loses overall (108 ms against 69 ms). The 2D
default (float32) is unchanged for now.
