# 3D prototype

3D devices on the C++ reference engine (`../plugins/semisim/`), with the same physics,
scaled units and parameters as the 2D prototype, whose native-device interface it reuses
(`../proto2d/semi2d.ms`). Run scripts from this folder with the engine built in this
project (`../raylib-miniscript tests3d.ms`).

Step 1 of the 3D plan put the engine on a 3D tensor-product grid, with the exact banded
solver. Step 2 added sparse solvers (Accelerate sparse LU, and GMRES with tiles for
large devices; see `bench/README.md`) and column meshes: x-y rectangles of any size,
each a stack of the same z rows, so the mesh is fine only near feature edges.

- `semi3d.ms`: `Device3`, a 3D device: `make(hx, hy, hz)` (x across, y back, z down; cell
  `(ix*Ny + iy)*Nz + iz`), `paint` boxes, `build`; then `solveDC`, `step`, `setFloating`,
  `terminalCurrent`, `nodeCharge` and the rest, as for a native semi2d device.
  `currentDensity` returns [Jx, Jy, Jz]. `extrude(d2, hy)` makes a 3D device from a 2D
  one; `slice` cuts a field along one axis. There is no script engine in 3D.
- `semi3d.ColumnDevice`: a 3D device on a column mesh: `make(columns, hz)` with columns
  `[x0, y0, wx, wy]` (cell `k*Nz + iz`), `paint`, `build`, `columnAt`, `cellAt`,
  `columnsAlong`; otherwise as `Device3`.
- `design3d.ms`: 3D designs on a coarse grid of square design cells (a layer stack, as in
  `design2d.ms`, crossed with columns and rows), and two meshers. `mesh`: a tensor grid,
  `design2d`'s rules applied to x, y and z. `meshColumns`: a column mesh (below). `extrude(design2d, rows)`; `designMOSFET(kind, L, W)`: a MOSFET whose
  wells, contacts and gate run W in y, with body silicon beyond the channel's side edges.
- `designfile.ms`: design files (`../notes/design_file_format.md`): text, one
  run-length-encoded line per row of cells. `parse`/`load`, `format`/`save`, and
  `toDesign3`/`fromDesign3` to convert to and from `Design3`. `tests_designfile.ms`
  tests it (under a second).
- `designs/`: example design files for devices, gates, latches and a flip-flop (see
  `designs/README.md`), written by `make_designs.ms` from the layouts in `layout.ms`
  (the standard layer stack, and a CMOS cell-row router). `show_design.ms` prints a
  design's layers; `tests_designs.ms` simulates each design and checks its behavior.
- `tests3d.ms`: the tests below. `tests_columns.ms`: column meshes (below).
- `bench_coarse.ms`, `bench_solver.ms`: the cost of whole-volume designs on column
  meshes, and sparse LU against tiles (below).
- `dumpjac.ms`: writes Newton Jacobians from 3D devices for the solver benchmark in
  `bench/` (see `bench/README.md`).
- `scale3d.ms`: cost against device size, on arrays of 3D CMOS inverters
  (`design3d.designInverterArray`): DC, then an input ramp. `--columns` uses the column
  mesh; `--tol`, `--ltol`, `--predict`, `--tile`, `--overlap`, `--refactor` and `--dcstep` set solver
  options (see the top of the script); `--dump` writes Jacobians for `bench/`.
- `view3d.ms`: slice viewer for a 3D NMOS: plan view (x-y) at one depth, and sections
  along (x-z) and across (y-z) the channel; click a panel to move the other slices there.
  Gate and drain controls, fields as in `view2d.ms`. M switches between the column and
  tensor meshes, G shows mesh lines.
  `view3d.ms --shot out.png [field] [Vg] [Vd] [W] [columns|tensor]` saves a screenshot.

## What changed in the engine

Only the grid. `Device` takes column widths, depths and row heights; cells are numbered
`(ix*Ny + iy)*Nz + iz`, so a grid column (one ix) is a y-z plane, and faces are generated
in x, z, then y order. A 2D slice is the case `hy = [1]`, and then every face, area,
volume and sum is the 2D engine's, in the same order: the 2D engine is not a separate code
path, and its tests (`tests_native`, `tests_cmos`, `tests_ring` in `../proto2d/`) pass
unchanged.

The Newton half-bandwidth is 3 x Ny x Nz, and the strip solver needed no change.

## Column meshes (`design3d.meshColumns`)

A tensor grid carries every fine plane across the whole device: on the 2x2 inverter array,
10,900 x-y columns for about 4,700 design cells. `meshColumns` instead splits the design
area into rectangles whose sides are the design unit times powers of 2 (0.5 to 8 LD):

- a column covers only design cells alike in every layer;
- its width is at most `hEdgeX + grow * d` (times `sizeSlack`, 1.3), where d is the
  distance to the nearest feature edge across x, and likewise its depth in y; so columns
  are fine only beside an edge, and only across it (thin slivers along a gate edge);
- sides are within `maxAspect` (8) of each other, and neighbors across an edge within 2x.

Every column has the same z rows as the tensor mesher would make. Where a face joins
columns of different sizes, the engine splits it (two-point flux over each shared
segment), which is exact for fields that vary normal to the face and first order
otherwise.

`tests_columns.ms` (about 50 s):

1. A tensor grid given as columns reproduces the tensor engine to 1e-14.
2. A resistor whose mesh halves partway along it: the same current, exactly.
3. 3D NMOS, L = W = 8: 11.2k cells against 14.7k; Ion within 0.75%, Ioff within 4%.
4. A 3D CMOS inverter, DC and an input ramp: 29.5k cells against 43.1k; output within
   0.002 VT in DC and 0.15 VT after the ramp.

On the 2x2 inverter array the column mesh has 137k cells against 230k, and a time step
took 2.5 s against 7.8 s (`scale3d.ms`; see `bench/README.md`); with float32 tile
factors and a better refactoring rule, about 1 s, and DC 21 s.

### Coarse columns far from the features (`bench_coarse.ms`)

A design in the standard 256 x 256 volume is mostly empty substrate. So the columns
grow fast there: beyond `farFrom` (4) LD from the nearest edge, their size grows at
`growFar` (1) per LD instead of `grow` (0.3), up to `hmaxXY` (64). Before, it was
`grow` everywhere, up to 8 (`growFar` null, `hmaxXY` 8). That change leaves
`tests_columns.ms` exactly as it was: its devices have no room to coarsen. With the
designs' coarse settings otherwise (`hEdgeX` 1, `hSurf` 0.5, `hJunc` 2, `hmaxOx` 3,
`hmaxZ` 6), the whole volume:

| Design | Before | Coarse far field | Answers |
|---|---|---|---|
| `nmos` | 21.7k cells, solve 2.2 s | 7.4k, 0.7 s | Ion 40.5953 / 40.5904, Ioff the same |
| `inverter` | 64.2k, 8.9 s | 43.5k, 6.7 s | y(14) 34.3141 / 34.3139 |
| `d_flipflop` | 274k, 249 s | 255k, 179 s | (DC is bistable: cost only) |

So the far field is now nearly free, and the answers don't change in the fourth or
fifth digit. What's left is the region around the features. Each column carries every z row
(14-20), and wires in metal 1 and 2 split columns as finely as transistor edges do.
Meshing the whole volume in script takes 2-7 s, which is now most of a small device's
time.

Two things the benchmark found:

- **Cropping changes the physics.** A boundary 2 LD beyond the features (no flux
  through it) is a mirror: an NMOS (W = 8) carries 62.5 instead of 40.6, since there's
  no body silicon beyond the channel's side edges for the gate's fringe field to
  deplete. It converges with 8 LD of margin. `designMOSFET` has the same 2 LD margin,
  so the narrow-width numbers below were measured against such a mirror. They
  probably overstate the current; not rechecked. A crop also hid a
  punch-through leak in the first CMOS layouts (see `layout.ms`).
- **The automatic linear solver** (below) took sparse LU up to 50k cells. On these
  meshes, LU is already the slower at 15-20k.

### Choosing the linear solver (`bench_solver.ms`)

With `linear` 0, the engine picks sparse LU or GMRES with tiles for a 3D mesh. It used
the cell count (tiles above 50k cells). But LU's cost depends far more on the mesh's
separator, the cells a plane across it cuts, than on its size. Nested dissection
factors the separators last, and densely. The engine now estimates the separator as
the columns that the planes x = middle and y = middle pass through (the fewer of the
two), times the rows. It takes tiles when that exceeds `tilesAbove` (`setSolver`,
default 500). `status` reports it as `separator`.

`bench_solver.ms` times both solvers on each mesh: DC (a bias continuation), then a
transient (a 10-step input ramp and 5 longer steps). Total seconds, sorted by
separator:

| Mesh | Cells | Separator | Sparse LU | Tiles |
|---|---|---|---|---|
| two inverters in a row (`designInverterArray(2, 1)`, columns) | 59.4k | 63 | **18.5** | 28.8 |
| one inverter (columns) | 29.5k | 126 | **8.8** | 11.9 |
| NMOS, `designMOSFET` (columns) | 11.2k | 272 | **1.6** | 2.9 |
| NMOS, `designMOSFET` (tensor) | 14.7k | 306 | **2.7** | 4.1 |
| NMOS, W = 16 (columns) | 15.9k | 323 | **2.9** | 3.9 |
| one inverter (tensor) | 43.1k | 378 | 19.8 | 19.3 |
| `nmos` design, whole volume | 14.9k | 646 | 4.7 | **4.2** |
| `pmos`, whole volume, coarse | 21.5k | 816 | 7.1 | **6.0** |
| `npn`, whole volume | 18.9k | 840 | 7.6 | **6.7** |
| `diode_p`, whole volume, coarse | 19.1k | 864 | 7.2 | **5.7** |
| `inverter`, whole volume, coarse | 43.5k | 972 | 21.5 | **14.5** |
| `nand2`, whole volume, coarse | 65.3k | 1320 | 45.2 | **23.8** |
| `pmos`, whole volume | 46.0k | 1512 | 29.6 | **17.2** |
| `diode_p`, whole volume | 41.0k | 1554 | 28.3 | **14.6** |
| `inverter`, whole volume | 111k | 1800 | 129 | **46** |
| `nand2`, whole volume | 173k | 2464 | 285 | **84** |

The winner changes once, between separators of 378 and 646, while by cell count the
two solvers trade places three times. A long, thin mesh factors cheaply however many
cells it has, and a square one doesn't. At 500 the automatic choice picks the faster
solver on every mesh here. The 50k-cell rule lost by up to 2x (`pmos`,
`diode_p`) and picked tiles for the 59k-cell row, which LU solves 1.6x faster.
Tiles' speed also depends on how many unknowns sit idle, so a transient-heavy run
may favor them somewhat sooner.

## Tests (`tests3d.ms`)## Tests (`tests3d.ms`)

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
