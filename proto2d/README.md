# 2D prototype

A vertical slice (cross-section) of the engine in `../notes/semiconductor_simulation_design.md`,
used to validate milestones 5 (NMOS / PMOS) and 6 (CMOS inverter). Same physics, scaled
units and parameters as the 1D prototype, which it imports (`../proto1d/semi1d.ms`). It
needs the `semisim` plugin, so run it with the engine built in this project
(`../raylib-miniscript`).

Two engines sit behind one `Device` interface. Geometry is painted in script either way;
`build` then hands it to the **native** engine (the C++ reference engine in
`../plugins/semisim/`, the default) or keeps it in the **script** engine (`semi2d.ms`
itself, all float64: the test oracle). Set `semi2d.engine` before building, or pass
switches to any script that imports `semi2d`:

- `--script`: use the script engine.
- `--double`: float64 linear solves in the native engine (default float32; state and
  residuals are float64 either way).
- `--single`: float32 linear solves in the script engine.

- `semi2d.ms`: the solver. Grid with per-column widths and per-row heights (thin oxide,
  fine surface rows, coarse bulk); materials painted as rectangles; insulating outer
  boundary. Face-connected metal is grouped into conductors (connected-component labeling),
  and conductors into nodes by name, like net labels on wires leaving the slice. Metal faces
  act as ohmic contacts (on silicon) or gates (on dielectric, with the metal's work-function
  offset). Nodes are driven (prescribed voltage) or floating: a floating node obeys KCL in DC
  if it touches silicon, keeps its charge if it touches only dielectric, and in a time step
  its charge changes by the conduction current into it. Equilibrium Poisson start, then
  fully coupled Newton with `semisim.bandSolve` (cells numbered down columns, so the
  half-bandwidth is about 3 x rows); floating-node voltages, which couple distant cells, are
  eliminated with a Schur complement (bandSolve with several right-hand sides). DC bias
  continuation with step halving; backward-Euler transients with step rejection.
  Builders: `makeMOSFET`, `makeInverter`, `makeResistor`, `makeCapacitorStack`.
- `tests2d.ms`: resistor and MOSFET validation (`../raylib-miniscript tests2d.ms`; 1.5 s
  native, 22 s script).
- `tests_cmos.ms`: floating plates and the CMOS inverter (6.5 s native, 90 s script).
- `tests_native.ms`: the native engine against the script engine, device by device, with
  float64 and with float32 linear solves, then the native engine against itself with 1 to
  6 strips in its parallel solver (about 50 s). Fields agree to about 1e-13 either way,
  with identical Newton iteration counts.
- `design2d.ms`: device designs as a player would draw them, and an automatic mesher. A
  design is a stack of layers (each with its own thickness, so the gate oxide is a layer,
  not a drawn feature) crossed with a lateral grid of a chosen unit (1 or 2 LD). `mesh`
  turns it into a `semi2d` device: design columns are subdivided near every lateral change,
  and rows are refined at the silicon surface (0.25 LD) and at junctions, grading smoothly
  to coarse cells elsewhere. `designMOSFET` and `designInverter` reproduce `makeMOSFET` and
  `makeInverter` (on a 2 LD grid, their 1 LD details round up to 2).
- `bench.ms`: speed against fidelity for solver and mesh shortcuts (Newton tolerance,
  factorization reuse, time-step policy, coarser columns and rows), each compared with the
  exact baseline on NMOS currents and the inverter's transfer curve and switching delays
  (`../raylib-miniscript bench.ms [config ...]`; about 45 s for all).  The Gummel
  configurations (`gum`, `gum3`, `gum5`, `gumCheap`, ...) run only when named, and take
  minutes: plain Gummel fails on the inverter's DC transfer.
- `view2d.ms`: viewer with heat maps of structure, potential, electron and hole density, and
  current (with direction arrows), for an NMOS, PMOS (N / P keys) or inverter (I); gate and
  drain (or input and supply) controls; Id-Vg and Id-Vd sweeps, or the inverter's transfer
  curve and supply current. Keys are listed at the top of the file.
  `view2d.ms --shot out.png [field] [Vg|sweep] [Vd] [zoom] [n|p|inv]` saves a screenshot.

## The MOSFET

80 x 32 cells (7680 unknowns): 40 LD wide, 26.5 LD deep. P body (NA = 1) with N+ (10) source
and drain wells 10 LD wide and 4 LD deep, channel length L between them, 0.5 LD gate oxide,
contacts on the wells, body contact along the bottom. The gate's work-function offset is
that of heavily doped polysilicon of the source/drain type (as in real CMOS); the PMOS is the
mirror image. Nothing in the solver knows it is a transistor.

## What the tests show

- Resistor: I = V W / (L rho) to 5 digits, for several lengths and thicknesses, on uneven rows.
- Zero terminal currents at zero bias (about 1e-13).
- NMOS transfer curve: off/on ratio 2e6 between Vg = -8 and 24 VT; subthreshold slope
  3.1 VT/decade (81 mV/decade, the ideal limit being 60); threshold about 9 VT (0.23 V).
- Output curve: linear, then saturating (output conductance falls 15x), with some
  channel-length modulation; small drain-body junction leakage.
- PMOS: conducts with a negative gate; current 0.35 of the NMOS at mirrored bias, exactly
  the mobility ratio.
- Doubling the channel length gives 0.47x the current.
- Kirchhoff's current law holds to about 1e-11 at every bias, and in transients including
  displacement current. A gate ramp draws charging current through both source and drain
  while the channel forms, then settles to the DC solution.

## The CMOS inverter

172 x 32 cells (16.5k unknowns), 86 LD wide: an NMOS in the P substrate and a PMOS in an
N-well (doping 3, 14 LD deep, tapped to VDD), L = 12, drains joined as `out` (floating),
gates as `in`. With VDD = 40 VT (1.03 V):

- Output swings rail to rail (39.991 and 0.004); peak voltage gain 14; switching threshold
  12 VT, below VDD/2 because the PMOS is weaker.
- Static supply current 0.002-0.004, under 0.5% of the 0.84 peak at switching. It is the off
  transistor's subthreshold leakage (a lone NMOS at the same bias: 0.0024), high because the
  threshold is low (0.23 V).
- Transient: output falls through VDD/2 about 20 time units after the input starts rising,
  and rises in about 87 (weaker PMOS). Fast input edges overshoot the output beyond the
  rails through the gate-drain overlap capacitance (the output has no load). Terminal
  currents sum to zero throughout.
- Floating plates: an uncharged plate sits at the capacitive divider voltage; a charged one
  keeps its charge, exactly.

Geometry matters, as it should. A first layout with a shallow, lightly doped N-well (doping 1,
10 LD) leaked about 1.4 units of supply current, and the output stopped at 35.7 of 40 VT: the
well/substrate depletion region reached the PMOS wells, and holes punched through from the
PMOS source to the substrate (a parasitic vertical PNP). Widening the lateral spacing did
not help; a deeper, more heavily doped well fixed it, as in a real process.

## Speed

Per Newton iteration (Apple M6; the native engine factors in 2 strips on 2 threads):

| Device | Unknowns | Script engine | Native, float64 | Native, float32 (default) |
|---|---|---|---|---|
| MOSFET | 7680 | 35 ms | 4.5 ms | 2.4 ms |
| Inverter | 16.5k | 70 ms | 11 ms | 5.6 ms |

In the native engine, Jacobian assembly takes about 0.35 ms on the inverter; nearly all the
rest is the LU factorization, whose cost grows as unknowns x (3 x rows)^2. See
`../plugins/semisim/README.md` for details and what would make it faster.
