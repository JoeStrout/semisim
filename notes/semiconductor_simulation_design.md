# Semiconductor Sandbox
## Simulation engine design — v0.1

### 1. Purpose and scope

Build a material-based electronics simulation in which components emerge from geometry, composition, and local physical laws. The educational goal is analogous to Kerbal Space Program: players acquire an intuitive understanding by experimenting with a simplified but internally consistent physical world. Qualitative plausibility matters more than matching commercial silicon devices numerically.

The engine accepts a layered material grid and electrical boundary conditions and produces time-dependent fields, carrier distributions, charge, and currents. It must support conventional devices and unfamiliar geometries without recognizing transistors, diodes, resistors, capacitors, or logic gates as special objects. Fabrication tools, editing, rendering UI, and game mechanics are outside this document's scope.

**Success criteria.** Junctions rectify; insulated gates alter semiconductor conduction; resistive paths dissipate energy; capacitors retain charge and couple signals; circuits exhibit gain, switching, feedback, and memory. Geometry changes should have sensible consequences. Charge must be conserved to numerical tolerance, and an unpowered equilibrium must not generate a sustained current.

### 2. Material representation

The nine initial material presets are sufficient for the first release. Internally, use five material families and represent silicon doping as a signed concentration rather than a distinct physics implementation for every preset.

| Preset | Engine representation |
|---|---|
| Empty space | Dielectric, relative permittivity ≈ 1 |
| Silicon dioxide | Dielectric, relative permittivity ≈ 3.9 |
| P-type silicon | Silicon, moderate acceptor doping |
| N-type silicon | Silicon, moderate donor doping |
| P+ silicon | Silicon, high acceptor doping |
| N+ silicon | Silicon, high donor doping |
| N+ polysilicon | Finite-conductivity material; simplified ohmic behavior; work function of heavily donor-doped silicon (NMOS gates) |
| P+ polysilicon | As N+ polysilicon, with the work function of heavily acceptor-doped silicon (PMOS gates) |
| Metal | Ideal equipotential conductor initially |

Silicon has relative permittivity ≈ 11.7 in real devices. All quoted material constants are starting references, not required game constants. Intrinsic silicon is naturally representable with zero doping; a separate preset is optional. Polysilicon is useful for resistors as well as gates. Its grain structure need not be resolved.

Static properties include permittivity, net ionized doping, electron and hole mobility, intrinsic carrier concentration, recombination lifetime, and (where applicable) ohmic conductivity. Dynamic semiconductor state consists of electric potential φ and electron and hole number densities n and p. Dielectrics need only φ; ideal connected metals need a shared potential and net charge. No individual atoms or electrons are simulated.

### 3. Geometry and physics mesh

Separate the construction grid from the computational mesh. A construction cell has a single material, but may contain many rectangular physics cells. The physical thickness of each construction layer, h[z], is independent of its visual thickness and may vary across layers. A layer also specifies subdivision counts sx, sy, sz. With horizontal construction pitch dx, dy, the physics cell dimensions are dx/sx, dy/sy, h[z]/sz.

Example initial mesh profile (illustrative, not calibrated):

| Layer role | Relative thickness | Subdivision per construction cell |
|---|---:|---|
| Deep substrate | 2.0 | 2 × 2 × 2 |
| Active silicon | 1.0 | 4 × 4 × 4 |
| Gate dielectric / gate level | 0.1 | 4 × 4 × 1 |
| Interlayer dielectric | 1.0 | 2 × 2 × 2 |
| Upper wiring level | 0.5 | 2 × 2 × 1 |

A layer can contain mixed materials; thickness and subdivisions apply to the entire layer. These roles are mesh configuration hints, not device definitions. Thin dielectric layers can be resolved with just one cell through their thickness if their field is adequately represented. Silicon near gates and junctions needs enough samples to distinguish carrier-rich, depleted, and bulk regions.

Use aligned, power-of-two horizontal subdivision ratios initially. Where layer resolutions differ, split the shared face into overlap patches. Each patch has an area, normal center-to-face distances, and the two adjacent cell IDs. Sum all patch fluxes into the coarse cell, subtract the same fluxes from the fine cells. Simple two-point fluxes at nonconforming faces are an approximation; test lateral fields and introduce reconstruction if necessary. Never assume equal volumes, center spacing, or face areas.

Start with a common XY subdivision across layers and variable Z spacing; add differing XY resolution after the uniform-topology solver works. Avoid general adaptive mesh refinement until profiling establishes a need. Physical mesh dimensions, not rendered voxel sizes, determine resistance, capacitance, charge density integration, and flux.

### 4. Physical model

Use a simplified electroquasistatic drift–diffusion–Poisson model. This captures electrostatic interactions and carrier transport without propagating electromagnetic waves. The equations below use conventional SI notation; internally they should be nondimensionalized.

**Electrostatics**

E = −∇φ;     ∇·(ε∇φ) = −ρ

ρ = q(p − n + ND − NA)

Here q is the positive elementary charge, ε is permittivity, and ND and NA are ionized donor and acceptor densities. In dielectrics, ρ is zero unless an explicit fixed charge is introduced. Metal surface charge is represented by electric displacement at its boundary. The potential equation spans semiconductor and dielectric regions, so fields can cross insulation and empty space.

**Carrier transport**

Γn = −μn n E − Dn ∇n

Γp = +μp p E − Dp ∇p

∂n/∂t = −∇·Γn + G − R

∂p/∂t = −∇·Γp + G − R

Γ denotes particle flux, μ mobility, D diffusivity, and G − R net pair generation. Conventional conduction current density is J = q(Γp − Γn). Use the Einstein relation D = μ VT, with thermal voltage VT = kBT/q. The local drift conductivity is σ = q(μn n + μp p), but a resistor-only model would miss diffusion and built-in junction fields.

**Generation and recombination.** Begin with a simplified Shockley–Read–Hall net recombination rate U = (np − ni²) / [τp(n + ni) + τn(p + ni)], where U = R − G, ni is intrinsic carrier density, and τ denotes carrier lifetime. Apply the same pair source or sink to n and p. It vanishes at thermal equilibrium and preserves net charge. Constant lifetimes and full dopant ionization are initial approximations.

**Equilibrium initialization.** For neutral bulk silicon with C = ND − NA, initialize n − p = C and np = ni². Use a numerically stable quadratic evaluation and then solve the coupled equilibrium problem with contacts in place. Do not treat the initial neutral state as the final equilibrium at junctions. At zero applied bias, a built-in potential may exist even though terminal current vanishes.

### 5. Interfaces, conductors and terminals

At semiconductor–semiconductor interfaces, permit both carrier species to cross. Do not insert a diode rule at a P–N boundary; its depletion and barrier must emerge from electrostatics and diffusion. At ideal dielectric boundaries, block normal carrier flux while allowing electric displacement. Use continuous potential and continuous normal displacement in the absence of prescribed interface charge.

At metal–silicon interfaces, begin with ideal ohmic contacts. A contact acts as a carrier reservoir with equilibrium densities appropriate to the local doping and a potential offset consistent with a common equilibrium Fermi level. For homogeneous silicon with the intrinsic reference chosen as zero, a neutral contact has φ = Vnode + VT ln(n0/ni), where n0 is its neutral electron density. This is a lumped contact-potential model, not a claim that real metal–silicon contacts are universally ohmic. Neglect Schottky barriers, detailed work functions and explicit interface dipoles initially. Do not simply force equal electrostatic potential at all differently doped ohmic boundaries: that can produce spurious equilibrium currents.

Find face-connected ideal metal regions using connected-component labeling. Each becomes one electrical node, but no semiconductor components are extracted. A voltage-driven node has prescribed potential; its charge and current are outputs. A floating node has unknown potential and a net charge determined by its initial state and subsequent charge exchange. Solve its potential together with the field subject to the Gauss-law charge constraint Q = ∮ εE·dA (outward from the conductor, using the chosen interface model).

For a floating node, advance Q using the net conventional conduction current entering it; an isolated capacitor plate preserves its net charge. For a driven node, source current must account for both conduction exchange and dQ/dt. Displacement current is essential for terminal measurements and capacitor-driven circuit behavior; it is not a second charge source to add to the floating-node update. Finite-conductivity polysilicon can be represented by an ohmic current law coupled to charge continuity and Poisson, or by a conservative resistive network with electrostatic surface-charge coupling.

External sources are boundary conditions: fixed or time-dependent voltage, injected current, or a simple source impedance. Ground sets the voltage reference. Use an insulating outer boundary initially, with a sufficiently large empty-space margin; compare against a distant grounded boundary to detect artificial fringe-field effects. Fully floating systems need a gauge constraint and compatible total charge.

### 6. Numerical implementation

Use a cell-centered finite-volume scheme. Store each shared face flux once and apply it with opposite signs to adjacent cells. Integrate densities using cell volume and currents using face area. This conserves charge across unequal cells and layer transitions by construction.

For an orthogonal electrostatic face, use transmissibility T = A / (di/εi + dj/εj), with A the shared area and di, dj the normal distances from cell centers to the interface. The Poisson equation becomes a weighted sum of neighboring potential differences equal to the integrated cell charge, with signs consistent with −∇·(ε∇φ) = ρ. This series-dielectric weighting is important at silicon/oxide boundaries.

Use Scharfetter–Gummel fluxes for carrier transport, combining drift and diffusion on each face in a way that preserves zero-flux Boltzmann equilibrium. For a uniform silicon interface, define u = (φj − φi)/VT and B(x) = x/(exp(x) − 1). With face orientation i → j and center spacing d:

Γn = (Dn/d)[ni_cell B(−u) − nj_cell B(u)]

Γp = (Dp/d)[pi_cell B(u) − pj_cell B(−u)]

Here ni_cell and nj_cell are local electron densities, not the intrinsic density. Evaluate B with a series near zero and stable asymptotic forms for large arguments. Face mobilities and nonuniform spacing require appropriate averaging; initially keep silicon mobility constant. The flux discretization alone does not make an explicit timestep stable.

For transients, use backward Euler initially, with implicit carrier updates and iterative coupling to Poisson and the conductor constraints. A practical first solver is damped Gummel-style iteration: alternate potential and carrier solves, then update coupled node constraints until all residuals are acceptable. If strong feedback makes this unreliable, use a coupled Newton or Newton–Krylov method. Use positivity-preserving updates, damping, step rejection and adaptive simulated timesteps. Never silently clamp away significant charge or accept unconverged states as physical results.

A DC solve finds a steady state; a transient solve preserves charge storage and time evolution. Do not substitute repeated DC solutions for transient simulation when testing oscillators or memory. Warm-start from the previous accepted state. Advance simulation time independently of render frames; a slow solve should slow simulated time rather than alter physics.

### 7. GPU architecture and scaling

A regular layered mesh is well suited to compute shaders. Use structure-of-arrays buffers for potential and carrier densities, compact material and layer descriptors, and separate face-patch connectivity only where resolutions differ. Avoid allocating carrier arrays for large dielectric or ideal-metal regions once the simple dense prototype is validated.

Candidate kernels: charge density and material coefficients; Poisson stencil/smoothing and multigrid transfers; electron/hole face flux; carrier continuity and recombination; metal-node charge reductions; residual and diagnostic reductions. A CPU reference implementation in 1D and 2D should precede GPU optimization. GPU multigrid or preconditioned iterative solves are candidates, not demonstrated performance guarantees. Strong anisotropy from thin layers may require line relaxation, semi-coarsening or a different preconditioner.

Uniform 4³ refinement gives the following baseline costs (three float32 arrays only):

| Construction grid | Physics cells | Dynamic state |
|---|---:|---:|
| 16 × 16 × 8 | 131,072 | 1.5 MiB |
| 32 × 32 × 8 | 524,288 | 6 MiB |
| 64 × 64 × 16 | 4,194,304 | 48 MiB |
| 128 × 128 × 16 | 16,777,216 | 192 MiB |

For layer-dependent refinement, cell count is Nx Ny Σz(sx sy sz). Solver buffers, fluxes, node connectivity and multigrid storage increase these figures substantially. Memory bandwidth, nonlinear convergence and number of accepted time steps per second are likely more important than basic arithmetic throughput. Benchmark actual hardware before setting supported grid limits. Use normalized quantities to make float32 viable; compare against a float64 reference and retain higher precision for reductions where necessary.

### 8. Deliberate simplifications and calibration

Use one coherent effective physical parameter set rather than separately tuning each device. Choose length, voltage, carrier density and time scales; nondimensionalize the equations. Preserve the relationships between charge, field, diffusion, conductivity and capacitance. The Debye length LD = sqrt(ε VT / (q nref)) provides a useful estimate of screening resolution; depletion width and inversion-layer thickness require separate checks.

Tune effective doping ratios, permittivity, thermal voltage, layer thickness, mobilities and lifetime to make relevant features resolvable on the mesh. The ratios of junction barrier to thermal voltage, gate capacitance to depletion capacitance, and carrier transit to recombination time matter more than literal nanometers or nanoseconds. Maintain enough separation between high and low conductivity states for useful digital circuits, while retaining smooth analog response.

Initial exclusions: quantum confinement and tunneling, avalanche and Zener breakdown, bandgap narrowing, degenerate carrier statistics, heating, detailed contact chemistry, magnetic induction and electromagnetic waves. Consequently inductors, breakdown devices and extreme high-field structures are not supported initially. BJT and JFET behavior are plausible targets but must be validated rather than assumed. An arbitrary geometry should obey the model, not necessarily behave like its real-world counterpart outside the model's regime.

### 9. Validation and implementation milestones

| Stage | Expected result |
|---|---|
| 1. Dielectric + conductors | Parallel-plate capacitance scales with area, permittivity and inverse spacing; floating charge retained. |
| 2. Homogeneous silicon | Ohmic response; resistance scales with length and inverse cross-section; zero equilibrium current. |
| 3. P–N junction | Spontaneous depletion, built-in potential, forward/reverse asymmetry; no equilibrium power generation. |
| 4. MOS capacitor | Accumulation, depletion and inversion with appropriate bias and a carrier supply; no oxide DC current. |
| 5. NMOS / PMOS | Gate-dependent current, complementary polarity, output saturation trend and analog transconductance. |
| 6. CMOS inverter | Rail-to-rail switching, gain above unity in transition, small static current away from transition. |
| 7. RC + ring oscillator | Charge/discharge and delay; odd-stage ring oscillates when gain and delay suffice, with a startup perturbation. |
| 8. BJT + unusual geometries | Minority-carrier gain, multi-gate or serpentine channels, asymmetric and fringe-field effects. |

For each stage compare coarse and finer meshes, reverse polarity where appropriate, and vary geometry. Verify conservation of total charge including electrodes and external injection; monitor residuals, minimum carrier density, equilibrium terminal currents, and terminal power. Test mixed-resolution faces with a uniform field and conserved flux. Check that passive RC networks dissipate energy and that isolated systems do not create energy or charge numerically.

Expose diagnostic outputs for potential, electric field, electron/hole density, fixed and net charge, conduction and displacement currents, and derived conductivity. These are engine observables, not UI requirements. The most valuable tests are ones that would fail if a transistor or diode were secretly hard-coded.

### 10. Open decisions

The exact effective material constants, layer profiles, solver tolerances, minimum useful resolution, transient timestep policy, and GPU performance budget are experimental decisions. Establish a small reference suite first, then calibrate against the same suite before expanding to larger circuits. The primary technical risks are under-resolved electrostatic layers, stiff coupled transport, floating-node handling, and nonconforming mesh accuracy. None has been benchmarked in this proposal.

### Technical references

- NIST Sesame, physical model: https://sesame.readthedocs.io/en/latest/physics/intro.html
- NIST Sesame, numerical treatment and Scharfetter–Gummel scheme: https://sesame.readthedocs.io/en/latest/physics/discretization.html
- DEVSIM, finite-volume equations and transient circuit contacts: https://devsim.net/models.html

These references describe established device-simulation methods; the layered mesh, effective parameters, and performance strategy above are proposed adaptations for this educational sandbox.
