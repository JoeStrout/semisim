# GPU compute for the semiconductor solver

Companion to `semiconductor_simulation_design.md` (section 7). This records what
raylib-miniscript can and cannot do for GPU compute, the decisions made so far,
and the alternatives still open.

## Decisions

- **The solver lives in a raylib-miniscript plugin** (`plugins/semisim/` or
  similar), not in script. MiniScript drives it: device construction,
  experiments, the validation suite, and visualization.
- **A pure C++ CPU reference implementation comes first**, behind a small backend
  interface. It stays in the codebase permanently as the reference for testing
  GPU backends, and as the fallback where no GPU backend exists (the web build
  in particular). It should be multithreaded and SIMD-friendly; on Apple Silicon
  it may be enough by itself for 2D and small 3D grids.
- **Before the C++ work, a small MiniScript prototype** (1D) settles the
  nondimensionalization, effective constants and iteration scheme while they
  are still cheap to change. It then serves as a test oracle for the C++ code.
- **float32 throughout, wherever we have a choice.** Metal compute has no double
  precision, so float32 is the binding constraint on the Mac GPU, and with
  nondimensionalized quantities it should be good enough. The CPU reference uses
  float32 for state too, so that it shows the same precision behavior as the GPU
  backends. Where a calculation turns out to need more (long reductions, charge
  totals), use compensated (Kahan) or pairwise summation rather than switching
  types. MiniScript numbers are always doubles, so the script prototype is the
  one place float64 is unavoidable; treat it as the float64 reference the design
  doc asks for.

## What raylib-miniscript offers today

- **Script speed.** A plain MiniScript 2D Gauss-Seidel sweep ran at about 2.8 M
  cell updates/s, and a Scharfetter-Gummel flux loop at about 3.2 M faces/s
  (Apple Silicon, December 2026). Tight C++ is typically 100-300x faster. Script
  is fine for 1D and small 2D tests, not for 3D grids.
- **The `Matrix` class** offers elementwise ops, reductions, `convolve` and a
  dense `solve`, all in float64. It has no elementwise `exp`, no
  variable-coefficient neighbor stencils and no sparse or banded solver, so it
  cannot carry the solver's hot loops.
- **raylib is built for OpenGL 3.3 on every desktop platform** (OpenGL ES 3 /
  WebGL2 on web; see `cmake/raylib.cmake`). raylib's compute-shader functions
  (`rlLoadComputeShaderProgram`, `rlComputeShaderDispatch`, `rlLoadShaderBuffer`
  and friends) are compiled only for `GRAPHICS_API_OPENGL_43`, and
  raylib-miniscript does not bind them.
- **macOS stops at OpenGL 4.1**, and compute shaders need 4.3. WebGL2 has no
  compute shaders at all. Fragment-shader GPGPU (ping-pong float render
  textures) is possible everywhere but is a poor fit for coupled iterative
  solves.
- **Plugins** compile C++ into the engine binary with no engine changes. The
  plugin loader globs only `*.cpp` and `*.c`, so Objective-C++ (`.mm`) sources
  and extra frameworks are added from the plugin's `plugin.cmake`
  (`target_sources(...)`, `target_link_libraries(raylib-miniscript "-framework Metal" ...)`).

## Getting results to the screen

At the grid sizes in the design doc, copying a field back to the CPU and
uploading it as a float texture with `UpdateTexture` is cheap: 131K cells is
about 0.5 MB per frame. On Apple Silicon, Metal buffers created with
`MTLStorageModeShared` are directly readable by the CPU with no copy at all.
Zero-copy GPU sharing between Metal and raylib's OpenGL context (IOSurface) is
possible but not needed.

## Backend structure

The plugin owns the mesh and state and exposes a backend interface roughly at
the level of the design doc's candidate kernels:

- charge density and material coefficients;
- Poisson smoothing / residual and multigrid restriction / prolongation;
- electron and hole face fluxes (Scharfetter-Gummel);
- carrier continuity and recombination;
- metal-node charge reductions;
- residual and diagnostic reductions.

The outer iteration (Gummel or Newton, damping, step acceptance and rejection,
adaptive timestep) stays in shared C++ and calls the backend. Explicit stencil
passes map easily onto a GPU; the implicit parts (multigrid with thin-layer
anisotropy, Krylov solves, step rejection) are where most of the GPU effort
will go. The GPU only clearly pays off from roughly a million cells up (the
64 x 64 x 16 rows of the design doc's table and beyond).

Order of work: CPU reference, then the Mac GPU backend (the development
platform), then other platforms once the kernels have settled.

## Alternatives for the GPU backends (undecided)

### A. Separate native kernels: Metal on macOS, OpenGL 4.3 compute elsewhere

- **Mac:** Metal compute kernels in the Metal Shading Language, called from an
  Objective-C++ file in the plugin. Independent of raylib's OpenGL context.
- **Windows/Linux:** GLSL compute shaders. Either build raylib for
  `GRAPHICS_API_OPENGL_43` on those platforms (cleaner; brings back raylib's own
  compute and SSBO functions), or leave the engine at 3.3 and have the plugin
  load the 4.3 entry points itself, since drivers there normally return a 4.x
  context even when 3.3 is requested.
- **Web:** CPU reference only.
- **Pros:** no new dependencies; each backend uses its platform's native API
  directly; easiest to profile with platform tools (Xcode GPU capture).
- **Cons:** every kernel exists twice, in two languages, and every fix and
  optimization happens twice. The kernel list is short, but numerical kernels
  are exactly where subtle divergence between two copies hurts.

### B. One GLSL source, translated to Metal at build time

- Write kernels once as GLSL compute shaders. Compile to SPIR-V (glslang) and
  translate to MSL with SPIRV-Cross as a build step; ship the generated MSL on
  macOS and the GLSL elsewhere.
- Host code is still two native paths (Metal and OpenGL), as in A.
- **Pros:** one kernel source; still native APIs at run time; the translation
  tools are mature and widely used (MoltenVK relies on SPIRV-Cross).
- **Cons:** a more complex build, with generated code to debug on the Mac;
  buffer binding and workgroup conventions must be chosen to translate cleanly;
  still no GPU on web.

### C. WebGPU everywhere (wgpu-native or Dawn)

- Write kernels once in WGSL against the WebGPU API. Natively, wgpu-native or
  Dawn runs on Metal, Vulkan and Direct3D 12; in the browser, the same kernels
  can run through the browser's WebGPU.
- **Pros:** one kernel language and one host API on every platform, and the
  only option that gives the web build GPU compute.
- **Cons:** a large native dependency to build and ship on every platform; the
  web build would need a WebGPU path through Emscripten alongside raylib's
  WebGL2 rendering; WebGPU's limits (buffer sizes, no 64-bit atomics) apply
  everywhere; less mature tooling than the native APIs.

## Open questions

- Is GPU compute on the web worth a large dependency (decides for or against C)?
- How far does the multithreaded CPU backend get before a GPU is needed? Measure
  this before committing to a GPU backend at all.
- float32 adequacy: verify against the float64 MiniScript prototype on the
  validation suite (equilibrium currents, charge conservation, minimum carrier
  densities in depletion regions).

## First float32 result (December 2026)

The 1D prototype's coupled Newton solver can do its linear solves in float32
(`semisim.bandSolve(..., single=1)`, with residuals still in float64):

- Transients were fine: total current matched at both contacts to 1e-10, as in
  float64. With a float64 residual, each float32 Newton step acts as a step of
  iterative refinement.
- DC Newton solves in strong inversion did **not** converge. There the unknowns
  span about 1e-12 to 45 (minority and majority densities), and the unscaled
  Jacobian is too badly conditioned for float32.

So float32 will need help: row and column scaling of the Jacobian at least, and
probably better-scaled unknowns (quasi-Fermi potentials or log densities instead
of raw n and p), plus float64 (or compensated) residuals. Settle this in the
prototype before writing GPU kernels.

## The C++ reference engine, and float32 again (December 2026)

The reference engine now exists (`plugins/semisim/engine.cpp`, a port of
`proto2d/semi2d.ms`; see `plugins/semisim/README.md`). It is single-threaded so far,
and solves Newton's linear systems with the same banded LU as `bandSolve`.

- **float32 works in 2D.** With state and residuals in float64 and only the
  factorization and solves in float32, every 2D test passes, including DC Newton in
  strong inversion (MOSFET at Vg = 20, Vd = 30 VT) and the floating-node inverter.
  The results agree with the float64 script engine to about 1e-13, with identical Newton
  iteration counts. Each float32 step acts as a step of iterative refinement, and
  Newton's own iteration absorbs the error. The 1D failure above is not reproduced by the
  1D test suite either (its DC solves start with Gummel). So float32 linear solves are
  the engine's default. Float32 *state* and residuals remain untested; they are what a
  GPU backend would need.
- **The linear solve is the cost.** Assembly is about 2% of a Newton iteration; banded
  LU factorization is nearly all the rest, and grows as unknowns x (3 x rows)^2.
  Accelerate's blocked `sgbtrf` is only about 1.5x faster than ours in float32. The next
  speedup has to come from the solver algorithm: strips factored in parallel, or an
  iterative solver with multigrid, which is also the step toward the GPU.

## Parallel strip factorization (December 2026)

The engine's Newton solver now factors in vertical strips, one thread each
(`plugins/semisim/strips.h`), exactly. Two strips halve the factorization time at no
extra arithmetic (inverter: 9.7 to 5.6 ms per iteration in float32). More strips need
middle strips, which cost about 4x per column, and on the M6's mix of core speeds they
lose: 3 to 6 strips are all slower than 2. So multithreading a direct solver buys about
2x here. Larger factors have to come from per-core efficiency (a blocked kernel) or from
an iterative solver, which is also what the GPU needs.
