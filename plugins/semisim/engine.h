//
//  plugins/semisim/engine.h
//
//  The C++ reference engine: a drift-diffusion-Poisson device simulator on a
//  rectangular (tensor-product) grid, in 3D, or in 2D as a vertical slice of
//  unit depth (Ny = 1, hy = {1}).  It is a port of proto2d/semi2d.ms, which
//  stays as its float64 test oracle in 2D, and it has no MiniScript
//  dependencies (plugin.cpp binds it).
//
//  Scaled units, as in the prototypes: potential in VT, density in N0, length
//  in Debye lengths, permittivity relative to silicon, D = mu, time in
//  LD^2 / (mu0 VT).  Poisson:  -div(eps grad phi) = p - n + C.
//
//  Geometry: a set of columns, x-y rectangles of any sizes that tile the
//  device, each a stack of the same Nz rows of heights hz (z, down); cell
//  c = k*Nz + iz is row iz of column k.  Columns that touch along an edge are
//  joined by lateral faces, one per row (a big column beside two small ones
//  has two, one with each); faces use two-point fluxes between cell centers,
//  which is exact across a size change only for fields that vary normal to
//  it, so a mesher should change sizes where fields are smooth.
//
//  A tensor-product grid is the special case built by the (hx, hy, hz)
//  constructor: Nx columns of widths hx (x) by Ny of depths hy (y, into the
//  page of a 2D slice), column k = ix*Ny + iy, so c = (ix*Ny + iy)*Nz + iz.
//  Only a tensor grid can use the banded solver: Newton unknowns 3c + 0, 1, 2
//  = phi, n, p of cell c, so its Jacobian is banded with half-bandwidth
//  about 3*Ny*Nz (fine in 2D; in 3D, sparse solvers take over: sparse.h).
//  Floating-node voltages are extra unknowns, eliminated around the cells
//  with a Schur complement (banded and sparse LU) or solved together with
//  them (tiles).
//
//  The Newton systems are solved by exact LU in vertical strips on separate
//  threads (strips.h).  Precision: state and residuals are double; linear
//  solves are double, or float with Params::single (see notes/gpu_compute.md).
//

#pragma once
#include <cstdint>
#include <string>
#include <vector>
#include "band.h"
#include "strips.h"
#include "sparse.h"

namespace semisim {

enum class Material : uint8_t { Vacuum, Silicon, Oxide, Metal };

// Relative permittivity of a (non-metal) material.
double Permittivity(Material m);

struct Params {
	double ni = 1e-5;      // intrinsic density
	double mun = 1;        // electron mobility
	double mup = 0.35;     // hole mobility
	double tau = 1000;     // SRH lifetime
	bool single = false;   // float32 linear solves
	int threads = 0;       // strips factored in parallel (0: automatic)
	double tol = 1e-8;     // Newton convergence: largest potential step (VT) and relative density step
	// Newton's largest potential change per iteration (VT): the whole update
	// is scaled down to it.  4 rather than 1: an output that jumps when a
	// transistor turns on gets there in a few iterations, not 20 (all the
	// tests agree).
	double maxDphi = 4;
	// Factorization reuse (a chord / modified Newton method): 0 = factor every
	// iteration.  Otherwise keep the factored Jacobian, across iterations,
	// DC continuation steps and time steps, and refactor only when an
	// iteration fails to shrink the step by at least this ratio (e.g. 0.5).
	double reuse = 0;
	// Solution method: 0 = fully coupled Newton; 1 = Gummel (decoupled:
	// nonlinear Poisson with frozen quasi-Fermi levels, then electron and hole
	// continuity, repeated until the outer changes fall below tol).
	int method = 0;
	int gummelMax = 400;   // Gummel outer iterations before giving up
	int gummelInner = 1;   // Poisson Newton iterations per outer iteration
	bool gummelRelax = false; // Poisson step with the carriers' conductivity (see Gummel)
	double gummelDtDC = 1000; // its pseudo time step in DC with a floating ohmic node (0: none)
	// Linear solver for Newton and equilibrium: 0 = automatic (banded in 2D;
	// in 3D, sparse LU, or tiles if the mesh's separator is larger than
	// tilesAbove: see SeparatorCells); 1 = banded (strips.h); 2 = sparse
	// (direct LU where available, else GMRES + ILU); 3 = GMRES + ILU; 4 =
	// GMRES + tiles (sparse.h; where unavailable, GMRES + ILU).
	int linear = 0;
	// Automatic choice: tiles when SeparatorCells() exceeds this.  Sparse LU's
	// cost grows with the separator (cells cut by a plane across the mesh's
	// narrower middle) much more than with the cell count: a long thin row of
	// 59k cells (separator 63) factors faster than tiles solve it, a square
	// device of 19k cells (separator 864) is slower; the crossover in
	// proto3d/bench_solver.ms is between 380 and 650.
	int tilesAbove = 500;
	double linearTol = 1e-8;  // GMRES relative residual (scaled system)
	int tileSize = 24;        // tiles: columns per tile (at most), in x and y
	// Time steps start from a prediction: the last step's changes (potential,
	// log densities, floating-node voltages), scaled by the ratio of the steps.
	bool predict = false;
	int tileOverlap = 2;      // tiles: columns of overlap on each side
	// Tiles: leave out tiles whose residual is already below tol (idle
	// regions), solving and refactoring only the rest.
	bool skipIdle = true;
	double idleTol = 0.05;    // tiles: the scaled residual under which a tile is idle (0: tol)
	int tileRefactorIters = 20;  // tiles: refactor once stale factors have cost this many extra GMRES iterations
	// Tiles: analyze the tiles one at a time, so that runs repeat exactly
	// (false, the default: in parallel, a faster setup; results vary from
	// run to run at about the solver tolerances, which is good enough).
	bool repeatable = false;
};

// An electrode: all metal with one name, plus unnamed conductors ("metalK").
struct Node {
	std::string name;
	double v = 0;          // voltage (VT)
	bool floating = false; // voltage is an unknown
	double q0 = 0;         // charge kept by a floating node touching only dielectric (DC)
	bool ohmic = false;    // touches silicon
};

// Bernoulli function B(x) = x / (e^x - 1) and its derivative.
double Bern(double x);
double BernD(double x);
// Neutral equilibrium densities for net doping C.
void Neutral(double C, double ni, double& n, double& p);

// A column: the x-y rectangle [x0, x0 + wx] x [y0, y0 + wy].
struct Column { double x0, y0, wx, wy; };

class Device {
public:
	// A tensor-product grid
	Device(const std::vector<double>& hx, const std::vector<double>& hy,
	       const std::vector<double>& hz, const Params& params);
	// Columns of any sizes (they must tile a rectangle without overlapping)
	Device(const std::vector<Column>& columns, const std::vector<double>& hz, const Params& params);
	// A 2D slice of unit depth
	Device(const std::vector<double>& hx, const std::vector<double>& hz, const Params& params)
		: Device(hx, std::vector<double>{1.0}, hz, params) {}

	// Geometry, filled in before Build (all of size N).
	std::vector<Material> mat;
	std::vector<double> doping;            // net C = ND - NA (silicon only)
	std::vector<std::string> cellName;     // node name painted on metal ("" = none)
	std::vector<double> workFn;            // work-function offset of metal (VT)

	// Label the metal, set up the faces, and solve equilibrium.  Returns false,
	// with a message, if the geometry is invalid.
	bool Build(std::string& error);

	// Geometry and parameters
	int Nz, N;
	std::vector<double> hz;
	std::vector<Column> columns;
	bool tensor = false;                   // a tensor-product grid (these are its sizes:)
	int Nx = 0, Ny = 0, Nyz = 0;           // Nyz: cells per x position (Ny*Nz)
	std::vector<double> hx, hy;
	// Lateral neighbors: a link joins column a's +x (dir 0) or +y (dir 2) edge
	// to column b, along a shared length len; da and db are the distances
	// from the column centers to the shared edge.
	struct Link { int a, b; double len, da, db; uint8_t dir; };
	std::vector<std::vector<Link>> links;  // per column, the links from it (x, then y)
	ColumnGraph graph;                     // column centers and neighbors (for tiles)
	int CellIndex(int ix, int iy, int iz) const { return (ix*Ny + iy)*Nz + iz; }
	void CellCoords(int c, int& ix, int& iy, int& iz) const { ix = c / Nyz; iy = (c % Nyz) / Nz; iz = c % Nz; }
	Params params;

	// Nodes, and the conductors (lists of metal cells) that make them up
	std::vector<Node> nodes;
	std::vector<std::vector<int>> pieces;
	std::vector<int> cellNode;             // node index of each metal cell, else -1
	int FindNode(const std::string& name) const;

	// State
	std::vector<double> phi, n, p;
	double time = 0;
	double lastDt = 0;                     // 0 after a DC solve
	int newtonTotal = 0, lastIterations = 0;
	int lastFactors = 0;                   // factorizations in the last Newton call
	long iterCount = 0, factorCount = 0;   // Newton (or Gummel outer) iterations and factorizations (cumulative)
	long linearCount = 0;                  // Gummel: scalar linear solves (cumulative)
	long gmresTotal = 0;                   // GMRES iterations (cumulative)
	// Seconds spent in Newton assembly, factorization and solves (cumulative)
	double tAssemble = 0, tFactor = 0, tSolve = 0;
	std::string message;                   // last warning or error
	// Solver experiments: write the next dumpLeft Newton Jacobians, with their
	// residuals, to dumpPath_K.bin (format in DumpJacobian)
	std::string dumpPath;
	int dumpLeft = 0, dumpIndex = 0;

	// Node control.  These take effect at the next solve or step.
	void SetVoltage(int k, double v);
	void SetDriven(int k);
	void SetFloating(int k, double charge);

	// Steady state at new driven-node voltages (node index, voltage), by
	// continuation with step halving.  Returns false (leaving the device at the
	// last bias it solved) on failure.
	bool SolveDC(const std::vector<int>& which, const std::vector<double>& volts, double maxStep = 4);
	// One backward-Euler step to the present voltages, split on failure.
	bool Step(double dt, int depth = 0);
	// Fully coupled Newton for one step of length dt (dt <= 0: steady state).
	// Returns the iteration count, or 0 if it did not converge.
	// tol <= 0 means params.tol.
	int Newton(double dt, int maxIter = 30, double tol = 0);
	// Gummel iteration for one step (dt <= 0: steady state).  Returns the
	// outer iteration count, or 0 if it did not converge.
	int Gummel(double dt, int maxIter = 0, double tol = 0);
	// Newton or Gummel, as params.method says.
	int Solve(double dt) { return params.method == 1 ? Gummel(dt) : Newton(dt); }

	// Observables
	double TerminalCurrent(int k, bool conductionOnly = false) const;
	double NodeCharge(int k) const;
	// Conventional current density per cell, averaged from its faces.
	// carrier: 'n', 'p' or 'b' (both).
	void CurrentDensity(char carrier, std::vector<double>& jx, std::vector<double>& jy,
	                    std::vector<double>& jz) const;

private:
	struct Face {
		int a, b;            // cells; b = -1 for a face against metal
		double T;            // Poisson transmissibility
		double CC;           // carrier conductance factor (area / distance)
		bool act;            // carriers flow (silicon both sides, or ohmic contact)
		int node;            // metal node of a boundary face, else -1
		double n0, p0;       // contact densities
		double off;          // gate work-function offset
		uint8_t dir;         // 0: x face, 1: z face, 2: y face
		double area;
	};
	std::vector<Face> faces;
	std::vector<double> eps, vol, bphi;
	std::vector<uint8_t> si, metal;

	// Saved at the start of each step
	std::vector<double> phiOld, nOld, pOld, bphiOld, qOld;
	std::vector<double> stepStartPhi, stepStartBphi;
	// The last step's changes, for the predictor (valid while predDt > 0)
	std::vector<double> predPhi, predLn, predLp, predV;
	double predDt = 0;
	void Predict(double dt);
	struct Snapshot;
	void RecordChange(const Snapshot& s, double h);

	struct Snapshot { std::vector<double> phi, n, p, v; };
	Snapshot Save() const;
	void Restore(const Snapshot& s);

	bool LabelMetal(std::string& error);
	void FindLinks();                      // links and graph, from the columns
	void UpdateBoundary();
	void SaveOld();
	int SolveEquilibrium(int maxIter = 100, double tol = 1e-11);

	// Newton's sparse solver, and equilibrium's
	SparseSystem sp, spEq;
	// Newton's linear solvers (double and float), set up for a strip count
	StripSolver<double> sd;
	StripSolver<float> sf;
	int sdKey = -1, sfKey = -1;
	std::vector<std::vector<float>> rhsf;
	// The factored Jacobian kept for reuse, with its floating-node terms
	bool factorsValid = false, factSingle = false;
	int factKey = -1;
	std::vector<int> factFl;
	std::vector<std::vector<double>> factY, factC;   // A^-1 B columns, and C rows
	std::vector<double> factD;
	void InvalidateFactors() { factorsValid = false; }
	struct Triplet { int i, j; double v; };
	std::vector<Triplet> dumpJ;
	void DumpJacobian(const std::vector<double>& R);
	// The tile solver's Newton step (engine.cpp), and what it keeps with the
	// tile factors
	bool TileStep(std::vector<std::vector<double>>& rhs, const std::vector<std::vector<double>>& Crow,
	              const std::vector<double>& D, const std::vector<double>& G, const std::vector<double>& Cap,
	              std::vector<double>& dv, bool refactor, bool first, bool transient);
	std::vector<std::vector<std::pair<long, double>>> tileY, tileC;   // sparse
	std::vector<double> tileS;
	int tileIters0 = 0;                    // GMRES iterations with fresh tile factors
	int tileExtraIters = 0;                // GMRES iterations beyond tileIters0 since then
	// The active unknowns (idle tiles' are left out), each unknown's place
	// among them (-1: idle), and scratch vectors
	std::vector<long> tileAct, tilePos;
	std::vector<double> faceBern;          // Newton: each face's Bern(u), Bern(-u) and derivatives
	// The parallel face loop (see BuildFaceMaps), and each face's residual terms
	std::vector<size_t> faceAdd0;
	std::vector<long> cellFaceStart, cellFaceList;
	std::vector<int> boundFaces;
	std::vector<double> faceR;
	void BuildFaceMaps();
	std::vector<double> tileXf, tileRf, tileZf;
	bool tileYValid = false;
	std::vector<uint8_t> tileNodeAct;      // floating nodes being solved (the rest idle)
public:
	long tileActive = 0;                   // active unknowns in the last tile step
private:
public:
	// Strips the Newton solver uses at present (after the first solve).
	int StripCount() const { return params.single ? sf.StripCount() : sd.StripCount(); }
	// True if Newton and equilibrium use the sparse solver (params.linear).
	bool UseSparse() const {
		if (!tensor) return true;
		return params.linear == 0 ? Ny > 1 : params.linear >= 2;
	}
	// True if that sparse solver is direct LU (else GMRES).
	bool SparseDirect() { SetupSparse(); return sp.UsesDirect(); }
	bool SparseTiles() { SetupSparse(); return sp.UsesTiles(); }
	int TileCount() const { return sp.TileCount(); }
	int LastLinearIterations() const { return sp.lastIterations; }
	// Cells cut by the smaller of the two planes through the middle of the
	// column layout (x and y): the columns that reach the midline, times Nz.
	int SeparatorCells() const;
private:
	void SetupSparse() {
		int m = SparseSystem::Auto;
		if (params.linear == 3) m = SparseSystem::Iterative;
		if (params.linear == 4 || (params.linear == 0 && SeparatorCells() > params.tilesAbove)) m = SparseSystem::Tiles;
		for (SparseSystem* s : {&sp, &spEq}) {
			s->method = m;
			s->tol = params.linearTol;
			s->graph = &graph;
			s->tileSize = params.tileSize; s->tileOverlap = params.tileOverlap;
			s->repeatable = params.repeatable;
			if (m == SparseSystem::Tiles && !s->UsesTiles()) s->method = SparseSystem::Iterative;
		}
		sp.blockSize = 3; spEq.blockSize = 1;
	}
public:
	int ThreadsWanted() const;
};

} // namespace semisim
