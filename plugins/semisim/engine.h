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
//  Grid: Nx columns of widths hx (x), Ny of depths hy (y, into the page of a
//  2D slice), Nz rows of heights hz (z, down); cell c = (ix*Ny + iy)*Nz + iz,
//  so a grid "column" (one ix) is a y-z plane of Ny*Nz cells.  Newton
//  unknowns 3c + 0, 1, 2 = phi, n, p of cell c, so the Jacobian is banded
//  with half-bandwidth about 3*Ny*Nz: fine in 2D, affordable in 3D only for
//  small devices (an exact reference for faster 3D solvers).  Floating-node voltages are extra
//  unknowns, eliminated around the banded part with a Schur complement.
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

class Device {
public:
	Device(const std::vector<double>& hx, const std::vector<double>& hy,
	       const std::vector<double>& hz, const Params& params);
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

	// Grid and parameters
	int Nx, Ny, Nz, N;
	int Nyz;                               // cells per grid column (Ny*Nz)
	std::vector<double> hx, hy, hz;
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
	};
	std::vector<Face> faces;
	std::vector<double> eps, vol, bphi;
	std::vector<uint8_t> si, metal;

	// Saved at the start of each step
	std::vector<double> phiOld, nOld, pOld, bphiOld, qOld;
	std::vector<double> stepStartPhi, stepStartBphi;

	struct Snapshot { std::vector<double> phi, n, p, v; };
	Snapshot Save() const;
	void Restore(const Snapshot& s);

	bool LabelMetal(std::string& error);
	void UpdateBoundary();
	void SaveOld();
	int SolveEquilibrium(int maxIter = 100, double tol = 1e-11);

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
public:
	// Strips the Newton solver uses at present (after the first solve).
	int StripCount() const { return params.single ? sf.StripCount() : sd.StripCount(); }
	int ThreadsWanted() const;
};

} // namespace semisim
