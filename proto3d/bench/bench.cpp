//
//  proto3d/bench/bench.cpp
//
//  Linear-solver benchmark on Newton Jacobians dumped by ../dumpjac.ms or
//  ../scale3d.ms.  Build and run:
//    ./build.sh && ./bench [options] dumps/nmos8_0.bin [more files]
//  Options (apply to the files after them):
//    --only a,b,...   methods to run (default all but tiles): acc, f32, amd, spp,
//                     band, ilu, planes, tiles
//    --tile T         tile size in grid columns, x and y (default 24)
//    --overlap O      tile overlap in columns (default 2)
//    --tol t          GMRES relative residual (default 1e-8)
//    --threads n      threads for tiles and GMRES (default: one per core)
//    --double         tiles: double factors (default float32)
//    --parallel-setup tiles: METIS orderings in parallel (faster, not repeatable)
//
//  Every method solves the same system, scaled so that the unknowns are
//  dphi (VT), dn/n and dp/p (Newton's own convergence measure) and each row's
//  largest entry is 1.  Errors are reported in that measure against the
//  reference (Accelerate's sparse LU with threshold partial pivoting, double).
//
//  Methods:
//    band      the engine's banded solver (banded LU in parallel strips)
//    acc-*     Accelerate sparse LU (macOS 15.5+): nested dissection (METIS)
//              or AMD ordering; double, and float32 used inside GMRES
//    ilu0..2   GMRES preconditioned by block ILU(k) (3x3 blocks per cell)
//    planes    GMRES preconditioned by one symmetric block Gauss-Seidel
//              sweep over x-z planes, each factored exactly (banded)
//    tiles     GMRES preconditioned by restricted additive Schwarz: the grid's
//              columns split into T x T tiles (full depth), each extended by
//              O columns on every side and factored by sparse LU, in parallel;
//              each tile's solution is kept on its own columns only; prints
//              the time per preconditioner apply, matvec and the rest of each
//              GMRES iteration, and the factors' size
//

#include "strips.h"
#include "sparse.h"
#include <chrono>
#include <cstdio>
#include <cstring>
#include <set>
#include <string>
#include <thread>

using namespace semisim;

static double Now() {
	return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

//----------------------------------------------------------------------
// The problem

struct Problem {
	int Nx, Ny, Nz, K, N;
	long M;
	Csr A;                         // scaled
	std::vector<double> b;         // scaled right-hand side
	std::vector<uint8_t> flags;    // per cell: 1 silicon, 2 metal
};

static bool Load(const char* path, Problem& P) {
	FILE* fp = std::fopen(path, "rb");
	if (!fp) return false;
	int32_t hdr[4]; int64_t sz[2];
	if (std::fread(hdr, sizeof hdr, 1, fp) != 1 || std::fread(sz, sizeof sz, 1, fp) != 1) return false;
	P.Nx = hdr[0]; P.Ny = hdr[1]; P.Nz = hdr[2]; P.K = hdr[3];
	P.N = P.Nx * P.Ny * P.Nz;
	P.M = sz[0];
	struct T { int i, j; double v; };
	std::vector<T> t(sz[1]);
	for (auto& x : t) {
		std::fread(&x.i, 4, 1, fp); std::fread(&x.j, 4, 1, fp); std::fread(&x.v, 8, 1, fp);
	}
	std::vector<double> R(P.M), n(P.N), p(P.N);
	std::fread(R.data(), 8, P.M, fp);
	std::fread(n.data(), 8, P.N, fp);
	std::fread(p.data(), 8, P.N, fp);
	P.flags.resize(P.N);
	std::fread(P.flags.data(), 1, P.N, fp);
	std::fclose(fp);

	// unknowns: dphi, dn/n, dp/p (outside silicon n and p are 0: scale 1)
	std::vector<double> colS(P.M, 1.0);
	for (int c = 0; c < P.N; c++) {
		if (P.flags[c] == 1) { colS[3L*c+1] = n[c]; colS[3L*c+2] = p[c]; }
	}
	std::sort(t.begin(), t.end(), [](const T& a, const T& b) { return a.i != b.i ? a.i < b.i : a.j < b.j; });
	Csr& A = P.A;
	A.n = P.M;
	A.rp.assign(P.M + 1, 0);
	for (size_t k = 0; k < t.size(); k++) {
		if (k > 0 && t[k].i == t[k-1].i && t[k].j == t[k-1].j) { A.v.back() += t[k].v; continue; }
		A.ci.push_back(t[k].j); A.v.push_back(t[k].v); A.rp[t[k].i + 1]++;
	}
	for (long i = 0; i < P.M; i++) A.rp[i+1] += A.rp[i];
	P.b.resize(P.M);
	for (long i = 0; i < P.M; i++) {
		double big = 0;
		for (long k = A.rp[i]; k < A.rp[i+1]; k++) {
			A.v[k] *= colS[A.ci[k]];
			big = std::max(big, std::fabs(A.v[k]));
		}
		double rs = big > 0 ? 1 / big : 1;
		for (long k = A.rp[i]; k < A.rp[i+1]; k++) A.v[k] *= rs;
		P.b[i] = R[i] * rs;
	}
	return true;
}

static double RelResidual(const Problem& P, const std::vector<double>& x) {
	std::vector<double> r(P.M);
	P.A.MatVec(x.data(), r.data());
	for (long i = 0; i < P.M; i++) r[i] = P.b[i] - r[i];
	return Norm2(r.data(), P.M) / Norm2(P.b.data(), P.M);
}

static double MaxDiff(const std::vector<double>& a, const std::vector<double>& b) {
	double m = 0;
	for (size_t i = 0; i < a.size(); i++) m = std::max(m, std::fabs(a[i] - b[i]));
	return m;
}

static double MaxAbs(const std::vector<double>& a) {
	double m = 0;
	for (double x : a) m = std::max(m, std::fabs(x));
	return m;
}

//----------------------------------------------------------------------
// Preconditioners

// Symmetric block Gauss-Seidel over x-z planes (constant iy), each plane
// factored exactly by banded LU: unknown (ix, iz, k) of a plane is
// (ix*Nz + iz)*3 + k, half-bandwidth 3 Nz + 2.
struct Planes : Preconditioner {
	const Problem* P;
	int Ny, Nz, np;
	std::vector<BandLU<double>> lu;
	std::vector<double> tmp;
	long Local(long g) const {
		int c = (int)(g / 3), k = (int)(g % 3);
		int ix = c / (Ny * Nz), iz = c % Nz;
		return (long)(ix * Nz + iz) * 3 + k;
	}
	int PlaneOf(long g) const { return (int)((g / 3) % (Ny * Nz)) / Nz; }

	void Factor(const Problem& p) {
		P = &p; Ny = p.Ny; Nz = p.Nz; np = p.Nx * Nz * 3;
		lu.resize(Ny);
		long hb = 3L * Nz + 2;
		for (int y = 0; y < Ny; y++) lu[y].Resize(np, hb, hb);
		const Csr& A = p.A;
		for (long i = 0; i < p.M; i++) {
			int py = PlaneOf(i);
			for (long k = A.rp[i]; k < A.rp[i+1]; k++) {
				if (PlaneOf(A.ci[k]) == py) lu[py].Add(Local(i), Local(A.ci[k]), A.v[k]);
			}
		}
		for (int y = 0; y < Ny; y++) lu[y].Factor();
		tmp.resize(np);
	}
	void Sweep(int y, const double* r, double* z) {
		const Problem& p = *P;
		const Csr& A = p.A;
		for (int ix = 0; ix < p.Nx; ix++) for (int iz = 0; iz < Nz; iz++) {
			long c = ((long)ix * Ny + y) * Nz + iz;
			for (int k = 0; k < 3; k++) {
				long g = 3*c + k;
				double s = r[g];
				for (long q = A.rp[g]; q < A.rp[g+1]; q++) {
					if (PlaneOf(A.ci[q]) != y) s -= A.v[q] * z[A.ci[q]];
				}
				tmp[(ix*Nz + iz)*3 + k] = s;
			}
		}
		lu[y].Solve(tmp.data());
		for (int ix = 0; ix < p.Nx; ix++) for (int iz = 0; iz < Nz; iz++) {
			long c = ((long)ix * Ny + y) * Nz + iz;
			for (int k = 0; k < 3; k++) z[3*c + k] = tmp[(ix*Nz + iz)*3 + k];
		}
	}
	void Apply(const double* r, double* z) override {
		std::fill(z, z + P->M, 0.0);
		for (int y = 0; y < Ny; y++) Sweep(y, r, z);
		for (int y = Ny - 2; y >= 0; y--) Sweep(y, r, z);
	}
};

struct AccFloat : Preconditioner {
	SparseOpaqueFactorization_Float F;
	std::vector<float> t;
	void Apply(const double* r, double* z) override {
		if (__builtin_available(macOS 15.5, *)) {
			for (size_t i = 0; i < t.size(); i++) t[i] = (float)r[i];
			DenseVector_Float d = {(int)t.size(), t.data()};
			SparseSolve(F, d);
			for (size_t i = 0; i < t.size(); i++) z[i] = t[i];
		}
	}
};

//----------------------------------------------------------------------

static void Line(const char* name, double tSetup, double tFactor, double tSolve, int iters,
                 double err, double res, const char* extra = "") {
	std::printf("  %-14s %9.3f %9.3f %9.4f %6s %10.2e %10.2e  %s\n", name, tSetup, tFactor, tSolve,
	            iters < 0 ? (iters == -1 ? "fail" : "-") : std::to_string(iters).c_str(), err, res, extra);
	std::fflush(stdout);
}

// Compressed columns of A (for Accelerate)
struct Csc {
	std::vector<long> cs; std::vector<int> rows; std::vector<double> v;
	void From(const Csr& A) {
		long n = A.n;
		cs.assign(n + 1, 0);
		for (int j : A.ci) cs[j + 1]++;
		for (long j = 0; j < n; j++) cs[j+1] += cs[j];
		std::vector<long> next(cs.begin(), cs.end() - 1);
		rows.resize(A.ci.size()); v.resize(A.ci.size());
		for (long i = 0; i < n; i++) for (long k = A.rp[i]; k < A.rp[i+1]; k++) {
			long q = next[A.ci[k]]++;
			rows[q] = (int)i; v[q] = A.v[k];
		}
	}
};

static bool Accel(const Csc& C, long n, SparseFactorization_t type, SparseOrder_t order,
                  SparseOpaqueSymbolicFactorization& sym, SparseMatrix_Double& A) __attribute__((availability(macos, introduced=15.5))) {
	SparseAttributes_t at = {};
	at.kind = SparseOrdinary;
	A.structure.rowCount = (int)n; A.structure.columnCount = (int)n;
	A.structure.columnStarts = const_cast<long*>(C.cs.data());
	A.structure.rowIndices = const_cast<int*>(C.rows.data());
	A.structure.attributes = at; A.structure.blockSize = 1;
	A.data = const_cast<double*>(C.v.data());
	SparseSymbolicFactorOptions o = {};
	o.control = SparseDefaultControl; o.orderMethod = order; o.malloc = malloc; o.free = free;
	sym = SparseFactor(type, A.structure, o);
	return sym.status == SparseStatusOK;
}

int main(int argc, char** argv) {
	if (!AccelerateLU::Available()) { std::printf("needs macOS 15.5 or later\n"); return 1; }
	if (__builtin_available(macOS 15.5, *)) {
	std::set<std::string> only;
	int tileT = 24, tileO = 2;
	bool tileDouble = false, tileParallel = false;
	double tol = 1e-8;
	auto want = [&](const char* m) { return only.empty() ? std::strcmp(m, "tiles") != 0 : only.count(m) > 0; };
	for (int a = 1; a < argc; a++) {
		if (!std::strcmp(argv[a], "--only") && a + 1 < argc) {
			only.clear();
			std::string s = argv[++a];
			size_t p = 0;
			while (p <= s.size()) {
				size_t q = s.find(',', p);
				if (q == std::string::npos) q = s.size();
				only.insert(s.substr(p, q - p));
				p = q + 1;
			}
			continue;
		}
		if (!std::strcmp(argv[a], "--tile") && a + 1 < argc) { tileT = std::atoi(argv[++a]); continue; }
		if (!std::strcmp(argv[a], "--overlap") && a + 1 < argc) { tileO = std::atoi(argv[++a]); continue; }
		if (!std::strcmp(argv[a], "--tol") && a + 1 < argc) { tol = std::atof(argv[++a]); continue; }
		if (!std::strcmp(argv[a], "--double")) { tileDouble = true; continue; }
		if (!std::strcmp(argv[a], "--parallel-setup")) { tileParallel = true; continue; }
		if (!std::strcmp(argv[a], "--threads") && a + 1 < argc) { ThreadLimit() = std::atoi(argv[++a]); continue; }
		Problem P;
		if (!Load(argv[a], P)) { std::printf("can't read %s\n", argv[a]); continue; }
		std::printf("\n%s: %dx%dx%d cells, %ld unknowns, %zu nonzeros, %d floating\n", argv[a],
		            P.Nx, P.Ny, P.Nz, P.M, P.A.v.size(), P.K);
		std::printf("  %-14s %9s %9s %9s %6s %10s %10s\n", "method", "setup s", "factor s", "solve s",
		            "iters", "error", "residual");

		// reference: Accelerate LU (TPP), METIS
		Csc C; C.From(P.A);
		SparseOpaqueSymbolicFactorization sym; SparseMatrix_Double A;
		double t0 = Now();
		Accel(C, P.M, SparseFactorizationLU, SparseOrderMetis, sym, A);
		double t1 = Now();
		SparseOpaqueFactorization_Double F = SparseFactor(sym, A);
		double t2 = Now();
		SparseRefactor(A, &F);              // as Newton would
		double t3 = Now();
		std::vector<double> ref = P.b;
		DenseVector_Double dv = {(int)P.M, ref.data()};
		SparseSolve(F, dv);
		double t4 = Now();
		Line("acc-metis", t1 - t0, t3 - t2, t4 - t3, -2, 0, RelResidual(P, ref), "(reference; factor = refactor)");
		std::printf("  %-14s (first numeric factor %.3f s; largest scaled step %.3g)\n", "", t2 - t1, MaxAbs(ref));
		SparseCleanup(F);

		if (want("f32")) {
			std::vector<float> vf(C.v.begin(), C.v.end());
			SparseMatrix_Float Af;
			Af.structure = A.structure; Af.data = vf.data();
			t0 = Now();
			AccFloat pre; pre.F = SparseFactor(sym, Af); pre.t.resize(P.M);
			t1 = Now();
			if (pre.F.status == SparseStatusOK) {
				std::vector<double> x(P.M);
				t2 = Now();
				int it = Gmres(P.A, pre, P.b.data(), x.data(), tol);
				t3 = Now();
				Line("acc-metis f32", 0, t1 - t0, t3 - t2, it, MaxDiff(x, ref), RelResidual(P, x), "(+GMRES)");
				std::vector<double> y(P.M);
				t2 = Now(); pre.Apply(P.b.data(), y.data()); t3 = Now();
				Line("  f32 alone", 0, 0, t3 - t2, -2, MaxDiff(y, ref), RelResidual(P, y));
				SparseCleanup(pre.F);
			}
		}
		SparseCleanup(sym);

		const struct { const char* key; const char* name; SparseFactorization_t type; SparseOrder_t order; } variants[] = {
			{"amd", "acc-amd", SparseFactorizationLU, SparseOrderAMD},
			{"spp", "acc-metis spp", SparseFactorizationLUSPP, SparseOrderMetis},
		};
		for (auto& vr : variants) {
			if (!want(vr.key)) continue;
			SparseOpaqueSymbolicFactorization s2; SparseMatrix_Double A2;
			t0 = Now();
			bool ok = Accel(C, P.M, vr.type, vr.order, s2, A2);
			t1 = Now();
			if (!ok) { std::printf("  %s: failed\n", vr.name); continue; }
			SparseOpaqueFactorization_Double F2 = SparseFactor(s2, A2);
			t2 = Now();
			SparseRefactor(A2, &F2);
			t3 = Now();
			std::vector<double> x = P.b;
			DenseVector_Double d2 = {(int)P.M, x.data()};
			SparseSolve(F2, d2);
			t4 = Now();
			Line(vr.name, t1 - t0, t3 - t2, t4 - t3, -2, MaxDiff(x, ref), RelResidual(P, x));
			SparseCleanup(F2); SparseCleanup(s2);
		}

		// the engine's banded strip solver (2 strips, as on this machine)
		long hb = 3L * P.Ny * P.Nz;
		double bandGB = (double)P.M * (3 * hb + 1) * 8 / 1e9;
		if (want("band") && bandGB < 6) {
			StripSolver<double> s;
			t0 = Now();
			s.Setup(P.Nx, (int)hb, 2);
			for (long i = 0; i < P.M; i++) for (long k = P.A.rp[i]; k < P.A.rp[i+1]; k++) s.Add(i, P.A.ci[k], P.A.v[k]);
			t1 = Now();
			long bad = s.Factor();
			t2 = Now();
			std::vector<double> x = P.b;
			std::vector<double*> ptr = {x.data()};
			s.Solve(ptr);
			t3 = Now();
			if (bad >= 0) std::printf("  band: singular\n");
			else Line("band", t1 - t0, t2 - t1, t3 - t2, -2, MaxDiff(x, ref), RelResidual(P, x));
		} else if (want("band")) {
			std::printf("  %-14s skipped (%.1f GB)\n", "band", bandGB);
		}

		if (want("ilu")) for (int level : {0, 1, 2}) {
			BlockILU ilu;
			t0 = Now();
			ilu.Symbolic(P.A, 3, level);
			t1 = Now();
			ilu.Factor(P.A);
			t2 = Now();
			std::vector<double> x(P.M);
			int it = Gmres(P.A, ilu, P.b.data(), x.data(), tol);
			t3 = Now();
			char name[32], extra[64];
			std::snprintf(name, sizeof name, "ilu%d", level);
			std::snprintf(extra, sizeof extra, "(%.1f blocks per row)", (double)ilu.rp[ilu.nb] / ilu.nb);
			Line(name, t1 - t0, t2 - t1, t3 - t2, it, MaxDiff(x, ref), RelResidual(P, x), extra);
		}

		if (want("planes")) {
			Planes pl;
			t0 = Now();
			pl.Factor(P);
			t1 = Now();
			std::vector<double> x(P.M);
			int it = Gmres(P.A, pl, P.b.data(), x.data(), tol);
			t2 = Now();
			Line("planes", 0, t1 - t0, t2 - t1, it, MaxDiff(x, ref), RelResidual(P, x), "(single thread)");
		}

		if (want("tiles")) {
			TilePreconditioner tl;
			tl.single = !tileDouble;
			tl.parallelSymbolic = tileParallel;
			t0 = Now();
			{ ColumnGraph g = ColumnGraph::Tensor(P.Nx, P.Ny, P.Nz); tl.Build(P.A, g, 3, tileT, tileO); }
			t1 = Now();
			tl.Factor(P.A);                 // symbolic and numeric
			t2 = Now();
			tl.Factor(P.A);                 // numeric only, as a refactorization
			t3 = Now();
			std::vector<double> x(P.M);
			struct TOp { const Csr* A; long n; mutable double t = 0; mutable int k = 0;
				void MatVec(const double* x, double* y) const { double s = Now(); A->MatVec(x, y); t += Now() - s; k++; } };
			struct TPre : Preconditioner { Preconditioner* p; double t = 0; int k = 0;
				void Apply(const double* r, double* z) override { double s = Now(); p->Apply(r, z); t += Now() - s; k++; } };
			TOp op{&P.A, P.A.n}; TPre tp; tp.p = &tl;
			int it = Gmres(op, tp, P.b.data(), x.data(), tol);
			t4 = Now();
			std::printf("  per iteration (%d): apply %.1f ms each, matvec %.1f ms each, rest %.1f ms per it\n", it,
			            1e3 * tp.t / tp.k, 1e3 * op.t / op.k, 1e3 * (t4 - t3 - tp.t - op.t) / it);
			long local = 0;
			size_t fb = 0;
			for (auto& t : tl.tiles) { local += (long)t.glob.size(); fb += t.lu.FactorBytes(); }
			std::printf("  tile factors %.0f MB in all\n", fb / 1e6);
			char name[32], extra[96];
			std::snprintf(name, sizeof name, "tiles %d/%d", tileT, tileO);
			std::snprintf(extra, sizeof extra, "(%zu tiles, %.2fx unknowns; first factor %.3f s)",
			              tl.tiles.size(), (double)local / P.M, t2 - t1);
			Line(name, t1 - t0, t3 - t2, t4 - t3, it, MaxDiff(x, ref), RelResidual(P, x), extra);
		}
	}
	}
	return 0;
}
