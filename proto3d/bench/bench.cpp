//
//  proto3d/bench/bench.cpp
//
//  Linear-solver benchmark on Newton Jacobians dumped by ../dumpjac.ms.
//  Build and run:   ./build.sh && ./bench dumps/nmos8_0.bin [more files]
//
//  Every method solves the same system, scaled so that the unknowns are
//  dphi (VT), dn/n and dp/p (Newton's own convergence measure) and each row's
//  largest entry is 1.  Errors are reported in that measure against the
//  reference (Accelerate's sparse LU with threshold partial pivoting, double).
//
//  Methods:
//    band      the engine's exact solver (banded LU in parallel strips)
//    acc-*     Accelerate sparse LU (macOS 15.5+): nested dissection (METIS)
//              or AMD ordering; double, and float32 used inside GMRES
//    ilu0/ilu1 GMRES preconditioned by block ILU(k) (3x3 blocks per cell)
//    planes    GMRES preconditioned by one symmetric block Gauss-Seidel
//              sweep over x-z planes, each factored exactly (banded)
//

#include "strips.h"
#include <Accelerate/Accelerate.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

using namespace semisim;

static double Now() {
	return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

//----------------------------------------------------------------------
// The problem

struct Problem {
	int Nx, Ny, Nz, K, N;
	long M;
	std::vector<long> rp;          // CSR (scaled)
	std::vector<int> ci;
	std::vector<double> v;
	std::vector<double> b;         // scaled right-hand side
	std::vector<double> colS, rowS;
	std::vector<uint8_t> flags;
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
	P.colS.assign(P.M, 1.0);
	for (int c = 0; c < P.N; c++) {
		if (P.flags[c] == 1) { P.colS[3L*c+1] = n[c]; P.colS[3L*c+2] = p[c]; }
	}
	std::sort(t.begin(), t.end(), [](const T& a, const T& b) { return a.i != b.i ? a.i < b.i : a.j < b.j; });
	P.rp.assign(P.M + 1, 0);
	for (size_t k = 0; k < t.size(); k++) {
		if (!P.ci.empty() && k > 0 && t[k].i == t[k-1].i && t[k].j == t[k-1].j) { P.v.back() += t[k].v; continue; }
		P.ci.push_back(t[k].j); P.v.push_back(t[k].v); P.rp[t[k].i + 1]++;
	}
	for (long i = 0; i < P.M; i++) P.rp[i+1] += P.rp[i];
	P.rowS.assign(P.M, 1.0);
	for (long i = 0; i < P.M; i++) {
		double big = 0;
		for (long k = P.rp[i]; k < P.rp[i+1]; k++) {
			P.v[k] *= P.colS[P.ci[k]];
			big = std::max(big, std::fabs(P.v[k]));
		}
		if (big > 0) P.rowS[i] = 1 / big;
		for (long k = P.rp[i]; k < P.rp[i+1]; k++) P.v[k] *= P.rowS[i];
	}
	P.b.resize(P.M);
	for (long i = 0; i < P.M; i++) P.b[i] = R[i] * P.rowS[i];
	return true;
}

static void MatVec(const Problem& P, const double* x, double* y) {
	for (long i = 0; i < P.M; i++) {
		double s = 0;
		for (long k = P.rp[i]; k < P.rp[i+1]; k++) s += P.v[k] * x[P.ci[k]];
		y[i] = s;
	}
}

static double Norm(const std::vector<double>& x) {
	double s = 0;
	for (double a : x) s += a*a;
	return std::sqrt(s);
}

static double RelResidual(const Problem& P, const std::vector<double>& x) {
	std::vector<double> r(P.M);
	MatVec(P, x.data(), r.data());
	for (long i = 0; i < P.M; i++) r[i] = P.b[i] - r[i];
	return Norm(r) / Norm(P.b);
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
// Preconditioners and GMRES

struct Precond {
	virtual ~Precond() {}
	virtual void Apply(const double* r, double* z) = 0;   // z = M^-1 r
};

// Restarted GMRES with right preconditioning.  Returns iterations, or -1.
static int Gmres(const Problem& P, Precond& M, std::vector<double>& x, double tol, int restart = 60, int maxIt = 600) {
	long n = P.M;
	x.assign(n, 0);
	double bn = Norm(P.b);
	std::vector<std::vector<double>> V(restart + 1, std::vector<double>(n)), Z(restart, std::vector<double>(n));
	std::vector<double> H((restart + 1) * restart), cs(restart), sn(restart), g(restart + 1), w(n);
	int total = 0;
	while (total < maxIt) {
		MatVec(P, x.data(), w.data());
		for (long i = 0; i < n; i++) V[0][i] = P.b[i] - w[i];
		double beta = Norm(V[0]);
		if (beta <= tol * bn) return total;
		for (long i = 0; i < n; i++) V[0][i] /= beta;
		std::fill(g.begin(), g.end(), 0.0); g[0] = beta;
		int j;
		for (j = 0; j < restart && total < maxIt; j++, total++) {
			M.Apply(V[j].data(), Z[j].data());
			MatVec(P, Z[j].data(), w.data());
			for (int i = 0; i <= j; i++) {            // modified Gram-Schmidt
				double h = 0;
				for (long k = 0; k < n; k++) h += w[k] * V[i][k];
				H[i*restart + j] = h;
				for (long k = 0; k < n; k++) w[k] -= h * V[i][k];
			}
			double hn = Norm(w);
			H[(j+1)*restart + j] = hn;
			for (long k = 0; k < n; k++) V[j+1][k] = w[k] / (hn > 0 ? hn : 1);
			for (int i = 0; i < j; i++) {
				double a = H[i*restart + j], c = H[(i+1)*restart + j];
				H[i*restart + j] = cs[i]*a + sn[i]*c;
				H[(i+1)*restart + j] = -sn[i]*a + cs[i]*c;
			}
			double a = H[j*restart + j], c = H[(j+1)*restart + j];
			double r = std::hypot(a, c);
			cs[j] = a / r; sn[j] = c / r;
			H[j*restart + j] = r; H[(j+1)*restart + j] = 0;
			g[j+1] = -sn[j] * g[j]; g[j] = cs[j] * g[j];
			if (std::fabs(g[j+1]) <= tol * bn) { j++; total++; break; }
		}
		// x += Z y, H y = g (upper triangular, j by j)
		std::vector<double> y(j);
		for (int i = j - 1; i >= 0; i--) {
			double s = g[i];
			for (int k = i + 1; k < j; k++) s -= H[i*restart + k] * y[k];
			y[i] = s / H[i*restart + i];
		}
		for (int i = 0; i < j; i++) for (long k = 0; k < n; k++) x[k] += y[i] * Z[i][k];
		if (std::fabs(g[j]) <= tol * bn) {
			// confirm with the true residual
			if (RelResidual(P, x) <= tol * 10) return total;
		}
	}
	return -1;
}

// 3x3 block helpers (row major)
typedef std::array<double, 9> B3;
static void Inv3(const B3& a, B3& r) {
	// Gauss-Jordan with partial pivoting
	double m[3][6];
	for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) { m[i][j] = a[i*3+j]; m[i][j+3] = i == j; }
	for (int c = 0; c < 3; c++) {
		int pv = c;
		for (int i = c + 1; i < 3; i++) if (std::fabs(m[i][c]) > std::fabs(m[pv][c])) pv = i;
		if (pv != c) for (int j = 0; j < 6; j++) std::swap(m[c][j], m[pv][j]);
		double d = m[c][c];
		if (d == 0) d = 1e-300;
		for (int j = 0; j < 6; j++) m[c][j] /= d;
		for (int i = 0; i < 3; i++) if (i != c) {
			double f = m[i][c];
			for (int j = 0; j < 6; j++) m[i][j] -= f * m[c][j];
		}
	}
	for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) r[i*3+j] = m[i][j+3];
}
static void Mul3(const B3& a, const B3& b, B3& r) {
	for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++)
		r[i*3+j] = a[i*3]*b[j] + a[i*3+1]*b[3+j] + a[i*3+2]*b[6+j];
}

// Block ILU(k) on the cell graph, natural (cell) ordering.
struct BlockILU : Precond {
	int N;
	std::vector<long> rp;          // block CSR of L\U, columns sorted
	std::vector<int> ci;
	std::vector<B3> val;
	std::vector<long> diag;        // position of the diagonal block in each row
	std::vector<B3> dinv;

	void Build(const Problem& P, int level) {
		N = P.N;
		// block pattern of A, with levels
		std::vector<std::vector<int>> cols(N);
		for (long i = 0; i < P.M; i++) for (long k = P.rp[i]; k < P.rp[i+1]; k++) cols[i/3].push_back(P.ci[k] / 3);
		for (auto& c : cols) { std::sort(c.begin(), c.end()); c.erase(std::unique(c.begin(), c.end()), c.end()); }
		std::vector<std::vector<int>> pat(N), lev(N);
		std::vector<int> mark(N, -1), lv(N, 0);
		for (int i = 0; i < N; i++) {
			std::vector<int> row = cols[i];
			for (int j : row) { mark[j] = i; lv[j] = 0; }
			// eliminate in increasing column order; the row grows as we go
			for (size_t q = 0; q < row.size(); q++) {
				std::sort(row.begin() + q, row.end());
				int k = row[q];
				if (k >= i) break;
				for (size_t t = 0; t < pat[k].size(); t++) {
					int j = pat[k][t];
					if (j <= k) continue;
					int nl = lv[k] + lev[k][t] + 1;
					if (nl > level) continue;
					if (mark[j] != i) { mark[j] = i; lv[j] = nl; row.push_back(j); }
					else if (nl < lv[j]) lv[j] = nl;
				}
			}
			std::sort(row.begin(), row.end());
			pat[i] = row;
			for (int j : row) lev[i].push_back(lv[j]);
		}
		rp.assign(N + 1, 0);
		for (int i = 0; i < N; i++) rp[i+1] = rp[i] + pat[i].size();
		ci.resize(rp[N]); val.assign(rp[N], B3{});
		diag.resize(N);
		for (int i = 0; i < N; i++) for (size_t t = 0; t < pat[i].size(); t++) {
			ci[rp[i] + t] = pat[i][t];
			if (pat[i][t] == i) diag[i] = rp[i] + t;
		}
		dinv.resize(N);
	}

	void Factor(const Problem& P) {
		for (auto& b : val) b.fill(0);
		std::vector<long> pos(N, -1);
		for (long i = 0; i < P.M; i++) {
			int bi = (int)(i / 3);
			for (long t = rp[bi]; t < rp[bi+1]; t++) pos[ci[t]] = t;
			for (long k = P.rp[i]; k < P.rp[i+1]; k++) {
				int j = P.ci[k];
				val[pos[j/3]][(i%3)*3 + j%3] += P.v[k];
			}
		}
		std::fill(pos.begin(), pos.end(), -1);
		B3 L, T;
		for (int i = 0; i < N; i++) {
			for (long t = rp[i]; t < rp[i+1]; t++) pos[ci[t]] = t;
			for (long t = rp[i]; t < diag[i]; t++) {
				int k = ci[t];
				Mul3(val[t], dinv[k], L);
				val[t] = L;
				for (long u = diag[k] + 1; u < rp[k+1]; u++) {
					long q = pos[ci[u]];
					if (q < 0) continue;
					Mul3(L, val[u], T);
					for (int e = 0; e < 9; e++) val[q][e] -= T[e];
				}
			}
			Inv3(val[diag[i]], dinv[i]);
			for (long t = rp[i]; t < rp[i+1]; t++) pos[ci[t]] = -1;
		}
	}

	void Apply(const double* r, double* z) override {
		for (int i = 0; i < N; i++) {
			double s[3] = {r[3*i], r[3*i+1], r[3*i+2]};
			for (long t = rp[i]; t < diag[i]; t++) {
				const B3& a = val[t]; const double* y = z + 3L*ci[t];
				for (int e = 0; e < 3; e++) s[e] -= a[e*3]*y[0] + a[e*3+1]*y[1] + a[e*3+2]*y[2];
			}
			z[3*i] = s[0]; z[3*i+1] = s[1]; z[3*i+2] = s[2];
		}
		for (int i = N - 1; i >= 0; i--) {
			double s[3] = {z[3*i], z[3*i+1], z[3*i+2]};
			for (long t = diag[i] + 1; t < rp[i+1]; t++) {
				const B3& a = val[t]; const double* y = z + 3L*ci[t];
				for (int e = 0; e < 3; e++) s[e] -= a[e*3]*y[0] + a[e*3+1]*y[1] + a[e*3+2]*y[2];
			}
			const B3& d = dinv[i];
			for (int e = 0; e < 3; e++) z[3*i+e] = d[e*3]*s[0] + d[e*3+1]*s[1] + d[e*3+2]*s[2];
		}
	}
	long Blocks() const { return rp[N]; }
};

// Symmetric block Gauss-Seidel over x-z planes (constant iy), each plane
// factored exactly by banded LU: unknown (ix, iz, k) of a plane is
// (ix*Nz + iz)*3 + k, half-bandwidth 3 Nz + 2.
struct Planes : Precond {
	const Problem* P;
	int Ny, Nz, np;                 // np: unknowns per plane
	std::vector<BandLU<double>> lu;
	std::vector<double> tmp;
	long Local(long g) const {      // global unknown -> index within its plane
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
		for (long i = 0; i < p.M; i++) {
			int py = PlaneOf(i);
			for (long k = p.rp[i]; k < p.rp[i+1]; k++) {
				if (PlaneOf(p.ci[k]) == py) lu[py].Add(Local(i), Local(p.ci[k]), p.v[k]);
			}
		}
		for (int y = 0; y < Ny; y++) lu[y].Factor();
		tmp.resize(np);
	}

	// z_plane = A_yy^-1 (r - sum over other planes A_yj z_j)
	void Sweep(int y, const double* r, double* z) {
		const Problem& p = *P;
		std::vector<long> idx;
		for (int ix = 0; ix < p.Nx; ix++) for (int iz = 0; iz < Nz; iz++) {
			long c = ((long)ix * Ny + y) * Nz + iz;
			for (int k = 0; k < 3; k++) {
				long g = 3*c + k;
				double s = r[g];
				for (long q = p.rp[g]; q < p.rp[g+1]; q++) {
					if (PlaneOf(p.ci[q]) != y) s -= p.v[q] * z[p.ci[q]];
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

//----------------------------------------------------------------------
// Accelerate

struct Acc {
	SparseMatrix_Double A;
	std::vector<int> row, col;
	std::vector<double> val;
	SparseOpaqueSymbolicFactorization sym;
	SparseOpaqueFactorization_Double F;
	SparseOpaqueFactorization_Float Ff;
	SparseMatrix_Float Af;
	std::vector<float> valf;
	bool haveF = false, haveFf = false;

	void Convert(const Problem& P) {
		row.clear(); col.clear(); val.clear();
		for (long i = 0; i < P.M; i++) for (long k = P.rp[i]; k < P.rp[i+1]; k++) {
			row.push_back((int)i); col.push_back(P.ci[k]); val.push_back(P.v[k]);
		}
		SparseAttributes_t at = {};
		at.kind = SparseOrdinary;
		A = SparseConvertFromCoordinate((int)P.M, (int)P.M, (long)val.size(), 1, at, row.data(), col.data(), val.data());
		valf.assign(val.begin(), val.end());
		Af = SparseConvertFromCoordinate((int)P.M, (int)P.M, (long)valf.size(), 1, at, row.data(), col.data(), valf.data());
	}
	bool Symbolic(SparseFactorization_t type, SparseOrder_t order) {
		SparseSymbolicFactorOptions o = {};
		o.control = SparseDefaultControl;
		o.orderMethod = order;
		o.malloc = malloc;
		o.free = free;
		sym = SparseFactor(type, A.structure, o);
		return sym.status == SparseStatusOK;
	}
	bool Numeric() {
		if (haveF) SparseRefactor(A, &F);
		else { F = SparseFactor(sym, A); haveF = true; }
		return F.status == SparseStatusOK;
	}
	bool NumericF() {
		if (haveFf) SparseRefactor(Af, &Ff);
		else { Ff = SparseFactor(sym, Af); haveFf = true; }
		return Ff.status == SparseStatusOK;
	}
	void Solve(std::vector<double>& xb) {
		DenseVector_Double d = {(int)xb.size(), xb.data()};
		SparseSolve(F, d);
	}
	void Done() {
		if (haveF) SparseCleanup(F);
		if (haveFf) SparseCleanup(Ff);
		haveF = haveFf = false;
		SparseCleanup(sym);
	}
};

struct AccFloatPre : Precond {
	Acc* acc; std::vector<float> t;
	void Apply(const double* r, double* z) override {
		long n = (long)acc->val.size() ? 0 : 0;
		(void)n;
		t.assign(r, r + t.size());
		DenseVector_Float d = {(int)t.size(), t.data()};
		SparseSolve(acc->Ff, d);
		for (size_t i = 0; i < t.size(); i++) z[i] = t[i];
	}
};

//----------------------------------------------------------------------

static void Line(const char* name, double tSetup, double tFactor, double tSolve, int iters,
                 double err, double res, const char* extra = "") {
	std::printf("  %-14s %9.3f %9.3f %9.4f %6s %10.2e %10.2e  %s\n", name, tSetup, tFactor, tSolve,
	            iters < 0 ? (iters == -1 ? "fail" : "-") : std::to_string(iters).c_str(), err, res, extra);
}

int main(int argc, char** argv) {
	bool noBand = false;
	for (int a = 1; a < argc; a++) {
		if (!std::strcmp(argv[a], "--noband")) { noBand = true; continue; }
		Problem P;
		if (!Load(argv[a], P)) { std::printf("can't read %s\n", argv[a]); continue; }
		std::printf("\n%s: %dx%dx%d cells, %ld unknowns, %zu nonzeros, %d floating\n", argv[a],
		            P.Nx, P.Ny, P.Nz, P.M, P.v.size(), P.K);
		std::printf("  %-14s %9s %9s %9s %6s %10s %10s\n", "method", "setup s", "factor s", "solve s",
		            "iters", "error", "residual");

		// reference: Accelerate LU (TPP), METIS
		Acc acc; acc.Convert(P);
		double t0 = Now();
		acc.Symbolic(SparseFactorizationLU, SparseOrderMetis);
		double t1 = Now();
		acc.Numeric();
		double t2 = Now();
		acc.Numeric();                      // refactor, as Newton would
		double t3 = Now();
		std::vector<double> ref = P.b;
		acc.Solve(ref);
		double t4 = Now();
		double dx = MaxAbs(ref);
		Line("acc-metis", t1 - t0, t3 - t2, t4 - t3, -2, 0, RelResidual(P, ref), "(reference; factor = refactor)");
		std::printf("  %-14s (first numeric factor %.3f s; largest scaled step %.3g)\n", "", t2 - t1, dx);

		// float32 factors of the same ordering, as a GMRES preconditioner
		t0 = Now();
		bool okf = acc.NumericF();
		t1 = Now();
		if (okf) {
			AccFloatPre pre; pre.acc = &acc; pre.t.resize(P.M);
			std::vector<double> x;
			t2 = Now();
			int it = Gmres(P, pre, x, 1e-10);
			t3 = Now();
			Line("acc-metis f32", 0, t1 - t0, t3 - t2, it, MaxDiff(x, ref), RelResidual(P, x), "(+GMRES to 1e-10)");
			std::vector<double> y = P.b;
			std::vector<float> yf(y.begin(), y.end());
			DenseVector_Float d = {(int)yf.size(), yf.data()};
			t2 = Now(); SparseSolve(acc.Ff, d); t3 = Now();
			for (size_t i = 0; i < y.size(); i++) y[i] = yf[i];
			Line("  f32 alone", 0, 0, t3 - t2, -2, MaxDiff(y, ref), RelResidual(P, y));
		} else {
			std::printf("  acc-metis f32: factor failed\n");
		}
		acc.Done();

		const struct { const char* name; SparseFactorization_t type; SparseOrder_t order; } variants[] = {
			{"acc-amd", SparseFactorizationLU, SparseOrderAMD},
			{"acc-metis spp", SparseFactorizationLUSPP, SparseOrderMetis},
		};
		for (auto& vr : variants) {
			Acc a2; a2.Convert(P);
			t0 = Now();
			bool ok = a2.Symbolic(vr.type, vr.order);
			t1 = Now();
			ok = ok && a2.Numeric();
			t2 = Now();
			ok = ok && a2.Numeric();
			t3 = Now();
			if (!ok) { std::printf("  %s: failed\n", vr.name); continue; }
			std::vector<double> x = P.b;
			a2.Solve(x);
			t4 = Now();
			Line(vr.name, t1 - t0, t3 - t2, t4 - t3, -2, MaxDiff(x, ref), RelResidual(P, x));
			a2.Done();
		}

		// the engine's banded strip solver (2 strips, as on this machine)
		long hb = 3L * P.Ny * P.Nz;
		double bandGB = (double)P.M * (3 * hb + 1) * 8 / 1e9;
		if (!noBand && bandGB < 6) {
			StripSolver<double> s;
			t0 = Now();
			s.Setup(P.Nx, (int)hb, 2);
			for (long i = 0; i < P.M; i++) for (long k = P.rp[i]; k < P.rp[i+1]; k++) s.Add(i, P.ci[k], P.v[k]);
			t1 = Now();
			long bad = s.Factor();
			t2 = Now();
			std::vector<double> x = P.b;
			std::vector<double*> ptr = {x.data()};
			s.Solve(ptr);
			t3 = Now();
			if (bad >= 0) std::printf("  band: singular\n");
			else Line("band", t1 - t0, t2 - t1, t3 - t2, -2, MaxDiff(x, ref), RelResidual(P, x));
		} else {
			std::printf("  %-14s skipped (%.1f GB)\n", "band", bandGB);
		}

		// GMRES + block ILU(k)
		for (int level : {0, 1, 2}) {
			BlockILU ilu;
			t0 = Now();
			ilu.Build(P, level);
			t1 = Now();
			ilu.Factor(P);
			t2 = Now();
			std::vector<double> x;
			int it = Gmres(P, ilu, x, 1e-10);
			t3 = Now();
			char name[32], extra[64];
			std::snprintf(name, sizeof name, "ilu%d", level);
			std::snprintf(extra, sizeof extra, "(%.1f blocks per row)", (double)ilu.Blocks() / P.N);
			Line(name, t1 - t0, t2 - t1, t3 - t2, it, it >= 0 ? MaxDiff(x, ref) : NAN, RelResidual(P, x), extra);
		}

		// GMRES + plane Gauss-Seidel
		{
			Planes pl;
			t0 = Now();
			pl.Factor(P);
			t1 = Now();
			std::vector<double> x;
			int it = Gmres(P, pl, x, 1e-10);
			t2 = Now();
			Line("planes", 0, t1 - t0, t2 - t1, it, it >= 0 ? MaxDiff(x, ref) : NAN, RelResidual(P, x), "(single thread)");
		}
	}
	return 0;
}
