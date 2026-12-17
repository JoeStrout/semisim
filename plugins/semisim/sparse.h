//
//  plugins/semisim/sparse.h
//
//  Sparse linear systems for 3D devices, where the banded solver (strips.h)
//  costs seconds per factorization (see proto3d/bench/README.md).
//
//  SparseSystem assembles a matrix from Add(i, j, v) calls, in any order and
//  with repeats (summed), and solves it by one of:
//    - sparse LU with nested-dissection (METIS) ordering, from Apple's
//      Accelerate framework (macOS 15.5 and later): the ordering and symbolic
//      analysis are done once per pattern, then each Factor is numeric only;
//    - GMRES preconditioned by block ILU(2), everywhere else (or on request);
//    - GMRES preconditioned by tiles (restricted additive Schwarz): the
//      columns are split into tiles of at most tileSize^2 columns (full
//      depth), each extended by tileOverlap layers of neighboring columns and
//      factored by sparse LU (Accelerate); each tile's solution is kept on its
//      own columns.  Work grows only linearly with
//      the device, and the GMRES iterations hardly grow at all (see
//      proto3d/bench/README.md).
//  The pattern is found from the first assembly and reused while the
//  sequence of (i, j) pairs stays the same (it is rebuilt if it changes).
//
//  Before factoring, the matrix is scaled: columns by the caller's colScale
//  (e.g. n and p, so the unknowns become relative changes), then rows so each
//  row's largest entry is 1.  Solutions are returned unscaled.
//

#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <atomic>
#include <cstdint>
#include <mutex>
#include <thread>
#include <vector>
#ifdef __APPLE__
#include <Accelerate/Accelerate.h>
#endif

namespace semisim {

// Threads for the parallel loops below (0: one per core).
inline int& ThreadLimit() { static int limit = 0; return limit; }
inline int ThreadCount() {
	int T = (int)std::max(1u, std::thread::hardware_concurrency());
	return ThreadLimit() > 0 ? std::min(T, ThreadLimit()) : T;
}

// Run f(i) for i in [0, n) on all cores.
template <typename F>
inline void ParallelFor(int n, F f) {
	int T = std::min(ThreadCount(), std::max(1, n));
	if (T <= 1) { for (int i = 0; i < n; i++) f(i); return; }
	std::atomic<int> next(0);
	std::vector<std::thread> pool;
	for (int t = 0; t < T; t++) pool.emplace_back([&]() {
		for (int i; (i = next++) < n; ) f(i);
	});
	for (auto& th : pool) th.join();
}

// Run f(lo, hi) over [0, n) in chunks, one per core (serially if n is small).
template <typename F>
inline void ParallelRange(long n, F f, long serialBelow = 32768) {
	int T = ThreadCount();
	if (n < serialBelow || T <= 1) { f(0L, n); return; }
	std::vector<std::thread> pool;
	for (int t = 1; t < T; t++) pool.emplace_back([=, &f]() { f(n * t / T, n * (t + 1) / T); });
	f(0L, n / T);
	for (auto& th : pool) th.join();
}

// The lateral layout of a column mesh, for tiles: column centers, neighbors,
// and Nz cells per column (cell c = k*Nz + iz of column k).
struct ColumnGraph {
	std::vector<double> cx, cy;
	std::vector<std::vector<int>> adj;
	int Nz = 1;
	int Count() const { return (int)cx.size(); }
	// A tensor grid's (column k = ix*Ny + iy, unit spacing)
	static ColumnGraph Tensor(int Nx, int Ny, int Nz) {
		ColumnGraph g;
		g.Nz = Nz;
		g.adj.resize((size_t)Nx * Ny);
		for (int ix = 0; ix < Nx; ix++) for (int iy = 0; iy < Ny; iy++) {
			int k = ix * Ny + iy;
			g.cx.push_back(ix + 0.5); g.cy.push_back(iy + 0.5);
			if (ix > 0) g.adj[k].push_back(k - Ny);
			if (ix + 1 < Nx) g.adj[k].push_back(k + Ny);
			if (iy > 0) g.adj[k].push_back(k - 1);
			if (iy + 1 < Ny) g.adj[k].push_back(k + 1);
		}
		return g;
	}
};

// Compressed sparse rows
struct Csr {
	long n = 0;
	std::vector<long> rp;
	std::vector<int> ci;
	std::vector<double> v;
	void MatVec(const double* x, double* y) const {
		ParallelRange(n, [&](long lo, long hi) {
			for (long i = lo; i < hi; i++) {
				double s = 0;
				for (long k = rp[i]; k < rp[i+1]; k++) s += v[k] * x[ci[k]];
				y[i] = s;
			}
		});
	}
};

struct Preconditioner {
	virtual ~Preconditioner() {}
	virtual void Apply(const double* r, double* z) = 0;   // z = M^-1 r
};

inline double Norm2(const double* x, long n) {
	double s = 0;
	for (long i = 0; i < n; i++) s += x[i] * x[i];
	return std::sqrt(s);
}

// Restarted GMRES with right preconditioning: solves A x = b from x = 0 to a
// relative residual of tol.  A is any operator with n and MatVec(x, y).
// Returns the iterations, or -1 if it gave up.
template <typename Op>
inline int Gmres(const Op& A, Preconditioner& M, const double* b, double* x,
                 double tol, int restart = 60, int maxIt = 1000) {
	long n = A.n;
	std::fill(x, x + n, 0.0);
	double bn = Norm2(b, n);
	if (bn == 0) return 0;
	// the Krylov basis grows as needed (a full one is restart * n * 16 bytes)
	std::vector<std::vector<double>> V(1, std::vector<double>(n)), Z;
	std::vector<double> H((restart + 1) * restart), cs(restart), sn(restart), g(restart + 1), w(n), y(restart);
	int total = 0;
	while (total < maxIt) {
		A.MatVec(x, w.data());
		for (long i = 0; i < n; i++) V[0][i] = b[i] - w[i];
		double beta = Norm2(V[0].data(), n);
		if (beta <= tol * bn) return total;
		for (long i = 0; i < n; i++) V[0][i] /= beta;
		std::fill(g.begin(), g.end(), 0.0);
		g[0] = beta;
		int j = 0;
		bool done = false;
		while (j < restart && total < maxIt) {
			if ((int)Z.size() <= j) Z.emplace_back(n);
			if ((int)V.size() <= j + 1) V.emplace_back(n);
			M.Apply(V[j].data(), Z[j].data());
			A.MatVec(Z[j].data(), w.data());
			// classical Gram-Schmidt, twice (two parallel passes each)
			for (int i = 0; i <= j; i++) H[i*restart + j] = 0;
			for (int pass = 0; pass < 2; pass++) {
				// partial sums per chunk, added in chunk order (so runs repeat exactly)
				std::vector<double> h(j + 1, 0.0);
				std::vector<std::pair<long, std::vector<double>>> parts;
				std::mutex mu;
				ParallelRange(n, [&](long lo, long hi) {
					std::vector<double> part(j + 1, 0.0);
					for (int i = 0; i <= j; i++) {
						const double* vi = V[i].data();
						double acc = 0;
						for (long k = lo; k < hi; k++) acc += w[k] * vi[k];
						part[i] = acc;
					}
					std::lock_guard<std::mutex> lock(mu);
					parts.push_back({lo, std::move(part)});
				}, 8192);
				std::sort(parts.begin(), parts.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
				for (auto& pt : parts) for (int i = 0; i <= j; i++) h[i] += pt.second[i];
				ParallelRange(n, [&](long lo, long hi) {
					for (int i = 0; i <= j; i++) {
						const double* vi = V[i].data();
						double hi_ = h[i];
						for (long k = lo; k < hi; k++) w[k] -= hi_ * vi[k];
					}
				}, 8192);
				for (int i = 0; i <= j; i++) H[i*restart + j] += h[i];
			}
			double hn = Norm2(w.data(), n);
			H[(j+1)*restart + j] = hn;
			for (long k = 0; k < n; k++) V[j+1][k] = w[k] / (hn > 0 ? hn : 1);
			for (int i = 0; i < j; i++) {
				double a = H[i*restart + j], c = H[(i+1)*restart + j];
				H[i*restart + j] = cs[i]*a + sn[i]*c;
				H[(i+1)*restart + j] = -sn[i]*a + cs[i]*c;
			}
			double a = H[j*restart + j], c = H[(j+1)*restart + j];
			double r = std::hypot(a, c);
			if (r == 0) r = 1e-300;
			cs[j] = a / r; sn[j] = c / r;
			H[j*restart + j] = r; H[(j+1)*restart + j] = 0;
			g[j+1] = -sn[j] * g[j]; g[j] = cs[j] * g[j];
			j++; total++;
			if (std::fabs(g[j]) <= tol * bn) { done = true; break; }
		}
		for (int i = j - 1; i >= 0; i--) {
			double s = g[i];
			for (int k = i + 1; k < j; k++) s -= H[i*restart + k] * y[k];
			y[i] = s / H[i*restart + i];
		}
		for (int i = 0; i < j; i++) for (long k = 0; k < n; k++) x[k] += y[i] * Z[i][k];
		if (done) {
			// confirm with the true residual (restarts if it falls short)
			A.MatVec(x, w.data());
			for (long i = 0; i < n; i++) w[i] = b[i] - w[i];
			if (Norm2(w.data(), n) <= 10 * tol * bn) return total;
		}
	}
	return -1;
}

// Block ILU(k), with B x B blocks (B = 1 or 3: unknowns B*c .. B*c+B-1 of
// cell c), in the natural order.  Fill is allowed up to level k.
struct BlockILU : Preconditioner {
	int B = 3, nb = 0;
	std::vector<long> rp;          // block rows of L\U, columns sorted
	std::vector<int> ci;
	std::vector<double> val;       // B*B per block, row major
	std::vector<long> diag;        // the diagonal block of each row
	std::vector<double> dinv;      // inverses of the U diagonal blocks

	void Symbolic(const Csr& A, int blockSize, int level) {
		B = blockSize; nb = (int)(A.n / B);
		std::vector<std::vector<int>> cols(nb);
		for (long i = 0; i < A.n; i++) for (long k = A.rp[i]; k < A.rp[i+1]; k++) cols[i/B].push_back(A.ci[k] / B);
		std::vector<std::vector<int>> pat(nb), lev(nb);
		std::vector<int> mark(nb, -1), lv(nb, 0);
		for (int i = 0; i < nb; i++) {
			std::vector<int>& row = cols[i];
			row.push_back(i);
			std::sort(row.begin(), row.end());
			row.erase(std::unique(row.begin(), row.end()), row.end());
			for (int j : row) { mark[j] = i; lv[j] = 0; }
			// eliminate in increasing column order; fill joins the row as we go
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
			std::vector<int>().swap(cols[i]);
		}
		rp.assign(nb + 1, 0);
		for (int i = 0; i < nb; i++) rp[i+1] = rp[i] + (long)pat[i].size();
		ci.resize(rp[nb]);
		diag.resize(nb);
		for (int i = 0; i < nb; i++) for (size_t t = 0; t < pat[i].size(); t++) {
			ci[rp[i] + t] = pat[i][t];
			if (pat[i][t] == i) diag[i] = rp[i] + (long)t;
		}
		val.assign(rp[nb] * B * B, 0.0);
		dinv.assign((size_t)nb * B * B, 0.0);
	}

	void Factor(const Csr& A) {
		const int BB = B * B;
		std::fill(val.begin(), val.end(), 0.0);
		std::vector<long> pos(nb, -1);
		for (long i = 0; i < A.n; i++) {
			int bi = (int)(i / B);
			if (i % B == 0) for (long t = rp[bi]; t < rp[bi+1]; t++) pos[ci[t]] = t;
			for (long k = A.rp[i]; k < A.rp[i+1]; k++) {
				int j = A.ci[k];
				val[pos[j/B]*BB + (i%B)*B + j%B] += A.v[k];
			}
		}
		std::fill(pos.begin(), pos.end(), -1);
		double L[9], T[9];
		for (int i = 0; i < nb; i++) {
			for (long t = rp[i]; t < rp[i+1]; t++) pos[ci[t]] = t;
			for (long t = rp[i]; t < diag[i]; t++) {
				int k = ci[t];
				Mul(&val[t*BB], &dinv[(size_t)k*BB], L);
				std::copy(L, L + BB, &val[t*BB]);
				for (long u = diag[k] + 1; u < rp[k+1]; u++) {
					long q = pos[ci[u]];
					if (q < 0) continue;
					Mul(L, &val[u*BB], T);
					for (int e = 0; e < BB; e++) val[q*BB + e] -= T[e];
				}
			}
			Invert(&val[diag[i]*BB], &dinv[(size_t)i*BB]);
			for (long t = rp[i]; t < rp[i+1]; t++) pos[ci[t]] = -1;
		}
	}

	void Apply(const double* r, double* z) override {
		const int BB = B * B;
		double s[3];
		for (int i = 0; i < nb; i++) {
			for (int e = 0; e < B; e++) s[e] = r[(long)B*i + e];
			for (long t = rp[i]; t < diag[i]; t++) {
				const double* a = &val[t*BB]; const double* y = z + (long)B*ci[t];
				for (int e = 0; e < B; e++) for (int f = 0; f < B; f++) s[e] -= a[e*B + f] * y[f];
			}
			for (int e = 0; e < B; e++) z[(long)B*i + e] = s[e];
		}
		for (int i = nb - 1; i >= 0; i--) {
			for (int e = 0; e < B; e++) s[e] = z[(long)B*i + e];
			for (long t = diag[i] + 1; t < rp[i+1]; t++) {
				const double* a = &val[t*BB]; const double* y = z + (long)B*ci[t];
				for (int e = 0; e < B; e++) for (int f = 0; f < B; f++) s[e] -= a[e*B + f] * y[f];
			}
			const double* d = &dinv[(size_t)i*BB];
			for (int e = 0; e < B; e++) {
				double acc = 0;
				for (int f = 0; f < B; f++) acc += d[e*B + f] * s[f];
				z[(long)B*i + e] = acc;
			}
		}
	}

private:
	void Mul(const double* a, const double* b, double* r) const {
		for (int i = 0; i < B; i++) for (int j = 0; j < B; j++) {
			double s = 0;
			for (int k = 0; k < B; k++) s += a[i*B + k] * b[k*B + j];
			r[i*B + j] = s;
		}
	}
	void Invert(const double* a, double* r) const {
		double m[3][6];
		for (int i = 0; i < B; i++) for (int j = 0; j < B; j++) { m[i][j] = a[i*B + j]; m[i][j+B] = i == j; }
		for (int c = 0; c < B; c++) {
			int pv = c;
			for (int i = c + 1; i < B; i++) if (std::fabs(m[i][c]) > std::fabs(m[pv][c])) pv = i;
			if (pv != c) for (int j = 0; j < 2*B; j++) std::swap(m[c][j], m[pv][j]);
			double d = m[c][c];
			if (d == 0) d = 1e-300;
			for (int j = 0; j < 2*B; j++) m[c][j] /= d;
			for (int i = 0; i < B; i++) if (i != c) {
				double f = m[i][c];
				for (int j = 0; j < 2*B; j++) m[i][j] -= f * m[c][j];
			}
		}
		for (int i = 0; i < B; i++) for (int j = 0; j < B; j++) r[i*B + j] = m[i][j+B];
	}
};

#ifdef __APPLE__
// Accelerate's sparse LU (needs macOS 15.5 at run time: check Available()).
// With single = true (set before Symbolic) the factors are float32: half the
// memory and half the solve time (solves are memory-bound), at about 1e-4
// accuracy -- plenty for a preconditioner.
struct AccelerateLU {
	static bool Available() {
		if (__builtin_available(macOS 15.5, *)) return true;
		return false;
	}
	bool single = false;
	bool haveSym = false, haveNum = false;
	SparseOpaqueSymbolicFactorization sym;
	SparseOpaqueFactorization_Double num;
	SparseOpaqueFactorization_Float numF;
	SparseMatrix_Double A;
	SparseMatrix_Float AF;
	const double* data = nullptr;
	std::vector<float> dataF, xbF;   // float32 values and solve vector
	std::vector<double> ws;          // solve workspace (no allocation per solve)

	// The pattern, in compressed columns (kept alive by the caller, whose
	// data the next Numeric reads).
	bool Symbolic(int n, long* colStarts, int* rows, double* vals) __attribute__((availability(macos, introduced=15.5))) {
		Release();
		SparseAttributes_t at = {};
		at.kind = SparseOrdinary;
		A.structure.rowCount = n;
		A.structure.columnCount = n;
		A.structure.columnStarts = colStarts;
		A.structure.rowIndices = rows;
		A.structure.attributes = at;
		A.structure.blockSize = 1;
		A.data = vals;
		data = vals;
		if (single) {
			dataF.resize(colStarts[n]);
			xbF.resize(n);
			AF.structure = A.structure;
			AF.data = dataF.data();
		}
		SparseSymbolicFactorOptions o = {};
		o.control = SparseDefaultControl;
		o.orderMethod = SparseOrderMetis;
		o.malloc = malloc;
		o.free = free;
		sym = SparseFactor(SparseFactorizationLU, A.structure, o);
		haveSym = sym.status == SparseStatusOK;
		return haveSym;
	}
	bool Numeric() __attribute__((availability(macos, introduced=15.5))) {
		size_t need;
		bool ok;
		if (single) {
			for (size_t q = 0; q < dataF.size(); q++) dataF[q] = (float)data[q];
			if (haveNum) SparseRefactor(AF, &numF);
			else { numF = SparseFactor(sym, AF); haveNum = true; }
			need = numF.solveWorkspaceRequiredStatic + numF.solveWorkspaceRequiredPerRHS;
			ok = numF.status == SparseStatusOK;
		} else {
			if (haveNum) SparseRefactor(A, &num);
			else { num = SparseFactor(sym, A); haveNum = true; }
			need = num.solveWorkspaceRequiredStatic + num.solveWorkspaceRequiredPerRHS;
			ok = num.status == SparseStatusOK;
		}
		if (ws.size() * sizeof(double) < need) ws.resize(need / sizeof(double) + 2);
		return ok;
	}
	void Solve(double* xb) __attribute__((availability(macos, introduced=15.5))) {
		int n = (int)A.structure.columnCount;
		if (single) {
			for (int i = 0; i < n; i++) xbF[i] = (float)xb[i];
			DenseMatrix_Float d = {n, 1, n, SparseAttributes_t(), xbF.data()};
			SparseSolve(numF, d, (void*)ws.data());
			for (int i = 0; i < n; i++) xb[i] = xbF[i];
		} else {
			DenseMatrix_Double d = {n, 1, n, SparseAttributes_t(), xb};
			SparseSolve(num, d, (void*)ws.data());
		}
	}
	// Solve for m right-hand sides at once (column-major, leading dimension
	// n): one pass over the factors.
	void SolveMulti(double* X, int m) __attribute__((availability(macos, introduced=15.5))) {
		int n = (int)A.structure.columnCount;
		size_t need = single ? numF.solveWorkspaceRequiredStatic + m * numF.solveWorkspaceRequiredPerRHS
		                     : num.solveWorkspaceRequiredStatic + m * num.solveWorkspaceRequiredPerRHS;
		std::vector<double> w(need / sizeof(double) + 2);
		if (single) {
			std::vector<float> XF((size_t)n * m);
			for (size_t i = 0; i < XF.size(); i++) XF[i] = (float)X[i];
			DenseMatrix_Float d = {n, m, n, SparseAttributes_t(), XF.data()};
			SparseSolve(numF, d, (void*)w.data());
			for (size_t i = 0; i < XF.size(); i++) X[i] = XF[i];
		} else {
			DenseMatrix_Double d = {n, m, n, SparseAttributes_t(), X};
			SparseSolve(num, d, (void*)w.data());
		}
	}
	size_t FactorBytes() const { return haveSym ? (single ? sym.factorSize_Float : sym.factorSize_Double) : 0; }
	void Release() {
		if (__builtin_available(macOS 15.5, *)) {
			if (haveNum) { if (single) SparseCleanup(numF); else SparseCleanup(num); }
			if (haveSym) SparseCleanup(sym);
		}
		haveNum = haveSym = false;
	}
	~AccelerateLU() { Release(); }
};
#endif

#ifdef __APPLE__
// Restricted additive Schwarz over tiles of grid columns (see the top).
struct TilePreconditioner : Preconditioner {
	struct Tile {
		std::vector<long> glob;        // global unknown of each local one (sorted)
		std::vector<uint8_t> core;     // local unknown lies in the tile's own columns
		std::vector<long> cs;          // local matrix, compressed columns
		std::vector<int> rows;
		std::vector<double> vals;
		std::vector<long> from;        // the global CSR entry of each local entry
		AccelerateLU lu;
		std::vector<double> work;
		bool symbolic = false;
		int gen = -1;                  // the generation of its factors (-1: none)
	};
	std::vector<Tile> tiles;
	std::vector<int> owner;          // the tile whose own columns hold each unknown
	// Tiles in use (empty: all).  Factor and Apply skip the others; Apply
	// leaves their unknowns of z alone.
	std::vector<uint8_t> active;
	int generation = 0;              // counts Factor calls
	bool single = true;              // float32 tile factors (set before the first Factor)
	bool parallelSymbolic = false;   // METIS orderings in parallel: faster setup, but not repeatable

	// The tiles' patterns, for a column mesh with B unknowns per cell
	// (unknown B*c + q of cell c = k*Nz + iz): the columns are split by
	// recursive bisection of their centers into tiles of at most T*T columns,
	// and each tile is extended by O layers of neighboring columns.
	void Build(const Csr& A, const ColumnGraph& g, int B, int T, int O) {
		int ncol = g.Count(), Nz = g.Nz;
		std::vector<std::vector<int>> parts;
		std::vector<int> all(ncol);
		for (int k = 0; k < ncol; k++) all[k] = k;
		Bisect(g, all, (size_t)std::max(1, T * T), parts);
		tiles.clear();
		tiles.resize(parts.size());
		ParallelFor((int)tiles.size(), [&](int t) {
			Tile& tl = tiles[t];
			std::vector<int> cols = parts[t], frontier = parts[t];
			std::vector<uint8_t> in(ncol, 0);
			for (int k : cols) in[k] = 1;
			for (int layer = 0; layer < O; layer++) {
				std::vector<int> next;
				for (int k : frontier) for (int j : g.adj[k]) if (!in[j]) { in[j] = 2; next.push_back(j); }
				cols.insert(cols.end(), next.begin(), next.end());
				frontier.swap(next);
			}
			std::sort(cols.begin(), cols.end());
			for (int k : cols) for (int iz = 0; iz < Nz; iz++) {
				long c = (long)k * Nz + iz;
				for (int q = 0; q < B; q++) { tl.glob.push_back((long)B*c + q); tl.core.push_back(in[k] == 1); }
			}
			long n = (long)tl.glob.size();
			struct E { int col, row; long k; };
			std::vector<E> es;
			for (long li = 0; li < n; li++) {
				long g = tl.glob[li];
				for (long q = A.rp[g]; q < A.rp[g+1]; q++) {
					auto it = std::lower_bound(tl.glob.begin(), tl.glob.end(), (long)A.ci[q]);
					if (it == tl.glob.end() || *it != A.ci[q]) continue;
					es.push_back({(int)(it - tl.glob.begin()), (int)li, q});
				}
			}
			std::sort(es.begin(), es.end(), [](const E& a, const E& b) { return a.col != b.col ? a.col < b.col : a.row < b.row; });
			tl.cs.assign(n + 1, 0);
			tl.rows.resize(es.size()); tl.from.resize(es.size()); tl.vals.resize(es.size());
			for (size_t q = 0; q < es.size(); q++) {
				tl.cs[es[q].col + 1]++;
				tl.rows[q] = es[q].row; tl.from[q] = es[q].k;
			}
			for (long j = 0; j < n; j++) tl.cs[j+1] += tl.cs[j];
			tl.work.resize(n);
		});
		owner.assign(A.n, -1);
		for (int t = 0; t < (int)tiles.size(); t++) {
			const Tile& tl = tiles[t];
			for (size_t i = 0; i < tl.glob.size(); i++) if (tl.core[i]) owner[tl.glob[i]] = t;
		}
		active.clear();
		generation = 0;
	}
	bool IsActive(int t) const { return active.empty() || active[t]; }
	std::vector<int> ActiveList() const {
		std::vector<int> v;
		for (int t = 0; t < (int)tiles.size(); t++) if (IsActive(t)) v.push_back(t);
		return v;
	}
	// Factor the active tiles whose factors are older than the last Factor
	// (tiles that have just become active).  Returns false on failure.
	bool FactorStale(const Csr& A) {
		std::vector<int> todo;
		for (int t = 0; t < (int)tiles.size(); t++) if (IsActive(t) && tiles[t].gen < generation) todo.push_back(t);
		return FactorList(A, todo);
	}
	int StaleCount() const {
		int k = 0;
		for (int t = 0; t < (int)tiles.size(); t++) if (IsActive(t) && tiles[t].gen < generation) k++;
		return k;
	}
	// Split cols (by their centers, across the longer side) until each part
	// has at most cap columns.
	static void Bisect(const ColumnGraph& g, std::vector<int>& cols, size_t cap, std::vector<std::vector<int>>& parts) {
		if (cols.size() <= cap) { parts.push_back(cols); return; }
		double x0 = 1e300, x1 = -1e300, y0 = 1e300, y1 = -1e300;
		for (int k : cols) {
			x0 = std::min(x0, g.cx[k]); x1 = std::max(x1, g.cx[k]);
			y0 = std::min(y0, g.cy[k]); y1 = std::max(y1, g.cy[k]);
		}
		bool byX = x1 - x0 >= y1 - y0;
		size_t mid = cols.size() / 2;
		std::nth_element(cols.begin(), cols.begin() + mid, cols.end(), [&](int a, int b) {
			double va = byX ? g.cx[a] : g.cy[a], vb = byX ? g.cx[b] : g.cy[b];
			return va != vb ? va < vb : a < b;
		});
		std::vector<int> lo(cols.begin(), cols.begin() + mid), hi(cols.begin() + mid, cols.end());
		Bisect(g, lo, cap, parts);
		Bisect(g, hi, cap, parts);
	}

	// Factor the active tiles (a new generation).
	bool Factor(const Csr& A) {
		generation++;
		return FactorList(A, ActiveList());
	}
	bool FactorList(const Csr& A, const std::vector<int>& list) {
		std::atomic<bool> ok(true);
		if (__builtin_available(macOS 15.5, *)) {
			// The symbolic analyses (METIS orderings) one at a time, unless
			// parallelSymbolic: run concurrently, they come out a little
			// differently from run to run.
			auto symbolic = [&](Tile& tl) {
				if (tl.symbolic) return true;
				tl.lu.single = single;
				if (!tl.lu.Symbolic((int)tl.glob.size(), tl.cs.data(), tl.rows.data(), tl.vals.data())) return false;
				tl.symbolic = true;
				return true;
			};
			if (!parallelSymbolic) for (int k : list) if (!symbolic(tiles[k])) return false;
			ParallelFor((int)list.size(), [&](int i) {
				Tile& tl = tiles[list[i]];
				if (!symbolic(tl)) { ok = false; return; }
				for (size_t q = 0; q < tl.vals.size(); q++) tl.vals[q] = A.v[tl.from[q]];
				if (!tl.lu.Numeric()) ok = false;
				tl.gen = generation;
			});
		} else {
			return false;
		}
		return ok;
	}
	void Apply(const double* r, double* z) override {
		if (__builtin_available(macOS 15.5, *)) {
			std::vector<int> list = ActiveList();
			ParallelFor((int)list.size(), [&](int i) {
				Tile& tl = tiles[list[i]];
				long n = (long)tl.glob.size();
				for (long i = 0; i < n; i++) tl.work[i] = r[tl.glob[i]];
				tl.lu.Solve(tl.work.data());
				for (long i = 0; i < n; i++) if (tl.core[i]) z[tl.glob[i]] = tl.work[i];
			});
		}
	}
	// z[k] = M^-1 r[k] for several vectors at once.  Each tile solves only
	// the vectors that are nonzero on it (all of them in one pass over its
	// factors); the rest give zero there.
	void ApplyMulti(const std::vector<const double*>& r, const std::vector<double*>& z) {
		if (__builtin_available(macOS 15.5, *)) {
			std::vector<int> list = ActiveList();
			const int K = (int)r.size();
			ParallelFor((int)list.size(), [&](int i) {
				Tile& tl = tiles[list[i]];
				long n = (long)tl.glob.size();
				std::vector<int> ks;
				for (int k = 0; k < K; k++) {
					const double* rk = r[k];
					for (long q = 0; q < n; q++) if (rk[tl.glob[q]] != 0) { ks.push_back(k); break; }
				}
				for (int k = 0; k < K; k++) {
					if (std::find(ks.begin(), ks.end(), k) != ks.end()) continue;
					for (long q = 0; q < n; q++) if (tl.core[q]) z[k][tl.glob[q]] = 0;
				}
				if (ks.empty()) return;
				int m = (int)ks.size();
				std::vector<double> X((size_t)n * m);
				for (int j = 0; j < m; j++) for (long q = 0; q < n; q++) X[(size_t)j*n + q] = r[ks[j]][tl.glob[q]];
				tl.lu.SolveMulti(X.data(), m);
				for (int j = 0; j < m; j++) for (long q = 0; q < n; q++) if (tl.core[q]) z[ks[j]][tl.glob[q]] = X[(size_t)j*n + q];
			});
		}
	}
};
#endif

class SparseSystem {
public:
	enum Method { Auto = 0, Direct = 1, Iterative = 2, Tiles = 3 };
	int method = Auto;             // Auto: Direct where available, else Iterative
	int blockSize = 3;             // unknowns per cell (for ILU and tiles)
	const ColumnGraph* graph = nullptr;   // the column layout (for tiles)
	int tileSize = 24, tileOverlap = 2;
	int builtTileSize = -1, builtTileOverlap = -1;   // what the tiles were built with
	bool repeatable = false;       // tiles: set up so that runs repeat exactly (see TilePreconditioner)
	double tol = 1e-8;             // GMRES relative residual (scaled system)
	int lastIterations = 0;        // GMRES iterations in the last Solve (largest over its right-hand sides)
	bool failed = false;           // GMRES did not converge in the last Solve

	// True if Factor will use sparse direct LU, or tiles.
	bool UsesDirect() const {
#ifdef __APPLE__
		return (method == Auto || method == Direct) && AccelerateLU::Available();
#else
		return false;
#endif
	}
	bool UsesTiles() const {
#ifdef __APPLE__
		return method == Tiles && graph && graph->Count() > 0 && AccelerateLU::Available();
#else
		return false;
#endif
	}
	int TileCount() const {
#ifdef __APPLE__
		return patKind == 2 ? (int)tiles.tiles.size() : 0;
#else
		return 0;
#endif
	}

	// Once a pattern is built, the adds stream into a value per add (vals),
	// as long as they come in the same order as the adds it was built from (a
	// different add falls back to triplets); Assemble sums each entry's adds.
	void Clear() {
		streaming = !keys.empty() && vals.size() == keys.size();
		if (streaming) {
			cursor = 0;
			if (tri.capacity()) std::vector<Triplet>().swap(tri);
		} else {
			tri.clear();
		}
	}
	inline void Add(long i, long j, double v) {
		if (streaming) {
			if (cursor < keys.size() && keys[cursor].first == i && keys[cursor].second == j) {
				vals[cursor++] = v;
				return;
			}
			Unstream();
		}
		tri.push_back({(int)i, (int)j, v});
	}
	// Adds in parallel: Reserve(m) claims the next m adds (false, claiming
	// nothing, if not streaming or there are not that many left) and returns
	// the first one's index; Put(t, i, j, v) then sets add t, and returns
	// false if (i, j) is not that add's entry.  After a false Put, Rewind(t0)
	// to where Reserve started and add one at a time.
	bool Reserve(size_t m, size_t& t0) {
		if (!streaming || cursor + m > keys.size()) return false;
		t0 = cursor; cursor += m;
		return true;
	}
	inline bool Put(size_t t, long i, long j, double v) {
		vals[t] = v;
		return keys[t].first == i && keys[t].second == j;
	}
	void Rewind(size_t t0) { cursor = t0; }

	// Factor the assembled matrix of order n.  colScale (length n, or null)
	// scales the unknowns.  Returns false if the factorization failed.
	bool Factor(long n, const double* colScale) {
		Assemble(n, colScale);
		return Refactor();
	}

	// Take the assembled values (scaled) as the matrix, without factoring:
	// GMRES then solves with them and the preconditioner of the last Factor
	// (tiles and ILU only).  keepScale: scale as the last time (so that a kept
	// preconditioner still matches); returns false, doing nothing, if the
	// pattern has changed (the caller must then refactor).
	bool Assemble(long n, const double* colScale, bool keepScale = false) {
		int kind = UsesTiles() ? 2 : UsesDirect() ? 1 : 0;
		bool tilesChanged = kind == 2 && (tileSize != builtTileSize || tileOverlap != builtTileOverlap);
		if (streaming && cursor != keys.size()) Unstream();
		if (n != A.n || kind != patKind || tilesChanged || !(streaming || SamePattern())) {
			if (streaming) Unstream();
			if (keepScale) return false;
			BuildPattern(n, kind);
		}
		// values, scaled
		if (streaming) {
			// each entry's adds, summed in order (as one at a time would)
			ParallelRange((long)A.v.size(), [&](long lo, long hi) {
				for (long q = lo; q < hi; q++) {
					double sum = 0;
					for (size_t r = invStart[q]; r < invStart[q+1]; r++) sum += vals[invAdd[r]];
					A.v[q] = sum;
				}
			});
		} else {
			std::fill(A.v.begin(), A.v.end(), 0.0);
			for (size_t t = 0; t < tri.size(); t++) A.v[slot[t]] += tri[t].v;
		}
		if (keepScale) {
			ParallelRange(n, [&](long lo, long hi) {
				for (long i = lo; i < hi; i++) for (long k = A.rp[i]; k < A.rp[i+1]; k++) A.v[k] *= rs[i] * cs[A.ci[k]];
			});
			return true;
		}
		cs.assign(n, 1.0);
		if (colScale) for (long j = 0; j < n; j++) cs[j] = colScale[j] > 0 ? colScale[j] : 1.0;
		rs.assign(n, 1.0);
		ParallelRange(n, [&](long lo, long hi) { for (long i = lo; i < hi; i++) {
			double big = 0;
			for (long k = A.rp[i]; k < A.rp[i+1]; k++) {
				A.v[k] *= cs[A.ci[k]];
				big = std::max(big, std::fabs(A.v[k]));
			}
			if (big > 0) rs[i] = 1 / big;
			for (long k = A.rp[i]; k < A.rp[i+1]; k++) A.v[k] *= rs[i];
		} });
		return true;
	}

	// Factor the matrix last assembled.
	bool Refactor() {
		long n = A.n;
#ifdef __APPLE__
		if (patKind == 2) return tiles.Factor(A);
		if (patKind == 1) {
			if (__builtin_available(macOS 15.5, *)) {
				for (size_t k = 0; k < cscOf.size(); k++) cscVal[k] = A.v[cscOf[k]];
				if (!symbolicDone) {
					if (!lu.Symbolic((int)n, cscStart.data(), cscRow.data(), cscVal.data())) return false;
					symbolicDone = true;
				}
				return lu.Numeric();
			}
		}
#endif
		ilu.Factor(A);
		return true;
	}

	// Solve in place, for each right-hand side (length n).
	bool Solve(const std::vector<double*>& rhs) {
		long n = A.n;
		std::vector<double> b(n), x(n);
		lastIterations = 0;
		failed = false;
		for (double* r : rhs) {
			for (long i = 0; i < n; i++) b[i] = r[i] * rs[i];
#ifdef __APPLE__
			if (patKind == 1) {
				if (__builtin_available(macOS 15.5, *)) {
					lu.Solve(b.data());
					for (long i = 0; i < n; i++) r[i] = b[i] * cs[i];
					continue;
				}
			}
#endif
			int it = Gmres(A, Pre(), b.data(), x.data(), tol);
			if (it < 0) failed = true;
			lastIterations = std::max(lastIterations, it);
			for (long i = 0; i < n; i++) r[i] = x[i] * cs[i];
		}
		return !failed;
	}

	// For a caller's own GMRES (e.g. with border rows and columns): the
	// scaled matrix, its scales (A_scaled = diag(rs) A diag(cs)), and the
	// preconditioner.
	const Csr& Matrix() const { return A; }
	const std::vector<double>& RowScale() const { return rs; }
	const std::vector<double>& ColScale() const { return cs; }
	Preconditioner& Pre() {
#ifdef __APPLE__
		if (patKind == 2) return tiles;
#endif
		return ilu;
	}
#ifdef __APPLE__
	TilePreconditioner* TilePre() { return patKind == 2 ? &tiles : nullptr; }
#else
	void* TilePre() { return nullptr; }
#endif

private:
	struct Triplet { int i, j; double v; };
	std::vector<Triplet> tri;
	std::vector<std::pair<int, int>> keys;     // the (i, j) sequence the pattern was built from
	std::vector<long> slot;                    // each Add's entry in A
	std::vector<double> vals;                  // streamed values, one per add (see Clear)
	std::vector<size_t> invStart;              // each entry's adds: invAdd[invStart[q] .. invStart[q+1]), in order
	std::vector<uint32_t> invAdd;
	bool streaming = false;
	size_t cursor = 0;                         // streaming: the next add
	// Leave streaming: the adds so far become triplets.
	void Unstream() {
		tri.clear();
		tri.reserve(keys.size());
		for (size_t t = 0; t < cursor; t++) tri.push_back({keys[t].first, keys[t].second, vals[t]});
		streaming = false;
	}
	Csr A;                                     // scaled values
	std::vector<double> rs, cs;                // row and column scales
	int patKind = -1;                          // 0 ILU, 1 direct, 2 tiles
	bool symbolicDone = false;
	BlockILU ilu;
	std::vector<long> cscStart;                // the same matrix in compressed columns, for Accelerate
	std::vector<int> cscRow;
	std::vector<long> cscOf;                   // CSR entry of each CSC entry
	std::vector<double> cscVal;
#ifdef __APPLE__
	AccelerateLU lu;
	TilePreconditioner tiles;
#endif

	bool SamePattern() const {
		if (keys.size() != tri.size()) return false;
		for (size_t t = 0; t < tri.size(); t++) {
			if (keys[t].first != tri[t].i || keys[t].second != tri[t].j) return false;
		}
		return true;
	}

	void BuildPattern(long n, int kind) {
		keys.resize(tri.size());
		for (size_t t = 0; t < tri.size(); t++) keys[t] = {tri[t].i, tri[t].j};
		std::vector<size_t> order(tri.size());
		for (size_t t = 0; t < order.size(); t++) order[t] = t;
		std::sort(order.begin(), order.end(), [&](size_t a, size_t b) { return keys[a] < keys[b]; });
		A.n = n;
		A.rp.assign(n + 1, 0);
		A.ci.clear();
		slot.assign(tri.size(), 0);
		for (size_t q = 0; q < order.size(); q++) {
			size_t t = order[q];
			if (q == 0 || keys[t] != keys[order[q-1]]) {
				A.ci.push_back(keys[t].second);
				A.rp[keys[t].first + 1]++;
			}
			slot[t] = (long)A.ci.size() - 1;
		}
		for (long i = 0; i < n; i++) A.rp[i+1] += A.rp[i];
		A.v.assign(A.ci.size(), 0.0);
		vals.assign(keys.size(), 0.0);
		invStart.assign(A.ci.size() + 1, 0);
		for (size_t t = 0; t < keys.size(); t++) invStart[slot[t] + 1]++;
		for (size_t q = 0; q < A.ci.size(); q++) invStart[q+1] += invStart[q];
		invAdd.resize(keys.size());
		{
			std::vector<size_t> next(invStart.begin(), invStart.end() - 1);
			for (size_t t = 0; t < keys.size(); t++) invAdd[next[slot[t]]++] = (uint32_t)t;
		}
		patKind = kind;
		symbolicDone = false;
#ifdef __APPLE__
		lu.Release();
		if (kind == 2) {
			tiles.parallelSymbolic = !repeatable;
			tiles.Build(A, *graph, blockSize, tileSize, tileOverlap);
			builtTileSize = tileSize; builtTileOverlap = tileOverlap;
			return;
		}
#endif
		if (kind == 1) {
			// transpose the pattern into compressed columns
			cscStart.assign(n + 1, 0);
			for (int j : A.ci) cscStart[j + 1]++;
			for (long j = 0; j < n; j++) cscStart[j+1] += cscStart[j];
			std::vector<long> next(cscStart.begin(), cscStart.end() - 1);
			cscRow.resize(A.ci.size()); cscOf.resize(A.ci.size()); cscVal.resize(A.ci.size());
			for (long i = 0; i < n; i++) for (long k = A.rp[i]; k < A.rp[i+1]; k++) {
				long q = next[A.ci[k]]++;
				cscRow[q] = (int)i; cscOf[q] = k;
			}
		} else {
			ilu.Symbolic(A, blockSize, 2);
		}
	}
};

} // namespace semisim
