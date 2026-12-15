//
//  plugins/semisim/strips.h
//
//  A parallel direct solver for the Newton systems: exact LU, factored in
//  vertical strips on separate threads.
//
//  The unknowns are numbered down grid columns, m per column (unknown i lies in
//  column i / m), and couple only within a column and between neighboring
//  columns, so the matrix is block tridiagonal.  A few columns are chosen as
//  separators; they split the grid into strips that are coupled only through
//  them.  Ordering each strip's unknowns first and the separators last,
//
//      [ A_k   B_k ] [x_k]   [b_k]        A_k: strip k (banded)
//      [ C_k   D   ] [x_s] = [g  ]        D:   separator-separator terms
//
//  each strip is eliminated independently (one thread per strip): band LU of
//  A_k with partial pivoting, carrying its border columns B_k and rows C_k
//  along, which leaves its contribution -C_k A_k^-1 B_k to the Schur complement
//  on the separators.  The separator system S = D - sum C_k A_k^-1 B_k is block
//  tridiagonal and small; it is solved serially, then each strip back-
//  substitutes in parallel.
//
//  Cost: a strip with one separator, eliminated toward it, does no more work
//  than plain band LU, since its border couples only to the last block it
//  eliminates.  A middle strip has separators on both sides, and the far one's
//  coupling fills in all along the strip (an "arrow"), roughly tripling its
//  work per column.  So the first strip is eliminated left to right, the last
//  right to left, and middle strips are made narrower by middleWeight.
//

#pragma once
#include "band.h"
#include <chrono>
#ifdef __APPLE__
#include <pthread.h>
#include <sys/qos.h>
#endif
#include <thread>
#include <vector>

namespace semisim {

template <typename T>
class StripSolver {
public:
	// Nx grid columns of m unknowns each, split into (at most) nStrips strips;
	// a middle strip's work per column is taken to be middleWeight times an end
	// strip's.  Strips are at least two columns wide, so small grids get fewer.
	void Setup(int Nx_, int m_, int nStrips, double middleWeight = 4) {
		Nx = Nx_; m = m_;
		int P = std::max(1, nStrips);
		std::vector<double> widths;
		while (true) {
			widths.clear();
			if (P == 1) { widths.push_back(Nx); break; }
			double b = (double)(Nx - (P - 1)) / (P - 2 + 2 * middleWeight);
			if (b >= 2) {
				widths.push_back(middleWeight * b);
				for (int k = 0; k < P - 2; k++) widths.push_back(b);
				widths.push_back(middleWeight * b);
				break;
			}
			P--;
		}
		strips.assign(P, Strip());
		sepCol.clear();
		colStrip.assign(Nx, -1);
		colSep.assign(Nx, -1);
		double pos = 0;
		int start = 0;
		for (int k = 0; k < P; k++) {
			pos += widths[k];
			int end = (k == P - 1) ? Nx : (int)std::lround(pos);
			if (end <= start) end = start + 1;
			Strip& s = strips[k];
			s.g0 = start; s.g1 = end;
			s.sep[0] = k > 0 ? k - 1 : -1;
			s.sep[1] = k < P - 1 ? k : -1;
			s.reversed = (P > 1 && k == P - 1);
			s.off[0] = s.sep[0] >= 0 ? 0 : -1;
			s.off[1] = s.sep[1] >= 0 ? (s.sep[0] >= 0 ? m : 0) : -1;
			s.W = m * ((s.sep[0] >= 0) + (s.sep[1] >= 0));
			s.n = (long)(end - start) * m;
			s.lu.Resize(s.n, m + 2, m + 2);
			s.B.assign((size_t)(s.n * s.W), T(0));
			s.Ct.assign((size_t)(s.n * s.W), T(0));
			s.Z.assign((size_t)(s.W * s.W), T(0));
			for (int g = start; g < end; g++) colStrip[g] = k;
			if (k < P - 1) {
				colSep[end] = (int)sepCol.size();
				sepCol.push_back(end);
				pos += 1;
				start = end + 1;
			}
		}
		long ns = (long)sepCol.size() * m;
		if (ns > 0) red.Resize(ns, 2*m, 2*m);
	}

	int StripCount() const { return (int)strips.size(); }
	bool threaded = true;

	// Diagnostics from the last Factor: seconds per strip, and for the
	// separator system; and each strip's width in grid columns.
	std::vector<double> stripSeconds;
	double separatorSeconds = 0;
	std::vector<int> StripWidths() const {
		std::vector<int> w;
		for (const Strip& s : strips) w.push_back(s.g1 - s.g0);
		return w;
	}

	void Clear() {
		Parallel([this](int k) {
			Strip& s = strips[k];
			s.lu.Clear();
			std::fill(s.B.begin(), s.B.end(), T(0));
			std::fill(s.Ct.begin(), s.Ct.end(), T(0));
			std::fill(s.Z.begin(), s.Z.end(), T(0));
		});
		if (!sepCol.empty()) red.Clear();
	}

	// A(i, j) += v, in global numbering.
	inline void Add(long i, long j, T v) {
		int gi = (int)(i / m), gj = (int)(j / m);
		int si = colStrip[gi], sj = colStrip[gj];
		if (si >= 0 && sj >= 0) {
			Strip& s = strips[si];
			s.lu.Add(Local(s, i), Local(s, j), v);
		} else if (si >= 0) {
			Strip& s = strips[si];
			s.B[Local(s, i) * s.W + s.off[SideOf(s, colSep[gj])] + j % m] += v;
		} else if (sj >= 0) {
			Strip& s = strips[sj];
			s.Ct[Local(s, j) * s.W + s.off[SideOf(s, colSep[gi])] + i % m] += v;
		} else {
			red.Add((long)colSep[gi] * m + i % m, (long)colSep[gj] * m + j % m, v);
		}
	}

	// Factor.  Returns -1 on success, else (roughly) where a zero pivot was met.
	long Factor() {
		stripSeconds.assign(strips.size(), 0);
		Parallel([this](int k) {
			double t0 = Clock();
			strips[k].bad = FactorStrip(strips[k]);
			stripSeconds[k] = Clock() - t0;
		});
		for (const Strip& s : strips) if (s.bad >= 0) return s.bad;
		separatorSeconds = 0;
		if (sepCol.empty()) return -1;
		double t0 = Clock();
		for (const Strip& s : strips) {
			for (int a = 0; a < 2; a++) {
				if (s.off[a] < 0) continue;
				for (int b = 0; b < 2; b++) {
					if (s.off[b] < 0) continue;
					for (int r = 0; r < m; r++) {
						const T* z = &s.Z[(size_t)(s.off[a] + r) * s.W + s.off[b]];
						for (int c = 0; c < m; c++) {
							if (z[c] != 0) red.Add((long)s.sep[a] * m + r, (long)s.sep[b] * m + c, z[c]);
						}
					}
				}
			}
		}
		long bad = red.Factor();
		separatorSeconds = Clock() - t0;
		return bad >= 0 ? bad : -1;
	}

	// Solve in place for each right-hand side (each of length Nx*m).
	void Solve(const std::vector<T*>& rhs) {
		const size_t nr = rhs.size();
		// 1. per strip: forward substitution, and its contribution to the
		//    separators' right-hand side
		Parallel([&](int k) {
			Strip& s = strips[k];
			s.y.assign(nr * s.n, T(0));
			s.h.assign(nr * s.W, T(0));
			for (size_t q = 0; q < nr; q++) {
				T* y = &s.y[q * s.n];
				for (long l = 0; l < s.n; l++) y[l] = rhs[q][Global(s, l)];
				s.lu.Forward(y);
				if (s.W == 0) continue;
				T* h = &s.h[q * s.W];
				for (long j = 0; j < s.n; j++) {
					T yj = y[j];
					if (yj == 0) continue;
					const T* cj = &s.Ct[j * s.W];
					for (int r = 0; r < s.W; r++) h[r] += cj[r] * yj;
				}
			}
		});
		// 2. the separator system
		if (!sepCol.empty()) {
			std::vector<T> rs(red.n);
			for (size_t q = 0; q < nr; q++) {
				for (size_t sp = 0; sp < sepCol.size(); sp++) {
					for (int r = 0; r < m; r++) rs[sp * m + r] = rhs[q][(long)sepCol[sp] * m + r];
				}
				for (const Strip& s : strips) {
					for (int a = 0; a < 2; a++) {
						if (s.off[a] < 0) continue;
						for (int r = 0; r < m; r++) rs[(long)s.sep[a] * m + r] -= s.h[q * s.W + s.off[a] + r];
					}
				}
				red.Solve(rs.data());
				for (size_t sp = 0; sp < sepCol.size(); sp++) {
					for (int r = 0; r < m; r++) rhs[q][(long)sepCol[sp] * m + r] = rs[sp * m + r];
				}
			}
		}
		// 3. per strip: back substitution
		Parallel([&](int k) {
			Strip& s = strips[k];
			std::vector<T> xs(s.W);
			for (size_t q = 0; q < nr; q++) {
				T* y = &s.y[q * s.n];
				if (s.W > 0) {
					for (int a = 0; a < 2; a++) {
						if (s.off[a] < 0) continue;
						for (int r = 0; r < m; r++) xs[s.off[a] + r] = rhs[q][(long)sepCol[s.sep[a]] * m + r];
					}
					for (long l = 0; l < s.n; l++) {
						const T* bl = &s.B[l * s.W];
						T acc = 0;
						for (int c = 0; c < s.W; c++) acc += bl[c] * xs[c];
						y[l] -= acc;
					}
				}
				s.lu.Backward(y);
				for (long l = 0; l < s.n; l++) rhs[q][Global(s, l)] = y[l];
			}
		});
	}

private:
	struct Strip {
		int g0 = 0, g1 = 0;            // grid columns [g0, g1)
		int sep[2] = {-1, -1};         // separator on the left and right (-1: none)
		int off[2] = {-1, -1};         // where each side's columns start in the border
		bool reversed = false;         // numbered (and eliminated) right to left
		long n = 0;                    // unknowns
		int W = 0;                     // border width: m per separator
		BandLU<T> lu;
		std::vector<T> B;              // border columns, n x W (row l at l*W)
		std::vector<T> Ct;             // border rows, stored by column: n x W
		std::vector<T> Z;              // Schur contribution, W x W
		std::vector<T> y, h;           // solve work space
		long bad = -1;
	};

	int Nx = 0, m = 0;
	std::vector<Strip> strips;
	std::vector<int> sepCol;           // grid column of each separator
	std::vector<int> colStrip, colSep; // per grid column: its strip, or its separator
	BandLU<T> red;                     // the separator system

	inline long Local(const Strip& s, long i) const {
		int g = (int)(i / m);
		long lb = s.reversed ? (s.g1 - 1 - g) : (g - s.g0);
		return lb * m + i % m;
	}
	inline long Global(const Strip& s, long l) const {
		long lb = l / m;
		long g = s.reversed ? (s.g1 - 1 - lb) : (s.g0 + lb);
		return g * m + l % m;
	}
	static double Clock() {
		return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
	}
	static inline int SideOf(const Strip& s, int sep) { return sep == s.sep[0] ? 0 : 1; }

	// Band LU of the strip with partial pivoting among its own rows, carrying
	// the border along: B becomes L^-1 P B, Ct holds the multipliers C U^-1,
	// and Z accumulates -C A^-1 B.
	long FactorStrip(Strip& s) {
		BandLU<T>& A = s.lu;
		const long n = s.n;
		const int W = s.W;
		T* B = s.B.data();
		T* Ct = s.Ct.data();
		T* Z = s.Z.data();
		// A separator beside the first block eliminated couples in from the
		// start.  One beside the last block touches only that block's rows and
		// columns (row interchanges move its entries up by at most kl), so
		// before then the border needs no work at all.
		const int nearSide = s.reversed ? 1 : 0;
		const long borderStart = s.off[nearSide] >= 0 ? 0 : std::max(0L, n - m - A.kl - 1);
		long ju = 0;
		for (long j = 0; j < n; j++) {
			long jp = A.Pivot(j, ju);
			if (jp < 0) return j;
			if (j < borderStart) {
				A.Eliminate(j, ju);
				continue;
			}
			if (jp > 0 && W > 0) std::swap_ranges(B + j*W, B + j*W + W, B + (j + jp)*W);
			A.Eliminate(j, ju);
			if (W == 0) continue;
			const long km = std::min(A.kl, n - 1 - j);
			// the nonzero part of row j of the border columns
			T* bj = B + j*W;
			int c0 = W, c1 = 0;
			for (int c = 0; c < W; c++) {
				if (bj[c] != 0) { if (c < c0) c0 = c; c1 = c + 1; }
			}
			if (c0 < c1) {
				for (long t = 1; t <= km; t++) {
					T lt = A.Lower(j, t);
					if (lt == 0) continue;
					T* bt = B + (j + t)*W;
					for (int c = c0; c < c1; c++) bt[c] -= lt * bj[c];
				}
			}
			// border rows with an entry in column j: eliminate it with row j
			T* cj = Ct + j*W;
			int r0 = W, r1 = 0;
			for (int r = 0; r < W; r++) {
				if (cj[r] != 0) { if (r < r0) r0 = r; r1 = r + 1; }
			}
			if (r0 >= r1) continue;
			const T inv = T(1) / A.Upper(j, 0);
			for (int r = r0; r < r1; r++) cj[r] *= inv;
			const long nu = ju - j;
			for (long c = 1; c <= nu; c++) {
				T uc = A.Upper(j, c);
				if (uc == 0) continue;
				T* cc = Ct + (j + c)*W;
				for (int r = r0; r < r1; r++) cc[r] -= cj[r] * uc;
			}
			if (c0 < c1) {
				for (int r = r0; r < r1; r++) {
					T mr = cj[r];
					if (mr == 0) continue;
					T* zr = Z + (size_t)r*W;
					for (int c = c0; c < c1; c++) zr[c] -= mr * bj[c];
				}
			}
		}
		return -1;
	}

	template <typename F>
	void Parallel(F f) {
		const int P = (int)strips.size();
#ifdef __EMSCRIPTEN__
		for (int k = 0; k < P; k++) f(k);
#else
		if (!threaded || P == 1) {
			for (int k = 0; k < P; k++) f(k);
			return;
		}
		std::vector<std::thread> pool;
		for (int k = 1; k < P; k++) {
			pool.emplace_back([&f, k] {
#ifdef __APPLE__
				// ask for a performance core, as the calling (main) thread has
				pthread_set_qos_class_self_np(QOS_CLASS_USER_INTERACTIVE, 0);
#endif
				f(k);
			});
		}
		f(0);
		for (auto& t : pool) t.join();
#endif
	}
};

} // namespace semisim
