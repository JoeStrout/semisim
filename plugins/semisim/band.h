//
//  plugins/semisim/band.h
//
//  Banded LU with partial pivoting, as LAPACK's xgbtrf / xgbtrs, in float or
//  double.  A(i,j) is stored at ab[kv + i - j + j*ldab], with kv = kl + ku and
//  ldab = 2*kl + ku + 1; the top kl rows of the band hold fill-in from row
//  interchanges.
//

#pragma once
#include <algorithm>
#include <cmath>
#include <vector>

namespace semisim {

template <typename T>
struct BandLU {
	long n = 0, kl = 0, ku = 0, ldab = 0, kv = 0;
	std::vector<T> ab;
	std::vector<long> ipiv;

	void Resize(long n_, long kl_, long ku_) {
		n = n_; kl = kl_; ku = ku_;
		kv = kl + ku; ldab = 2*kl + ku + 1;
		ab.assign((size_t)(ldab * n), T(0));
		ipiv.assign((size_t)n, 0);
	}

	void Clear() { std::fill(ab.begin(), ab.end(), T(0)); }

	inline void Add(long i, long j, T v) { ab[kv + i - j + j*ldab] += v; }

	// Factor in place.  Returns -1 on success, else the column of a zero pivot.
	long Factor() {
		long ju = 0;
		for (long j = 0; j < n; j++) {
			long jp = Pivot(j, ju);
			if (jp < 0) return j;
			Eliminate(j, ju);
		}
		return -1;
	}

	// The steps of Factor for column j, exposed so that a solver with border
	// rows and columns (StripSolver) can interleave its own work.  Pivot finds
	// and applies the row interchange (returning -1 for a zero pivot) and
	// advances ju, the last column that row j's U part reaches; Eliminate scales
	// the multipliers and updates the band to the right of column j.
	long Pivot(long j, long& ju) {
		long km = std::min(kl, n - 1 - j);
		long jp = 0;
		T best = std::fabs(ab[kv + j*ldab]);
		for (long t = 1; t <= km; t++) {
			T v = std::fabs(ab[kv + t + j*ldab]);
			if (v > best) { best = v; jp = t; }
		}
		ipiv[j] = j + jp;
		if (best == 0) return -1;
		ju = std::max(ju, std::min(j + ku + jp, n - 1));
		if (jp != 0) {
			for (long t = 0; t <= ju - j; t++) {
				std::swap(ab[kv + jp + j*ldab + t*(ldab - 1)], ab[kv + j*ldab + t*(ldab - 1)]);
			}
		}
		return jp;
	}

	void Eliminate(long j, long ju) {
		long km = std::min(kl, n - 1 - j);
		if (km <= 0) return;
		T inv = T(1) / ab[kv + j*ldab];
		for (long t = 1; t <= km; t++) ab[kv + t + j*ldab] *= inv;
		const T* l = &ab[kv + j*ldab];
		for (long c = 1; c <= ju - j; c++) {
			T* dst = &ab[kv - c + (j + c)*ldab];      // dst[t] = A(j+t, j+c)
			T a = dst[0];
			if (a == 0) continue;
			for (long t = 1; t <= km; t++) dst[t] -= l[t] * a;
		}
	}

	// U(j, j+c), the factored row j, for c = 0 .. ju-j.
	inline T Upper(long j, long c) const { return ab[kv - c + (j + c)*ldab]; }
	// L(j+t, j), the multipliers of column j, for t = 1 .. kl.
	inline T Lower(long j, long t) const { return ab[kv + t + j*ldab]; }

	// Solve in place: Forward applies the interchanges and L, Backward U.
	void Forward(T* b) const {
		for (long j = 0; j < n - 1; j++) {
			long lm = std::min(kl, n - 1 - j);
			long l = ipiv[j];
			if (l != j) std::swap(b[l], b[j]);
			T bj = b[j];
			if (bj == 0) continue;
			const T* col = &ab[kv + j*ldab];
			for (long t = 1; t <= lm; t++) b[j + t] -= col[t] * bj;
		}
	}

	void Backward(T* b) const {
		for (long j = n - 1; j >= 0; j--) {
			b[j] /= ab[kv + j*ldab];
			T bj = b[j];
			if (bj == 0) continue;
			long i0 = std::max(0L, j - kv);
			const T* col = &ab[kv + i0 - j + j*ldab];      // col[t] = A(i0 + t, j)
			for (long i = i0; i < j; i++) b[i] -= col[i - i0] * bj;
		}
	}

	void Solve(T* b) const { Forward(b); Backward(b); }
};

} // namespace semisim
