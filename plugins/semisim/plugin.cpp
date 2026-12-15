//
//  plugins/semisim/plugin.cpp
//
//  Native helpers for the semiconductor simulator.  For now, one function:
//
//      x = semisim.bandSolve(rows, cols, vals, rhs, single=0)
//
//  Solves A x = rhs for a sparse banded matrix A given as triplets: A[rows[k],
//  cols[k]] += vals[k] (duplicates are summed, so assembly code can just add
//  contributions).  rhs may also be a list of right-hand sides (lists of equal
//  length); they share one factorization, and x is then a list of solutions.  The band widths are found from the triplets.  Banded LU with
//  partial pivoting, as LAPACK's dgbtrf/dgbtrs.  With single=1 the factorization
//  and solve run in float32, to test whether float32 is adequate; otherwise in
//  float64.  Returns the solution as a list, or an error value.
//

#include "Plugin.h"
#include "macros.h"
#include <vector>
#include <cmath>
#include <algorithm>

using namespace MiniScript;

namespace {

// Banded LU with partial pivoting, in LAPACK band storage: A(i,j) is at
// ab[(kv + i - j) + j*ldab], with kv = kl + ku and ldab = 2*kl + ku + 1 (the top
// kl rows hold fill-in from row interchanges).  Returns -1 on success, or the
// column at which a zero pivot was found.
template <typename T>
long BandFactor(long n, long kl, long ku, std::vector<T>& ab, std::vector<long>& ipiv) {
	const long kv = ku + kl, ldab = 2*kl + ku + 1;
	long ju = 0;
	for (long j = 0; j < n; j++) {
		long km = std::min(kl, n - 1 - j);
		// pivot: largest magnitude in column j, rows j..j+km
		long jp = 0;
		T best = std::fabs(ab[kv + j*ldab]);
		for (long t = 1; t <= km; t++) {
			T v = std::fabs(ab[kv + t + j*ldab]);
			if (v > best) { best = v; jp = t; }
		}
		ipiv[j] = j + jp;
		if (best == 0) return j;
		ju = std::max(ju, std::min(j + ku + jp, n - 1));
		if (jp != 0) {
			// swap rows j and j+jp across columns j..ju (stride ldab-1 walks a row)
			for (long t = 0; t <= ju - j; t++) {
				std::swap(ab[kv + jp + j*ldab + t*(ldab - 1)], ab[kv + j*ldab + t*(ldab - 1)]);
			}
		}
		if (km > 0) {
			T piv = ab[kv + j*ldab];
			for (long t = 1; t <= km; t++) ab[kv + t + j*ldab] /= piv;
			for (long c = 1; c <= ju - j; c++) {
				long col = j + c;
				T a = ab[kv - c + col*ldab];          // A(j, col)
				if (a == 0) continue;
				T* dst = &ab[kv - c + col*ldab];      // A(j+t, col) = dst[t]
				const T* l = &ab[kv + j*ldab];        // L(j+t, j)   = l[t]
				for (long t = 1; t <= km; t++) dst[t] -= l[t] * a;
			}
		}
	}
	return -1;
}

template <typename T>
void BandSolveFactored(long n, long kl, long ku, const std::vector<T>& ab,
                       const std::vector<long>& ipiv, std::vector<T>& b) {
	const long kv = ku + kl, ldab = 2*kl + ku + 1;
	// forward: L (unit lower, with interchanges)
	for (long j = 0; j < n - 1; j++) {
		long lm = std::min(kl, n - 1 - j);
		long l = ipiv[j];
		if (l != j) std::swap(b[l], b[j]);
		T bj = b[j];
		if (bj == 0) continue;
		for (long t = 1; t <= lm; t++) b[j + t] -= ab[kv + t + j*ldab] * bj;
	}
	// backward: U (upper, bandwidth kv)
	for (long j = n - 1; j >= 0; j--) {
		b[j] /= ab[kv + j*ldab];
		T bj = b[j];
		if (bj == 0) continue;
		for (long i = std::max(0L, j - kv); i < j; i++) b[i] -= ab[kv + i - j + j*ldab] * bj;
	}
}

template <typename T>
Value Solve(long n, long kl, long ku, const ValueList& rows, const ValueList& cols,
            const ValueList& vals, const std::vector<ValueList>& rhsList, bool multi) {
	const long kv = ku + kl, ldab = 2*kl + ku + 1;
	std::vector<T> ab((size_t)(ldab * n), 0);
	long m = rows.Count();
	for (long k = 0; k < m; k++) {
		long i = (long)rows[k].DoubleValue(), j = (long)cols[k].DoubleValue();
		ab[kv + i - j + j*ldab] += (T)vals[k].DoubleValue();
	}
	std::vector<long> ipiv((size_t)n);
	long bad = BandFactor<T>(n, kl, ku, ab, ipiv);
	if (bad >= 0) {
		return ErrorTypes::RuntimeError(String("semisim.bandSolve: matrix is singular (zero pivot at row ")
			+ String::Format((int)bad) + ")");
	}
	ValueList all;
	std::vector<T> b((size_t)n);
	for (const ValueList& rhs : rhsList) {
		for (long i = 0; i < n; i++) b[i] = (T)rhs[i].DoubleValue();
		BandSolveFactored<T>(n, kl, ku, ab, ipiv, b);
		ValueList out;
		for (long i = 0; i < n; i++) out.Add(Value((double)b[i]));
		if (!multi) return DynamicList(out);
		all.Add(DynamicList(out));
	}
	return DynamicList(all);
}

bool IsNumberList(Value v) {
	return v.Type() == ValueType::List;
}

void Fill(ValueDict& m) {
	Intrinsic f;

	f = Intrinsic::Create("");
	f.AddParam("rows");
	f.AddParam("cols");
	f.AddParam("vals");
	f.AddParam("rhs");
	f.AddParam("single", Value(0));
	f.set_Code(INTRINSIC_LAMBDA {
		Value vr = context.GetVar("rows"), vc = context.GetVar("cols");
		Value vv = context.GetVar("vals"), vb = context.GetVar("rhs");
		if (!IsNumberList(vr)) return IntrinsicResult(ErrorTypes::TypeError("list", vr));
		if (!IsNumberList(vc)) return IntrinsicResult(ErrorTypes::TypeError("list", vc));
		if (!IsNumberList(vv)) return IntrinsicResult(ErrorTypes::TypeError("list", vv));
		if (!IsNumberList(vb)) return IntrinsicResult(ErrorTypes::TypeError("list", vb));
		ValueList rows = vr.GetList(), cols = vc.GetList(), vals = vv.GetList(), rhs = vb.GetList();
		// one right-hand side, or a list of them
		bool multi = rhs.Count() > 0 && rhs[0].Type() == ValueType::List;
		std::vector<ValueList> rhsList;
		if (multi) {
			for (long k = 0; k < rhs.Count(); k++) {
				if (rhs[k].Type() != ValueType::List) return IntrinsicResult(ErrorTypes::TypeError("list", rhs[k]));
				rhsList.push_back(rhs[k].GetList());
				if (rhsList.back().Count() != rhsList[0].Count()) {
					return IntrinsicResult(ErrorTypes::RuntimeError(
						"semisim.bandSolve: right-hand sides must all be the same length"));
				}
			}
		} else {
			rhsList.push_back(rhs);
		}
		long n = rhsList[0].Count(), nnz = rows.Count();
		if (cols.Count() != nnz || vals.Count() != nnz) {
			return IntrinsicResult(ErrorTypes::RuntimeError(
				"semisim.bandSolve: rows, cols and vals must be the same length"));
		}
		if (n == 0) { ValueList empty; return IntrinsicResult(DynamicList(empty)); }
		// band widths, and index checks
		long kl = 0, ku = 0;
		for (long k = 0; k < nnz; k++) {
			if (rows[k].Type() != ValueType::Number) return IntrinsicResult(ErrorTypes::TypeError("number", rows[k]));
			if (cols[k].Type() != ValueType::Number) return IntrinsicResult(ErrorTypes::TypeError("number", cols[k]));
			long i = (long)rows[k].DoubleValue(), j = (long)cols[k].DoubleValue();
			if (i < 0 || i >= n || j < 0 || j >= n) {
				return IntrinsicResult(ErrorTypes::RuntimeError(
					"semisim.bandSolve: index out of range for a system of size " + String::Format((int)n)));
			}
			kl = std::max(kl, i - j);
			ku = std::max(ku, j - i);
		}
		if ((double)(2*kl + ku + 1) * (double)n > 2e8) {
			return IntrinsicResult(ErrorTypes::RuntimeError(
				"semisim.bandSolve: band too wide for the system size (number the unknowns along the short dimension)"));
		}
		bool single = context.GetVar("single").BoolValue();
		Value result = single ? Solve<float>(n, kl, ku, rows, cols, vals, rhsList, multi)
		                      : Solve<double>(n, kl, ku, rows, cols, vals, rhsList, multi);
		return IntrinsicResult(result);
	});
	m.SetValue("bandSolve", WithNote(f,
		"Solve A x = rhs for a sparse banded A given as triplets (A[rows[k], cols[k]] += vals[k]); "
		"returns x as a list.  rhs may be a list of right-hand sides, which share one factorization; "
		"x is then a list of solutions.  single=1 computes in float32 instead of float64"));
}

bool Init() {
	return PluginAddModule<&Fill>("semisim");
}

} // namespace

MS_PLUGIN(semisim, "0.1", Init, nullptr, nullptr, nullptr)
