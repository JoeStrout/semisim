// Tests for the semisim plugin.
// Run from the project folder:  build/mac-arm64/raylib-miniscript plugins/semisim/test.ms

failures = 0
check = function(label, ok)
	if ok then
		print "  PASS  " + label
	else
		print "  FAIL  " + label
		outer.failures += 1
	end if
end function

// A random banded system as triplets.  With zeroDiag, the diagonal is zero,
// so the solve must pivot.  With dups, every entry is split in two triplets.
randomBanded = function(n, kl, ku, zeroDiag=false, dups=false)
	sys = {"rows": [], "cols": [], "vals": [], "rhs": [], "n": n}
	for i in range(0, n-1)
		for j in range(i - kl, i + ku)
			if j < 0 or j >= n then continue
			v = rnd - 0.5
			if i == j then
				if zeroDiag then continue
				v += kl + ku + 1    // diagonally dominant otherwise
			end if
			if dups then
				sys.rows.push i; sys.cols.push j; sys.vals.push v/2
				v /= 2
			end if
			sys.rows.push i; sys.cols.push j; sys.vals.push v
		end for
		sys.rhs.push rnd - 0.5
	end for
	return sys
end function

denseSolve = function(sys)
	A = Matrix.ofSize(sys.n, sys.n)
	for k in sys.rows.indexes
		i = sys.rows[k]; j = sys.cols[k]
		A.setElem i, j, A.getElem(i, j) + sys.vals[k]
	end for
	b = Matrix.ofSize(sys.n, 1)
	b.setColumn 0, sys.rhs
	return A.solve(b).getColumn(0)
end function

maxDiff = function(a, b)
	d = 0
	for i in a.indexes
		if abs(a[i] - b[i]) > d then d = abs(a[i] - b[i])
	end for
	return d
end function

// residual |A x - rhs|, max norm
residual = function(sys, x)
	r = sys.rhs[:]
	for k in sys.rows.indexes
		r[sys.rows[k]] -= sys.vals[k] * x[sys.cols[k]]
	end for
	m = 0
	for v in r
		if abs(v) > m then m = abs(v)
	end for
	return m
end function

print "bandSolve against Matrix.solve"
rnd 42
cases = [[60, 2, 3, false, false], [60, 3, 1, true, false], [80, 5, 5, true, true], [50, 0, 4, false, false], [50, 4, 0, false, false]]
for c in cases
	sys = randomBanded(c[0], c[1], c[2], c[3], c[4])
	x = semisim.bandSolve(sys.rows, sys.cols, sys.vals, sys.rhs)
	ref = denseSolve(sys)
	label = "n=" + c[0] + " kl=" + c[1] + " ku=" + c[2]
	if c[3] then label += " zero diagonal"
	if c[4] then label += " duplicates"
	// Compare residuals: on a badly conditioned system two correct solvers can
	// differ by (condition number) * 1e-16; bandSolve must be no less accurate
	// than dense LU (Matrix.solve).
	rx = residual(sys, x); rr = residual(sys, ref)
	check label + " (residual " + rx + ", Matrix.solve " + rr + ", diff " + maxDiff(x, ref) + ")", rx <= 10 * rr + 1e-13
end for

print "several right-hand sides"
sys = randomBanded(40, 3, 2, true, false)
rhs2 = []
for i in range(0, 39)
	rhs2.push rnd - 0.5
end for
both = semisim.bandSolve(sys.rows, sys.cols, sys.vals, [sys.rhs, rhs2])
one = semisim.bandSolve(sys.rows, sys.cols, sys.vals, sys.rhs)
sys2 = {"rows": sys.rows, "cols": sys.cols, "vals": sys.vals, "rhs": rhs2, "n": 40}
two = semisim.bandSolve(sys.rows, sys.cols, sys.vals, rhs2)
check "returns one solution per right-hand side", both.len == 2 and both[0].len == 40
check "each matches a separate solve", maxDiff(both[0], one) == 0 and maxDiff(both[1], two) == 0
e = semisim.bandSolve(sys.rows, sys.cols, sys.vals, [sys.rhs, [1, 2]])
check "unequal right-hand sides give an error", e isa error

print "errors"
e = semisim.bandSolve([0, 1], [0, 1], [1, 0], [1, 1])
check "singular matrix gives an error", e isa error
e = semisim.bandSolve([0, 5], [0, 1], [1, 1], [1, 1])
check "out-of-range index gives an error", e isa error
e = semisim.bandSolve([0], [0, 1], [1, 1], [1, 1])
check "mismatched lengths give an error", e isa error
check "empty system gives an empty list", semisim.bandSolve([], [], [], []) == []

print "2D-sized system: 5400 unknowns, half-bandwidth 95, ~10 entries per row"
n = 5400; bw = 95
sys = {"rows": [], "cols": [], "vals": [], "rhs": [], "n": n}
for i in range(0, n-1)
	for off in [-bw, -bw+1, -bw+2, -3, -2, -1, 0, 1, 2, 3, bw-2, bw-1, bw]
		j = i + off
		if j < 0 or j >= n then continue
		v = rnd - 0.5
		if off == 0 then v += 8
		sys.rows.push i; sys.cols.push j; sys.vals.push v
	end for
	sys.rhs.push rnd - 0.5
end for
t0 = time
x64 = semisim.bandSolve(sys.rows, sys.cols, sys.vals, sys.rhs)
t64 = time - t0
t0 = time
x32 = semisim.bandSolve(sys.rows, sys.cols, sys.vals, sys.rhs, 1)
t32 = time - t0
print "  float64: " + round(t64*1000) + " ms, residual " + residual(sys, x64)
print "  float32: " + round(t32*1000) + " ms, residual " + residual(sys, x32) + ", max difference from float64 " + maxDiff(x32, x64)
check "float64 residual tiny", residual(sys, x64) < 1e-10
check "float32 agrees to single precision", maxDiff(x32, x64) < 1e-4

print
if failures then print failures + " FAILED" else print "All passed."
