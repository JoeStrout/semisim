// tests_native.ms -- the C++ reference engine against the script engine.
// Builds each device twice, once per engine, runs the same experiments, and
// compares every terminal current, node voltage and field value.  The native
// engine runs with float64 linear solves, then again with float32 (its
// default); both should match the script to rounding error, since Newton's
// residuals are float64 either way.  Last, the native engine checks itself
// across strip counts (see ../plugins/semisim/strips.h).
// Run from this folder:  ../raylib-miniscript tests_native.ms   (about 40 s)

import "semi2d"

fmt = function(x, places=3)
	if x == 0 then return "0"
	if abs(x) >= 1e5 or abs(x) < 1e-3 then
		e = floor(log(abs(x)))
		return str(round(x / 10^e, places)) + "e" + e
	end if
	return str(round(x, places))
end function

failures = 0
check = function(label, ok)
	if ok then
		print "  PASS  " + label
	else
		print "  FAIL  " + label
		outer.failures += 1
	end if
end function

// Largest difference between two devices' states: potentials absolutely (VT),
// densities relative to their size, currents relative to the device's largest
// terminal current (at least 1e-6, so equilibrium noise compares absolutely).
compare = function(a, b)
	worst = {"phi": 0, "n": 0, "p": 0, "I": 0, "V": 0}
	for c in range(0, a.N - 1)
		e = abs(a.phi[c] - b.phi[c])
		if e > worst.phi then worst.phi = e
		if not a.si[c] then continue
		e = abs(a.n[c] - b.n[c]) / (abs(a.n[c]) + 1e-20)
		if e > worst.n then worst.n = e
		e = abs(a.p[c] - b.p[c]) / (abs(a.p[c]) + 1e-20)
		if e > worst.p then worst.p = e
	end for
	scale = 1e-6
	for name in a.nodes.indexes
		if abs(a.terminalCurrent(name)) > scale then scale = abs(a.terminalCurrent(name))
	end for
	for name in a.nodes.indexes
		ia = a.terminalCurrent(name); ib = b.terminalCurrent(name)
		e = abs(ia - ib) / scale        // relative to the largest terminal current
		if e > worst.I then worst.I = e
		e = abs(a.nodes[name].v - b.nodes[name].v)
		if e > worst.V then worst.V = e
	end for
	return worst
end function

summary = function(w)
	return "phi " + fmt(w.phi) + ", n " + fmt(w.n) + ", p " + fmt(w.p) + ", I " + fmt(w.I) + ", V " + fmt(w.V)
end function

// Fields and voltages to 1e-9; currents (differences of large fluxes, so
// noisier) to 1e-6 of the largest terminal current.
agree = function(w)
	return w.phi < 1e-9 and w.n < 1e-9 and w.p < 1e-9 and w.I < 1e-6 and w.V < 1e-9
end function

// Build one device per engine with the given builder function.
pair = function(builder)
	result = {}
	for eng in ["script", "native"]
		semi2d.engine = eng
		t0 = time
		result[eng] = builder
		result[eng + "Build"] = time - t0
	end for
	semi2d.engine = "native"
	return result
end function

// Run f on each device of a pair, timing each.
both = function(pr, f)
	t = {}
	for eng in ["script", "native"]
		t0 = time
		f pr[eng]
		t[eng] = time - t0
	end for
	return t
end function

speed = function(t)
	return "script " + round(t.script, 2) + " s, native " + round(t.native, 3) + " s (" + round(t.script / t.native) + "x)"
end function

t0 = time
if semi2d.engine != "native" then
	print "The semisim plugin in this build has no native engine."
	exit
end if

for single in [0, 1]
	semi2d.nativeSingle = single
	print
	if single then print "=== native engine with float32 linear solves ===" else print "=== native engine with float64 linear solves ==="
	//----------------------------------------------------------------------
	print "1. Resistor"
	pr = pair(function; return semi2d.makeResistor(20, 6, 1); end function)
	check "equilibrium agrees: " + summary(compare(pr.script, pr.native)), agree(compare(pr.script, pr.native))
	t = both(pr, function(d); d.solveDC {"left": 2}; end function)
	check "biased agrees: " + summary(compare(pr.script, pr.native)), agree(compare(pr.script, pr.native))
	print "  " + speed(t)

	//----------------------------------------------------------------------
	print
	print "2. NMOS, L = 16"
	pr = pair(function; return semi2d.makeMOSFET("n", 16); end function)
	print "  build: script " + round(pr.scriptBuild, 2) + " s, native " + round(pr.nativeBuild, 3) + " s"
	check "equilibrium agrees: " + summary(compare(pr.script, pr.native)), agree(compare(pr.script, pr.native))
	for bias in [{"gate": 4, "drain": 2}, {"gate": 20, "drain": 2}, {"gate": 20, "drain": 30}]
		t = both(pr, function(d); d.solveDC bias; end function)
		check "Vg " + bias.gate + ", Vd " + bias.drain + ": " + summary(compare(pr.script, pr.native)), agree(compare(pr.script, pr.native))
		print "  " + speed(t) + "; Newton iterations " + pr.script.newtonTotal + " / " + pr.native.newtonTotal
	end for
	print "  transient: gate 20 -> 0 over 4 steps"
	t = both(pr, function(d)
		for k in range(1, 4)
			d.setBias "gate", 20 - 5 * k
			d.step 0.5
		end for
	end function)
	check "after the steps: " + summary(compare(pr.script, pr.native)), agree(compare(pr.script, pr.native))
	check "time agrees", pr.script.time == pr.native.time
	print "  " + speed(t)

	//----------------------------------------------------------------------
	print
	print "3. Floating plate"
	pr = pair(function; return semi2d.makeCapacitorStack(2, 6); end function)
	both pr, function(d)
		d.setFloating "mid", 0
		d.solveDC {"top": 8}
	end function
	check "uncharged plate: " + summary(compare(pr.script, pr.native)), agree(compare(pr.script, pr.native))
	both pr, function(d)
		d.setDriven "mid", 3
		d.solveDC {"top": 0}
		d.setFloating "mid"
		d.solveDC {"top": 10}
	end function
	check "charged plate: " + summary(compare(pr.script, pr.native)), agree(compare(pr.script, pr.native))

	//----------------------------------------------------------------------
	print
	print "4. CMOS inverter (floating output)"
	pr = pair(function; return semi2d.makeInverter(12); end function)
	print "  build: script " + round(pr.scriptBuild, 2) + " s, native " + round(pr.nativeBuild, 3) + " s"
	t = both(pr, function(d); d.solveDC {"vdd": 40, "in": 0}; end function)
	check "VDD on: " + summary(compare(pr.script, pr.native)), agree(compare(pr.script, pr.native))
	print "  " + speed(t)
	t = both(pr, function(d); d.solveDC {"in": 12}; end function)
	check "input at the switching threshold: " + summary(compare(pr.script, pr.native)), agree(compare(pr.script, pr.native))
	print "  " + speed(t) + "; out = " + fmt(pr.native.nodes.out.v, 6)
	t = both(pr, function(d)
		for k in range(1, 4)
			d.setBias "in", 12 + 4 * k
			d.step 1
		end for
	end function)
	check "switching transient: " + summary(compare(pr.script, pr.native)), agree(compare(pr.script, pr.native))
	print "  " + speed(t)
end for
//----------------------------------------------------------------------
print
print "=== strip counts (native engine, float64) ==="
print "The inverter, solved with its Newton systems factored in 1 to 6 strips"
semi2d.nativeSingle = 0
ref = null
for threads in [1, 2, 3, 4, 6]
	d = semi2d.makeInverter(12)
	semisim.setThreads d.handle, threads
	tStart = time
	d.solveDC {"vdd": 40, "in": 12}
	d.setBias "in", 20
	d.step 1
	t = time - tStart
	strips = semisim.status(d.handle).strips
	if ref == null then
		ref = d
		print "  1 strip: " + round(t, 2) + " s"
		continue
	end if
	w = compare(ref, d)
	check strips + " strips (" + round(t, 2) + " s): " + summary(w), agree(w) and strips == threads
end for
semi2d.nativeSingle = 1

print
if failures then print failures + " FAILED" else print "All passed."
print "Total time: " + round(time - t0, 1) + " s"
