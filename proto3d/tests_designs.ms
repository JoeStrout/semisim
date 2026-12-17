// tests_designs.ms -- drive the designs in designs/ and check that each
// behaves as its kind of component should.
// Run from this folder:  ../raylib-miniscript tests_designs.ms [name ...]
// (all of them by default; --list prints the names, --fine uses the default
// mesh, which is more accurate and much slower).
//
// Each design is loaded from its file and meshed over its whole volume on a
// column mesh (coarse by default; far from the features, columns grow to 64
// LD), and solved: devices by DC
// operating points, gates by their truth tables (DC), and latches,
// flip-flops and the ring oscillator by transients.  Voltages are in VT,
// with VDD = 40 VT.

import "designfile"
import "design3d"

VDD = 40
// Not cropped: a boundary near the features changes the physics (an NMOS
// carries 50% more current with 2 LD of body beyond its channel edges than
// with the whole volume, and a crop hides leakage into the substrate).  Far
// from the features, meshColumns' defaults make the columns coarse.
coarse = {"hEdgeX": 1, "hSurf": 0.5, "hJunc": 2, "hmaxOx": 3, "hmaxZ": 6}
meshOpts = coarse

failures = 0
check = function(label, ok)
	if ok then
		print "  PASS  " + label
	else
		print "  FAIL  " + label
		outer.failures += 1
	end if
end function

fmt = function(x, digits=3)
	if x == 0 then return "0"
	if abs(x) < 1e-3 or abs(x) >= 1e6 then
		e = floor(log(abs(x), 10))
		return str(round(x / 10^e, 2)) + "e" + e
	end if
	return str(round(x, digits))
end function

// Load and mesh a design; every node not in driven floats.
openDesign = function(name, driven)
	df = designfile.load(file.child(file.child(file.curdir, "designs"), name + ".design"))
	if df == null then
		print "  " + designfile.lastError
		return null
	end if
	d3 = df.toDesign3
	if d3 == null then
		print "  " + designfile.lastError
		return null
	end if
	dev = d3.meshColumns(meshOpts)
	semisim.setSolver dev.handle, {"tol": 1e-6, "reuse": 0.5}
	for nm in dev.nodes.indexes
		if driven.indexOf(nm) == null then dev.setFloating nm
	end for
	print "  " + dev.N + " cells"
	return dev
end function

current = function(dev, name)
	return dev.terminalCurrent(name)
end function

tests = {}
order = []
add = function(name, f)
	tests[name] = @f
	order.push name
end function

//----------------------------------------------------------------------
// Transistors

add "nmos", function
	d = openDesign("nmos", ["source", "gate", "drain", "body"])
	d.solveDC {"drain": 20, "gate": 0}
	off = abs(current(d, "drain"))
	d.solveDC {"gate": 24}
	on = abs(current(d, "drain"))
	// the prototype's threshold is low (a few VT): about 1e3 at Vg = 0, 1e5 at -8
	check "on at Vg = 24 (" + fmt(on) + "), off at Vg = 0 (" + fmt(off) + "): ratio " + fmt(on / off), on / off > 300
end function

add "pmos", function
	d = openDesign("pmos", ["source", "gate", "drain", "body", "sub"])
	d.solveDC {"source": VDD, "body": VDD, "gate": VDD, "drain": 20}
	off = abs(current(d, "drain"))
	d.solveDC {"gate": VDD - 24}
	on = abs(current(d, "drain"))
	check "on at Vgs = -24 (" + fmt(on) + "), off at Vgs = 0 (" + fmt(off) + "): ratio " + fmt(on / off), on / off > 300
end function

// Forward active: base-emitter forward biased by vbe, collector reverse.
bjt = function(kind)
	d = openDesign(kind, ["emitter", "base", "collector"])
	s = 1; v0 = 0
	if kind == "pnp" then
		s = -1; v0 = VDD
	end if
	d.solveDC {"emitter": v0, "base": v0, "collector": v0 + s * 30}
	for vbe in [16, 20]
		d.solveDC {"base": v0 + s * vbe}
		ib = current(d, "base"); ic = current(d, "collector")
		print "    Vbe " + vbe + ": Ib " + fmt(ib) + ", Ic " + fmt(ic) + ", gain " + fmt(ic / ib)
	end for
	check "current gain Ic / Ib = " + fmt(ic / ib) + " > 5", ic / ib > 5
end function
add "npn", function; bjt "npn"; end function
add "pnp", function; bjt "pnp"; end function

add "njfet", function
	d = openDesign("njfet", ["source", "gate", "drain"])
	d.solveDC {"drain": 10, "gate": 0}
	on = abs(current(d, "drain"))
	d.solveDC {"gate": -30}
	off = abs(current(d, "drain"))
	check "conducts at Vg = 0 (" + fmt(on) + "), pinched off at Vg = -30 (" + fmt(off) + ")", on / off > 100
end function

//----------------------------------------------------------------------
// Resistors, capacitors, diodes

// Linear at small bias.  At larger bias the higher end's junction with the
// grounded substrate is reverse biased, and its depletion narrows the
// resistor (as in a JFET): a lightly doped well resistor shows it most.
resistor = function(name)
	d = openDesign(name, ["a", "b", "body"])
	i = {}
	for v in [0.5, 1, 5, 10]
		d.solveDC {"b": v}
		i[v] = current(d, "b")
	end for
	print "    I(10) / I(5) = " + fmt(i[10] / i[5], 4) + " (depletion narrows the resistor)"
	check "R = " + fmt(1 / i[1]) + "; linear at small bias (I(1) / I(0.5) = " + fmt(i[1] / i[0.5], 4) + ")", i[1] > 0 and abs(i[1] / i[0.5] - 2) < 0.05
end function

add "resistor_nwell", function; resistor "resistor_nwell"; end function
add "resistor_nplus", function; resistor "resistor_nplus"; end function

add "capacitor_mim", function
	d = openDesign("capacitor_mim", ["top", "bottom", "body"])
	d.solveDC {"top": 10}
	c = d.nodeCharge("top") / 10
	ideal = (3.9 / 11.7) * 32 * 32 / 2
	check "C = " + fmt(c) + " (parallel plates " + fmt(ideal) + ", plus fringe)", c > ideal and c < 1.6 * ideal
end function

add "capacitor_mos", function
	d = openDesign("capacitor_mos", ["gate", "body"])
	// N+ poly over P: flatband near -25 VT, threshold near +8 VT
	q = {}
	vs = [-60, -50, -25, 0, 30, 40]
	for v in vs
		d.solveDC {"gate": v}
		q[v] = d.nodeCharge("gate")
	end for
	cox = (3.9 / 11.7) / 0.5 * 24 * 24
	cacc = (q[-50] - q[-60]) / 10
	cinv = (q[40] - q[30]) / 10
	s = []
	for v in vs
		s.push v + ": " + fmt(q[v], 0)
	end for
	print "    Q(V) " + s.join(", ")
	check "accumulation C = " + fmt(cacc) + ", inversion C = " + fmt(cinv) + " (oxide " + fmt(cox) + ")", abs(cacc / cox - 1) < 0.3 and abs(cinv / cox - 1) < 0.3
end function

diode = function(name, forward, reverse)
	d = openDesign(name, forward.indexes)
	d.solveDC forward
	f = abs(current(d, "anode"))
	d.solveDC reverse
	r = abs(current(d, "anode"))
	check "forward " + fmt(f) + ", reverse " + fmt(r) + ": ratio " + fmt(f / r), f / r > 1e4
end function
add "diode_n", function
	diode "diode_n", {"anode": 0, "cathode": -20}, {"anode": 0, "cathode": 20}
end function
add "diode_p", function
	diode "diode_p", {"sub": 0, "anode": 30, "cathode": 10}, {"sub": 0, "anode": 0, "cathode": 30}
end function

//----------------------------------------------------------------------
// Combinational logic: truth tables, DC

truthTable = function(name, inputs, f)
	d = openDesign(name, ["vdd", "gnd"] + inputs)
	d.solveDC {"vdd": VDD}
	ok = true
	rows = []
	for k in range(0, 2 ^ inputs.len - 1)
		bias = {}
		bits = []
		for i in inputs.indexes
			b = floor(k / 2 ^ (inputs.len - 1 - i)) % 2
			bits.push b
			bias[inputs[i]] = b * VDD
		end for
		d.solveDC bias
		y = d.nodes.y.v
		want = f(bits)
		good = abs(y - want * VDD) < 0.2 * VDD
		if not good then ok = false
		rows.push bits.join("") + "->" + fmt(y, 1)
	end for
	check "truth table: " + rows.join(", "), ok
end function
add "inverter", function
	truthTable "inverter", ["a"], function(b); return 1 - b[0]; end function
end function
add "buffer", function
	truthTable "buffer", ["a"], function(b); return b[0]; end function
end function
add "nand2", function
	truthTable "nand2", ["a", "b"], function(b); return 1 - b[0] * b[1]; end function
end function
add "nor2", function
	truthTable "nor2", ["a", "b"], function(b); return (b[0] + b[1] == 0); end function
end function
add "and2", function
	truthTable "and2", ["a", "b"], function(b); return b[0] * b[1]; end function
end function
add "or2", function
	truthTable "or2", ["a", "b"], function(b); return (b[0] + b[1] > 0); end function
end function
add "nand3", function
	truthTable "nand3", ["a", "b", "c"], function(b); return 1 - b[0] * b[1] * b[2]; end function
end function
add "nor3", function
	truthTable "nor3", ["a", "b", "c"], function(b); return (b[0] + b[1] + b[2] == 0); end function
end function
add "xor2", function
	truthTable "xor2", ["a", "b"], function(b); return (b[0] != b[1]); end function
end function

add "tgate", function
	d = openDesign("tgate", ["vdd", "gnd", "a", "en", "enb"])
	d.solveDC {"vdd": VDD, "en": VDD}
	ok = true
	vals = []
	for a in [0, VDD, VDD / 2]
		d.solveDC {"a": a}
		vals.push fmt(d.nodes.y.v, 2)
		if abs(d.nodes.y.v - a) > 1 then ok = false
	end for
	check "on (en = 1): y follows a = 0, 40, 20: " + vals.join(", "), ok
end function

//----------------------------------------------------------------------
// Sequential logic: transients

// Time: an inverter switches in about 100 time units (the ring oscillator's
// period is about 650), and a NOR's output, rising through two PMOS in
// series, takes several hundred; so each phase lasts 1000, in steps of 20.

// Step for duration with input biases held; false if a step fails.
hold = function(d, duration, dt=20)
	t = 0
	while t < duration - 1e-9
		if not d.step(dt) then
			print "    step failed at t = " + d.time
			return false
		end if
		t += dt
	end while
	return true
end function

// Set the inputs (ramped over ramp time units), then hold.
apply = function(d, bias, duration=1000, ramp=20, dt=20)
	start = {}
	for nm in bias.indexes
		start[nm] = d.nodes[nm].v
	end for
	n = ceil(ramp / dt)
	for k in range(1, n)
		for nm in bias.indexes
			d.setBias nm, start[nm] + (bias[nm] - start[nm]) * k / n
		end for
		if not d.step(dt) then return false
	end for
	return hold(d, duration - ramp, dt)
end function

level = function(v)
	if v > 0.8 * VDD then return 1
	if v < 0.2 * VDD then return 0
	return "?"
end function

// Run a sequence of [bias, expected {node: level}] phases.
sequence = function(d, phases)
	ok = true
	notes = []
	for ph in phases
		if not apply(d, ph[0]) then return false
		got = []
		for nm in ph[1].indexes
			l = level(d.nodes[nm].v)
			got.push nm + "=" + l
			if l != ph[1][nm] then ok = false
		end for
		notes.push got.join(" ")
	end for
	print "    " + notes.join(" | ")
	return ok
end function

add "sr_latch", function
	d = openDesign("sr_latch", ["vdd", "gnd", "s", "r"])
	d.solveDC {"vdd": VDD, "s": VDD}
	ok = sequence(d, [
	  [{"s": 0}, {"q": 1, "qb": 0}],
	  [{"r": VDD}, {"q": 0, "qb": 1}],
	  [{"r": 0}, {"q": 0, "qb": 1}]])
	check "set (DC), hold, reset, hold", ok
end function

add "d_latch", function
	d = openDesign("d_latch", ["vdd", "gnd", "d", "en"])
	d.solveDC {"vdd": VDD, "en": VDD, "d": VDD}
	ok = level(d.nodes.q.v) == 1
	ok = sequence(d, [
	  [{"d": 0}, {"q": 0, "qb": 1}],
	  [{"en": 0}, {"q": 0}],
	  [{"d": VDD}, {"q": 0, "qb": 1}],
	  [{"en": VDD}, {"q": 1, "qb": 0}]]) and ok
	check "q = d while en is high (DC, then d falls), holds while it is low", ok
end function

add "d_flipflop", function
	d = openDesign("d_flipflop", ["vdd", "gnd", "d", "clk"])
	d.solveDC {"vdd": VDD, "d": VDD}
	ok = sequence(d, [
	  [{"clk": VDD}, {"q": 1, "qb": 0}],
	  [{"d": 0}, {"q": 1}],
	  [{"clk": 0}, {"q": 1}],
	  [{"clk": VDD}, {"q": 0, "qb": 1}]])
	check "q takes d on the rising edge of clk, and only then", ok
end function

add "ring_oscillator", function
	d = openDesign("ring_oscillator", ["vdd", "gnd"])
	d.solveDC {"vdd": VDD}
	// kick n0 off the metastable point: drive it low briefly
	d.setDriven "n0", 0
	hold d, 20, 10
	d.setFloating "n0"
	crossings = []
	prev = d.nodes.n0.v
	t = 0; dt = 10
	while t < 5000 and crossings.len < 5
		if not d.step(dt) then break
		t += dt
		v = d.nodes.n0.v
		if (prev - VDD / 2) * (v - VDD / 2) < 0 then crossings.push t
		prev = v
	end while
	if crossings.len >= 3 then
		period = crossings[-1] - crossings[-3]
		check "oscillates: n0 crosses VDD/2 " + crossings.len + " times, period about " + fmt(period, 1), true
	else
		check "oscillates (only " + crossings.len + " crossings by t = " + t + ")", false
	end if
end function

//----------------------------------------------------------------------
names = order
args = shellArgs[1:]
if args.indexOf("--list") != null then
	print order.join(" ")
	exit
end if
if args.indexOf("--fine") != null then
	meshOpts = null
	args.remove args.indexOf("--fine")
end if
if args.len > 0 then names = args
t00 = time
for name in names
	if not tests.hasIndex(name) then
		print "no test " + name
		failures += 1
		continue
	end if
	print name
	t0 = time
	f = tests[name]
	f
	print "    (" + round(time - t0, 1) + " s)"
end for
print
print "Total " + round(time - t00) + " s."
if failures == 0 then print "All tests passed." else print failures + " FAILED"
