// tests_cmos.ms -- floating nodes and the CMOS inverter (milestone 6).
// Run from this folder:  ../raylib-miniscript tests_cmos.ms   (about 2 minutes)

import "semi2d"
params = semi2d.params

fmt = function(x, places=4)
	if x == 0 then return "0"
	if abs(x) >= 1e5 or abs(x) < 1e-3 then
		e = floor(log(abs(x)))
		return str(round(x / 10^e, places)) + "e" + e
	end if
	return str(round(x, places))
end function

pad = function(s, w=12)
	s = str(s)
	if s.len >= w then return s + " "
	return s + " " * (w - s.len)
end function

row = function(items)
	s = ""
	for it in items
		if it isa number then it = fmt(it)
		s += pad(it)
	end for
	print s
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

t0 = time
VDD = 40

//----------------------------------------------------------------------
print "1. Floating capacitor plate (top | oxide 4 | mid | oxide 4 | bottom)"
d = semi2d.makeCapacitorStack(4, 4)
d.setFloating "mid", 0
d.solveDC {"top": 10}
print "  uncharged mid plate, top at 10 V: mid at " + fmt(d.nodes.mid.v)
check "floating plate sits at the capacitive divider voltage (5)", abs(d.nodes.mid.v - 5) < 1e-9
d.setDriven "mid", 3
d.solveDC {"top": 0}
q = d.nodeCharge("mid")
d.setFloating "mid"
d.solveDC {"top": 10}
print "  mid charged at 3 V (Q = " + fmt(q) + "), floated, top to 10 V: mid at " + fmt(d.nodes.mid.v) + ", Q = " + fmt(d.nodeCharge("mid"))
check "floating plate keeps its charge", abs(d.nodeCharge("mid") - q) < 1e-9
check "and its voltage follows the coupling (3 + 5 = 8)", abs(d.nodes.mid.v - 8) < 1e-9
d = semi2d.makeCapacitorStack(2, 6)
d.setFloating "mid", 0
d.solveDC {"top": 8}
check "unequal gaps divide in proportion (2:6 gives 6)", abs(d.nodes.mid.v - 6) < 1e-9

//----------------------------------------------------------------------
print
print "2. CMOS inverter: structure and equilibrium"
inv = semi2d.makeInverter(12)
print "  grid " + inv.Nx + " x " + inv.Nz + " = " + inv.N + " cells; nodes " + inv.nodes.indexes.join(", ")
check "metal labeling joined the pieces into 4 nodes", inv.nodes.len == 4
inv.solveDC {}
big = 0
for name in inv.nodes.indexes
	if abs(inv.terminalCurrent(name)) > big then big = abs(inv.terminalCurrent(name))
end for
check "zero currents at zero bias (" + fmt(big) + ")", big < 1e-10

//----------------------------------------------------------------------
print
print "3. DC transfer characteristic, VDD = " + VDD + " VT (" + fmt(VDD * 0.02585) + " V)"
inv.solveDC {"vdd": VDD, "in": 0}
row ["Vin", "Vout", "I(vdd)", "KCL", "Newton its"]
vout = {}; idd = {}; worstKcl = 0
for vin in range(0, VDD, 2)
	inv.solveDC {"in": vin}
	vout[vin] = inv.nodes.out.v
	idd[vin] = inv.terminalCurrent("vdd")
	k = 0
	for name in inv.nodes.indexes
		k += inv.terminalCurrent(name)
	end for
	if abs(k) > worstKcl then worstKcl = abs(k)
	row [vin, vout[vin], idd[vin], k, inv.newtonTotal]
end for
check "output high for a low input: " + fmt(vout[0]) + " (> 99% of VDD)", vout[0] > 0.99 * VDD
check "output low for a high input: " + fmt(vout[VDD]) + " (< 1% of VDD)", vout[VDD] < 0.01 * VDD
mono = true
for vin in range(2, VDD, 2)
	if vout[vin] > vout[vin-2] then mono = false
end for
check "output falls monotonically", mono
// switching threshold and gain, refined around the steepest step
steep = 2
for vin in range(2, VDD, 2)
	if vout[vin-2] - vout[vin] > vout[steep-2] - vout[steep] then steep = vin
end for
inv.solveDC {"in": steep - 2}
prev = inv.nodes.out.v; gain = 0; vm = null
for vin in range(steep - 1.75, steep, 0.25)
	inv.solveDC {"in": vin}
	g = (prev - inv.nodes.out.v) / 0.25
	if g > gain then gain = g
	if vm == null and inv.nodes.out.v < VDD/2 then vm = vin - 0.25 * (VDD/2 - inv.nodes.out.v) / (prev - inv.nodes.out.v)
	prev = inv.nodes.out.v
end for
print "  switching threshold Vm = " + fmt(vm) + " VT (VDD/2 = " + VDD/2 + "); peak gain " + fmt(gain)
check "voltage gain above unity in the transition (" + fmt(gain) + ")", gain > 1
check "switching threshold below VDD/2 (the PMOS is weaker: hole mobility)", vm < VDD/2
peak = 0
for vin in idd.indexes
	if idd[vin] > peak then peak = idd[vin]
end for
print "  supply current: " + fmt(idd[0]) + " (input low), " + fmt(idd[VDD]) + " (input high), peak " + fmt(peak)
check "small static current away from the transition (< 1% of peak)", idd[0] < 0.01 * peak and idd[VDD] < 0.01 * peak
lone = semi2d.makeMOSFET("n", 12)
lone.solveDC {"gate": 0, "drain": VDD}
print "  lone NMOS off current at the same bias: " + fmt(lone.terminalCurrent("drain"))
check "static current with input low is the NMOS's subthreshold leakage", abs(idd[0] / lone.terminalCurrent("drain") - 1) < 0.1
check "Kirchhoff's current law at every bias (worst " + fmt(worstKcl) + ")", worstKcl < 1e-9

//----------------------------------------------------------------------
print
print "4. Switching transient: input ramps up over 2 time units, then down"
inv.solveDC {"in": 0}
row ["time", "Vin", "Vout", "I(vdd)", "I(in)", "sum of I"]
results = {}
for edge in ["fall", "rise"]
	if edge == "fall" then
		v0 = 0; v1 = VDD
	else
		v0 = VDD; v1 = 0
	end if
	tStart = inv.time
	dt = 0.25
	cross = null; worst = 0; nSteps = 0
	prevOut = inv.nodes.out.v
	while inv.time - tStart < 2000
		te = inv.time + dt - tStart
		f = te / 2; if f > 1 then f = 1
		inv.setBias "in", v0 + (v1 - v0) * f
		if not inv.step(dt) then break
		nSteps += 1
		out = inv.nodes.out.v
		if cross == null and (out - VDD/2) * (prevOut - VDD/2) <= 0 then
			cross = inv.time - dt * (out - VDD/2) / (out - prevOut) - tStart
		end if
		s = inv.terminalCurrent("vdd") + inv.terminalCurrent("gnd") + inv.terminalCurrent("in") + inv.terminalCurrent("out")
		scale = abs(inv.terminalCurrent("vdd")) + abs(inv.terminalCurrent("gnd")) + abs(inv.terminalCurrent("in"))
		if abs(s) / scale > worst then worst = abs(s) / scale
		if nSteps % 4 == 0 then row [inv.time, inv.nodes["in"].v, out, inv.terminalCurrent("vdd"), inv.terminalCurrent("in"), s]
		if te > 2 then
			if abs(out - prevOut) < 1e-4 then break
			if dt < 20 then dt *= 1.25
		end if
		prevOut = out
	end while
	results[edge] = {"cross": cross, "final": inv.nodes.out.v, "worst": worst}
	print "  " + edge + ": output crossed VDD/2 at t = " + fmt(cross) + " after the input started; settled at " + fmt(inv.nodes.out.v)
	print
end for
check "output falls to the low rail", results.fall.final < 0.01 * VDD
check "output rises back to the high rail", results.rise.final > 0.99 * VDD
check "rise is slower than fall (weaker PMOS)", results.rise.cross > results.fall.cross
w = results.fall.worst; if results.rise.worst > w then w = results.rise.worst
check "terminal currents sum to zero throughout (worst " + fmt(w) + ")", w < 1e-6

print
if failures then print failures + " FAILED" else print "All passed."
print "Total time: " + round(time - t0, 1) + " s"
