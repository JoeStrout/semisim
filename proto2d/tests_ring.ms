// tests_ring.ms -- milestone 7: RC charging, and ring oscillators.
// Run from this folder:  ../raylib-miniscript tests_ring.ms   (about 20 s)

import "semi2d"
import "ring"
params = semi2d.params
fmt = @ring.fmt
VDD = ring.VDD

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

//----------------------------------------------------------------------
print "1. RC: a silicon resistor charging a capacitor"
// Left to right: contact "src" | N-type silicon (doping 1), length 20 |
// plate "cap" | oxide gap 0.5 | plate "gnd".  Every column is 4 LD deep, so
// the capacitor is a parallel plate and the resistor a uniform bar.
len = 20; gap = 0.5; depth = 4
hx = [1] + [0.5] * (len / 0.5) + [1] + [0.125] * (gap / 0.125) + [1]
d = semi2d.Device.make(hx, [1] * depth)
d.paint 0, 1, 0, depth, "metal", 0, "src"
d.paint 1, 1 + len, 0, depth, "si", 1
d.paint 1 + len, 2 + len, 0, depth, "metal", 0, "cap"
d.paint 2 + len, 2 + len + gap, 0, depth, "ox"
d.paint 2 + len + gap, 3 + len + gap, 0, depth, "metal", 0, "gnd"
d.build
V = 10
// R from a DC solve (src at V, cap at 0, as an ohmic contact), C from the charge
// on the ground plate with both sides of the resistor at V
d.solveDC {"src": V}
R = V / d.terminalCurrent("src")
d.solveDC {"cap": V}
C = -d.nodeCharge("gnd") / V
Cplate = semi2d.epsOf.ox * depth / gap
print "  R = " + fmt(R) + " (bar: " + fmt(len / (params.mun * depth)) + ");  C = " + fmt(C) + " (plates: " + fmt(Cplate) + ");  RC = " + fmt(R * C)
check "C is the parallel-plate capacitance", abs(C / Cplate - 1) < 1e-3
// charge through the resistor: cap floating, src stepped from 0 to V
d.solveDC {"src": 0, "cap": 0}
d.setFloating "cap"
dt = 0.02 * R * C
tau = null; prev = 0
while d.time < 5 * R * C
	d.setBias "src", V
	d.step dt
	v = d.nodes.cap.v
	if tau == null and v >= V * (1 - 1/semi2d.E) then
		tau = d.time - dt * (v - V * (1 - 1/semi2d.E)) / (v - prev)
	end if
	prev = v
end while
// backward Euler stretches an exponential's time constant by about dt/2
print "  cap reached 1 - 1/e of the step at t = " + fmt(tau) + " (RC + dt/2 = " + fmt(R * C + dt/2) + "); after 5 RC: " + fmt(d.nodes.cap.v)
check "charging time constant is RC (within 1%)", abs(tau / (R * C + dt/2) - 1) < 0.01
check "final voltage is the source's, to 1%", abs(d.nodes.cap.v / V - 1) < 0.01
// and discharge
tStart = d.time; tau2 = null; prev = d.nodes.cap.v; v0 = prev
while d.time - tStart < 3 * R * C
	d.setBias "src", 0
	d.step dt
	v = d.nodes.cap.v
	if tau2 == null and v <= v0 / semi2d.E then
		tau2 = d.time - tStart - dt * (v - v0 / semi2d.E) / (v - prev)
	end if
	prev = v
end while
print "  discharge to 1/e at t = " + fmt(tau2)
check "discharge time constant matches charging", abs(tau2 / tau - 1) < 0.01

//----------------------------------------------------------------------
print
print "2. Three-stage ring oscillator (CMOS inverters of milestone 6, one substrate)"
r3 = ring.runRing({"stages": 3})
print "  " + r3.cells + " cells; powered up with n0 held low: " + fmt(r3.powered[0]) + ", " + fmt(r3.powered[1]) + ", " + fmt(r3.powered[2])
check "power-up state is the held one (n0 low, n1 high, n2 low)", r3.powered[1] > 0.99 * VDD and r3.powered[2] < 0.01 * VDD
check "oscillates after release (" + r3.rises.len + " rises of n0)", r3.rises.len >= 4
if r3.rises.len >= 4 then
	print "  periods " + r3.periods.join(", ") + ";  stage delays: fall " + fmt(r3.fall) + ", rise " + fmt(r3.rise)
	check "steady period (last two within 0.1%)", abs(r3.periods[-1] / r3.periods[-2] - 1) < 1e-3
	check "period = sum of stage delays, one rise and one fall per stage (" + fmt(r3.period) + " vs " + fmt(3 * (r3.fall + r3.rise)) + ")",
	  abs(r3.period / (3 * (r3.fall + r3.rise)) - 1) < 0.01
	check "rising is slower than falling (weaker PMOS)", r3.rise > 2 * r3.fall
	check "swing covers most of the supply (" + fmt(r3.lo) + " to " + fmt(r3.hi) + ")", r3.lo < 0.05 * VDD and r3.hi > 0.75 * VDD
	check "charge from the supply returns to ground each period (" + fmt(r3.qVdd) + ", " + fmt(r3.qGnd) + ")", abs(r3.qVdd + r3.qGnd) < 1e-3 * r3.qVdd
end if

//----------------------------------------------------------------------
print
print "3. Five-stage ring"
r5 = ring.runRing({"stages": 5, "periods": 2})
print "  " + r5.cells + " cells"
check "oscillates", r5.rises.len >= 3
if r5.rises.len >= 3 and r3.rises.len >= 4 then
	print "  period " + fmt(r5.period) + " (3 stages: " + fmt(r3.period) + "; ratio " + fmt(r5.period / r3.period) + ");  stage delays: fall " + fmt(r5.fall) + ", rise " + fmt(r5.rise)
	check "period = sum of stage delays (" + fmt(r5.period) + " vs " + fmt(5 * (r5.fall + r5.rise)) + ")",
	  abs(r5.period / (5 * (r5.fall + r5.rise)) - 1) < 0.01
	check "swings rail to rail (" + fmt(r5.lo) + " to " + fmt(r5.hi) + "), unlike 3 stages", r5.lo < 0.05 * VDD and r5.hi > 0.97 * VDD
	// with more time per half period, each node swings further, so each stage
	// takes longer: the period grows faster than the number of stages
	check "period grows at least in proportion to the stages", r5.period / r3.period > 5/3
end if

print
if failures then print failures + " FAILED" else print "All passed."
print "Total time: " + round(time - t0, 1) + " s"
