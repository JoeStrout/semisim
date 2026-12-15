// tests.ms -- headless validation runs for the 1D prototype.
// Run from this folder:  ../raylib-miniscript tests.ms

import "semi1d"
Device = semi1d.Device
params = semi1d.params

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

check = function(label, ok)
	if ok then print "  PASS  " + label else print "  FAIL  " + label
end function

t0 = time

//----------------------------------------------------------------------
print "1. Parallel-plate capacitor (metal | oxide | metal)"
row ["thickness", "Q/V", "expected"]
for L in [2, 4, 8]
	d = Device.make.add("ox", L, 0, 0.5).build
	d.setBias 1, 0
	d.solveSteady
	row [L, d.leftCharge, semi1d.epsOf.ox / L]
	check "Q/V = eps/L", abs(d.leftCharge - semi1d.epsOf.ox / L) < 1e-9
	check "charge balance", abs(d.leftCharge + d.rightCharge) < 1e-9
end for

//----------------------------------------------------------------------
print
print "2. Uniform N-type resistor"
row ["length", "V", "I", "V/I", "expected R"]
for L in [20, 40]
	d = Device.make.add("si", L, 1, 0.5).build
	d.solveSteady
	check "zero current at equilibrium (I=" + fmt(d.leftCurrent) + ")", abs(d.leftCurrent) < 1e-10
	for V in [1, 2, -2]
		d.setBias V, 0
		d.solveSteady
		I = d.leftCurrent
		row [L, V, I, V/I, L / params.mun]
	end for
	check "R = L / (q mu n)", abs(V/I - L/params.mun) / L < 0.01
end for

//----------------------------------------------------------------------
print
print "3. P-N junction (P on the left, N on the right)"
d = Device.make.add("si", 30, -1).add("si", 30, 1).build
check "equilibrium solve converges", d.solveSteady
check "zero current at equilibrium (I=" + fmt(d.leftCurrent) + ")", abs(d.leftCurrent) < 1e-10
vbi = d.phi[d.cellAt(55)] - d.phi[d.cellAt(5)]
print "  built-in potential " + fmt(vbi) + " VT; expected ln(NA ND / ni^2) = " + fmt(semi1d.ln(1/params.ni^2))
check "built-in potential", abs(vbi - semi1d.ln(1/params.ni^2)) < 0.01
// depletion: thickness where both carriers are well below the doping
dep = 0
for i in range(1, d.N)
	if d.n[i] < 0.1 and d.p[i] < 0.1 then dep += d.h[i]
end for
print "  depleted (n, p < 0.1) over " + fmt(dep) + " LD; abrupt-junction depletion width " + fmt(sqrt(4 * vbi))
row ["V", "I left", "I right", "converged"]
iv = {}
for V in [0, 4, 8, 12, 16, 20, -4, -8, -16, -24]
	d.setBias V, 0
	ok = d.solveSteady
	iv[V] = d.leftCurrent
	row [V, d.leftCurrent, d.rightCurrent, ok]
end for
check "rectifies: I(+16) / |I(-16)| > 1000 (ratio " + fmt(iv[16] / abs(iv[-16])) + ")", iv[16] / abs(iv[-16]) > 1000
ideality = 4 / semi1d.ln(iv[16] / iv[12])
check "forward ideality factor between 1 and 2 (" + fmt(ideality) + ")", ideality >= 1 and ideality <= 2
check "reverse current nearly saturates", abs(iv[-24] / iv[-8]) < 3

//----------------------------------------------------------------------
print
print "4. MOS capacitor (gate | oxide | P-type silicon | contact)"
tox = 0.5
d = Device.make.add("ox", tox, 0, 0.25).add("si", 40, -1, 0.25).build
d.solveSteady
cox = semi1d.epsOf.ox / tox
row ["Vgate", "Q gate", "C/Cox", "n surface", "p surface", "regime"]
prevQ = null
cmin = 1
for Vg in range(-28, 48, 4)
	d.setBias Vg, 0
	d.solveSteady
	s = d.cellAt(tox + 0.01)
	Q = d.leftCharge
	cRel = ""
	if prevQ != null then
		cRel = (Q - prevQ) / 4 / cox
		if cRel < cmin then cmin = cRel
	end if
	regime = "depletion"
	if d.p[s] > 1 then regime = "accumulation"
	if d.n[s] > 1 then regime = "inversion"
	row [Vg, Q, cRel, d.n[s], d.p[s], regime]
	prevQ = Q
end for
check "low-frequency C-V dips in depletion (min C/Cox " + fmt(cmin) + ")", cmin < 0.5
check "C-V recovers in strong inversion (C/Cox " + fmt(cRel) + ")", cRel > 0.7
check "inversion reached", regime == "inversion"
check "no conduction current through the oxide", d.leftCurrent == 0

//----------------------------------------------------------------------
print
print "5. Transient: P-N junction, bias ramped from 0 to 16 VT over t = 0..1"
d = Device.make.add("si", 30, -1).add("si", 30, 1).build
d.solveSteady
row ["time", "I left", "I right", "mismatch"]
dt = 0.01
worst = 0
nSteps = 0
while d.time < 3e4
	v = 16 * (d.time + dt)
	if v > 16 then v = 16
	d.setBias v, 0
	if not d.step(dt) then break
	a = d.leftCurrent; b = d.rightCurrent
	big = abs(a); if abs(b) > big then big = abs(b)
	mis = abs(a - b) / big
	if mis > worst then worst = mis
	nSteps = nSteps + 1
	if d.time > 1 or nSteps % 20 == 0 then row [d.time, a, b, mis]
	if d.time >= 1 then dt *= 2
end while
dc = Device.make.add("si", 30, -1).add("si", 30, 1).build
dc.setBias 16, 0
dc.solveSteady
print "  DC current at the same bias: " + fmt(dc.leftCurrent)
check "total current (conduction + displacement) equal at both contacts (worst " + fmt(worst) + ")", worst < 1e-6
check "transient settles to the DC solution", abs(d.leftCurrent / dc.leftCurrent - 1) < 1e-3

print
print "Total time: " + round(time - t0, 2) + " s"
