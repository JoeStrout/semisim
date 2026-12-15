// tests2d.ms -- headless validation runs for the 2D prototype.
// Run from this folder:  ../raylib-miniscript tests2d.ms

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

// Sum of all terminal currents (Kirchhoff's current law).
kcl = function(d)
	s = 0
	for name in d.nodes.indexes
		s += d.terminalCurrent(name)
	end for
	return s
end function

maxAbsCurrent = function(d)
	m = 0
	for name in d.nodes.indexes
		if abs(d.terminalCurrent(name)) > m then m = abs(d.terminalCurrent(name))
	end for
	return m
end function

t0 = time

//----------------------------------------------------------------------
print "1. Resistor (uniform N-type bar, contacts at both ends, uneven row heights)"
row ["length", "thickness", "I", "expected"]
for dims in [[20, 6], [40, 6], [20, 10]]
	d = semi2d.makeResistor(dims[0], dims[1], 1)
	check "zero current at equilibrium (" + fmt(maxAbsCurrent(d)) + ")", maxAbsCurrent(d) < 1e-10
	d.solveDC {"left": 2}
	expect = 2 * params.mun * dims[1] / dims[0]
	row [dims[0], dims[1], d.terminalCurrent("left"), expect]
	check "I = V W / (L rho)", abs(d.terminalCurrent("left") / expect - 1) < 1e-4
end for

//----------------------------------------------------------------------
print
print "2. NMOS, L = 16 LD: equilibrium"
nmos = semi2d.makeMOSFET("n", 16)
print "  grid " + nmos.Nx + " x " + nmos.Nz + " = " + nmos.N + " cells"
check "zero terminal currents at zero bias (" + fmt(maxAbsCurrent(nmos)) + ")", maxAbsCurrent(nmos) < 1e-10

//----------------------------------------------------------------------
print
print "3. NMOS transfer characteristic (Id vs Vg, Vd = 2 VT)"
row ["Vg", "Id", "log10 Id", "KCL", "Newton its"]
idvg = {}
worstKcl = 0
for vg in range(-8, 24, 2)
	ok = nmos.solveDC({"gate": vg, "drain": 2})
	if not ok then print "  solve failed at Vg = " + vg
	id = nmos.terminalCurrent("drain")
	idvg[vg] = id
	k = abs(kcl(nmos))
	if k > worstKcl then worstKcl = k
	row [vg, id, log(abs(id)), kcl(nmos), nmos.newtonTotal]
end for
mono = true
for vg in range(-6, 24, 2)
	if idvg[vg] <= idvg[vg-2] then mono = false
end for
check "drain current rises monotonically with gate voltage", mono
check "on/off ratio Id(24)/Id(-8) > 1e5 (" + fmt(idvg[24]/idvg[-8]) + ")", idvg[24] / idvg[-8] > 1e5
slope = 6 / (log(idvg[0]) - log(idvg[-6]))
print "  subthreshold slope " + fmt(slope) + " VT/decade (" + round(slope * 25.85) + " mV/decade; ideal limit 2.30 VT)"
check "subthreshold slope between 2.3 and 5 VT/decade", slope > 2.3 and slope < 5
// threshold by linear extrapolation at the point of maximum transconductance
best = 0; vgm = 0
for vg in range(-6, 22, 2)
	gm = (idvg[vg+2] - idvg[vg-2]) / 4
	if gm > best then
		best = gm; vgm = vg
	end if
end for
vt = vgm - idvg[vgm] / best
print "  threshold (extrapolated from max gm at Vg = " + vgm + "): " + fmt(vt) + " VT = " + fmt(vt * 0.02585) + " V"
check "Kirchhoff's current law at every bias (worst " + fmt(worstKcl) + ")", worstKcl < 1e-9
check "no DC gate current", nmos.terminalCurrent("gate") == 0

//----------------------------------------------------------------------
print
print "4. NMOS output characteristic (Id vs Vd, Vg = 16 VT)"
row ["Vd", "Id", "I body"]
idvd = {}
for vd in range(0, 32, 4)
	nmos.solveDC {"gate": 16, "drain": vd}
	idvd[vd] = nmos.terminalCurrent("drain")
	row [vd, idvd[vd], nmos.terminalCurrent("body")]
end for
gLin = idvd[4] / 4; gSat = (idvd[32] - idvd[24]) / 8
print "  output conductance: " + fmt(gLin) + " (linear) vs " + fmt(gSat) + " (saturation)"
check "current saturates: conductance falls more than 5x", gLin / gSat > 5
check "zero drain current at zero drain bias (" + fmt(idvd[0]) + ")", abs(idvd[0]) < 1e-9

//----------------------------------------------------------------------
print
print "5. PMOS (complementary polarity), L = 16 LD"
pmos = semi2d.makeMOSFET("p", 16)
check "zero terminal currents at zero bias (" + fmt(maxAbsCurrent(pmos)) + ")", maxAbsCurrent(pmos) < 1e-10
pmos.solveDC {"gate": 8, "drain": -2}
off = pmos.terminalCurrent("drain")
pmos.solveDC {"gate": -24, "drain": -2}
on = pmos.terminalCurrent("drain")
row ["", "Vg=+8", "Vg=-24"]
row ["Id", off, on]
check "conducts with a negative gate, current out of the drain", on < 0 and abs(on) / abs(off) > 1e4
ratio = abs(on) / idvg[24]
print "  |Id(PMOS)| / Id(NMOS) at mirrored bias: " + fmt(ratio) + " (hole/electron mobility " + fmt(params.mup / params.mun) + ")"
check "PMOS/NMOS current ratio near the mobility ratio", abs(ratio / (params.mup / params.mun) - 1) < 0.3

//----------------------------------------------------------------------
print
print "6. Channel length (linear region, Vg = 20, Vd = 2)"
long = semi2d.makeMOSFET("n", 32)
long.solveDC {"gate": 20, "drain": 2}
nmos.solveDC {"gate": 20, "drain": 2}
r = long.terminalCurrent("drain") / nmos.terminalCurrent("drain")
print "  Id(L=32) / Id(L=16) = " + fmt(r)
check "doubling the channel length roughly halves the current", r > 0.4 and r < 0.65

//----------------------------------------------------------------------
print
print "7. Transient: NMOS gate ramped 0 -> 20 VT over t = 0..2 (Vd = 4)"
nmos.solveDC {"gate": 0, "drain": 4}
row ["time", "I gate", "I drain", "I source", "sum"]
dt = 0.1
worst = 0; nSteps = 0
while nmos.time < 2e4
	vg = 20 * (nmos.time + dt) / 2
	if vg > 20 then vg = 20
	nmos.setBias "gate", vg
	if not nmos.step(dt) then break
	nSteps += 1
	s = kcl(nmos)
	scale = maxAbsCurrent(nmos)
	if abs(s) / scale > worst then worst = abs(s) / scale
	if nmos.time > 2 or nSteps % 5 == 0 then
		row [nmos.time, nmos.terminalCurrent("gate"), nmos.terminalCurrent("drain"), nmos.terminalCurrent("source"), s]
	end if
	if nmos.time >= 2 then dt *= 2
end while
dc = semi2d.makeMOSFET("n", 16)
dc.solveDC {"gate": 20, "drain": 4}
print "  DC drain current at the same bias: " + fmt(dc.terminalCurrent("drain"))
check "terminal currents (incl. displacement) sum to zero (worst " + fmt(worst) + ")", worst < 1e-6
check "gate current flows only while the gate charges", abs(nmos.terminalCurrent("gate")) < 1e-8
check "transient settles to the DC solution", abs(nmos.terminalCurrent("drain") / dc.terminalCurrent("drain") - 1) < 1e-3

print
if failures then print failures + " FAILED" else print "All passed."
print "Total time: " + round(time - t0, 1) + " s"
