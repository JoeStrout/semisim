// tests3d.ms -- the 3D engine: its 2D case, extrusion, and effects that need 3D.
// Run from this folder:  ../raylib-miniscript tests3d.ms
//
// The 2D engine (itself checked against the script engine by
// ../proto2d/tests_native.ms) is the oracle: a 3D device one cell deep must
// reproduce it exactly, and a 2D device extruded through any y spacing must
// give the 2D fields in every y plane and the 2D currents times the depth.

import "design3d"
semi3d = design3d.semi3d
semi2d = semi3d.semi2d
design2d = design3d.design2d
params = semi3d.params

failures = 0
check = function(label, ok)
	if ok then
		print "  PASS  " + label
	else
		print "  FAIL  " + label
		outer.failures += 1
	end if
end function

fmt = function(x, digits=4)
	if x == 0 then return "0"
	if abs(x) < 1e-3 or abs(x) >= 1e6 then return str(x)
	return str(round(x, digits))
end function

maxAbs = function(list)
	m = 0
	for x in list
		if abs(x) > m then m = abs(x)
	end for
	return m
end function

// Largest difference between a 2D field and each y plane of a 3D one,
// relative to scale (for densities, pass "rel" to compare relatively).
planeDiff = function(f2, d2, f3, d3, rel=false)
	m = 0
	for ix in range(0, d2.Nx - 1)
		for iz in range(0, d2.Nz - 1)
			a = f2[ix * d2.Nz + iz]
			for iy in range(0, d3.Ny - 1)
				b = f3[d3.index(ix, iy, iz)]
				e = abs(a - b)
				if rel and a != 0 then e = e / abs(a)
				if e > m then m = e
			end for
		end for
	end for
	return m
end function

sizeStr = function(d)
	s = d.size
	return d.Nx + " x " + d.Ny + " x " + d.Nz + " = " + s.cells + " cells, half-bandwidth " + s.band
end function

t0 = time

//----------------------------------------------------------------------
print "1. One cell deep: the 2D engine's results, exactly"
// The same MOSFET design meshed by design2d and (extruded one unit deep) by
// design3d: the meshes must agree, and every field match bit for bit.
des2 = design2d.designMOSFET("n", 16)
d2 = des2.mesh
d3 = design3d.extrude(des2, 1).mesh
print "  " + sizeStr(d3)
check "the 3D mesher gives the 2D mesh (hy = " + d3.hy + ")", d3.hx == d2.hx and d3.hz == d2.hz and d3.hy == [1] and d3.mat == d2.mat
semisim.setSolver d2.handle, {"single": 0}
for d in [d2, d3]
	d.solveDC {"gate": 20, "drain": 10}
	d.setFloating "drain"
	d.setBias "gate", 10
	for i in range(1, 4)
		d.step 2
	end for
end for
check "phi, n, p identical after DC and floating-drain transient steps",
  d2.phi == d3.phi and d2.n == d3.n and d2.p == d3.p
check "drain voltage identical (" + fmt(d3.nodes.drain.v) + ")", d2.nodes.drain.v == d3.nodes.drain.v
check "source current identical (" + fmt(d3.terminalCurrent("source")) + ")",
  d2.terminalCurrent("source") == d3.terminalCurrent("source")

//----------------------------------------------------------------------
print
print "2. Extrusion: a CMOS inverter through 3 uneven y cells"
// Depths 0.5, 1.5, 3 (total 5).  Nothing varies in y, so the solution
// must be the 2D one in every plane, with currents and charges times 5.
inv2 = semi2d.makeInverter(12)
semisim.setSolver inv2.handle, {"single": 0}
inv3 = semi3d.extrude(inv2, [0.5, 1.5, 3]).build
inv3.setFloating "out"
print "  " + sizeStr(inv3)
depth = inv3.length
for d in [inv2, inv3]
	d.solveDC {"vdd": 40}
end for
check "DC: fields match in every plane (phi " + fmt(planeDiff(inv2.phi, inv2, inv3.phi, inv3)) +
  ", n rel " + fmt(planeDiff(inv2.n, inv2, inv3.n, inv3, true)) + ")",
  planeDiff(inv2.phi, inv2, inv3.phi, inv3) < 1e-6 and planeDiff(inv2.n, inv2, inv3.n, inv3, true) < 1e-6
I2 = inv2.terminalCurrent("vdd"); I3 = inv3.terminalCurrent("vdd")
check "static supply current x 5 (" + fmt(I3 / I2, 8) + ")", abs(I3 / (depth * I2) - 1) < 1e-6
// input ramp, output floating: the transient must match too
worst = 0; worstI = 0
for i in range(1, 10)
	for d in [inv2, inv3]
		d.setBias "in", 4 * i
		d.step 4
	end for
	e = abs(inv2.nodes.out.v - inv3.nodes.out.v)
	if e > worst then worst = e
	r = abs(inv3.terminalCurrent("gnd") / (depth * inv2.terminalCurrent("gnd")) - 1)
	if r > worstI then worstI = r
end for
check "transient: out falls the same (to " + fmt(inv3.nodes.out.v) + "; worst difference " + fmt(worst) + " VT)", worst < 1e-6
check "transient: ground current x 5 (worst relative error " + fmt(worstI) + ")", worstI < 1e-5
check "charge on out x 5", abs(inv3.nodeCharge("out") / (depth * inv2.nodeCharge("out")) - 1) < 1e-5

//----------------------------------------------------------------------
print
print "3. Resistor along y (current through y faces only)"
// An N-type bar 3 x 3 in cross-section, length len between contacts at the y
// ends: I = V A / (len rho), as the 2D resistor test.
for len in [10, 20]
	hy = [1] + [0.5] * (len / 0.5) + [1]
	d = semi3d.Device3.make([1, 1, 1], hy, [1, 1, 1])
	d.paint 0, 3, 0, d.length, 0, 3, "si", 1
	d.paint 0, 3, 0, 1, 0, 3, "metal", 0, "front"
	d.paint 0, 3, d.length - 1, d.length, 0, 3, "metal", 0, "back"
	d.build
	check "zero current at equilibrium", abs(d.terminalCurrent("front")) < 1e-10
	d.solveDC {"front": 2}
	expect = 2 * params.mun * 9 / len
	I = d.terminalCurrent("front")
	check "length " + len + ": I = " + fmt(I, 6) + ", expected " + fmt(expect, 6), abs(I / expect - 1) < 1e-4
end for

//----------------------------------------------------------------------
print
print "4. Parallel plates: fringe fields on four edges instead of two"
// Square plates of side a in oxide, gap g, a margin of oxide all round.  The
// same cross-section in 2D (per unit depth, times a) has fringe fields on two
// edges; in 3D on four, so the fringe excess should about double.
a = 6; g = 2; m = 4
lateral = function(a, m)
	return [1] * m + [1] * a + [1] * m
end function
hz = [1] * 4 + [1] + [0.5] * (g / 0.5) + [1] + [1] * 4
capOf = function(d)
	d.paint 0, d.width, 0, d.length, 0, d.depth, "ox"
	d.paint m, m + a, 0, d.length, 4, 5, "metal", 0, "top"
	d.paint m, m + a, 0, d.length, 5 + g, 6 + g, "metal", 0, "bottom"
	if d.Ny > 1 then
		// the plates are a x a: clear them outside y in [m, m + a]
		d.paint 0, d.width, 0, m, 0, d.depth, "ox"
		d.paint 0, d.width, m + a, d.length, 0, d.depth, "ox"
	end if
	d.build
	d.solveDC {"top": 10}
	return -d.nodeCharge("bottom") / 10
end function
C2 = capOf(semi3d.Device3.make(lateral(a, m), [1], hz)) * a
dc = semi3d.Device3.make(lateral(a, m), lateral(a, m), hz)
print "  " + sizeStr(dc)
C3 = capOf(dc)
Cid = semi2d.epsOf.ox * a * a / g
print "  ideal " + fmt(Cid) + ", 2D x a " + fmt(C2) + ", 3D " + fmt(C3) +
  "; fringe excess " + fmt(C2 - Cid) + " (2 edges), " + fmt(C3 - Cid) + " (4 edges)"
check "ideal < 2D < 3D", Cid < C2 and C2 < C3
check "fringe excess about doubles (" + fmt((C3 - Cid) / (C2 - Cid), 3) + "x)",
  (C3 - Cid) / (C2 - Cid) > 1.6 and (C3 - Cid) / (C2 - Cid) < 2.4

//----------------------------------------------------------------------
print
print "5. 3D MOSFETs: width, symmetry, conservation"
// L = 8, a coarse lateral mesh (2 LD away from edges) to keep the exact
// solver affordable.  The gate covers the channel and ends flush with its
// side edges; beyond them is body silicon under oxide.
coarse = {"hmaxX": 2, "hmaxY": 2, "hEdgeY": 1}
Ion = {}
for W in [4, 8]
	des = design3d.designMOSFET("n", 8, W)
	d = des.mesh(coarse)
	semisim.setSolver d.handle, {"reuse": 0.5, "tol": 1e-6}
	print "  W = " + W + ": " + sizeStr(d)
	d.solveDC {"gate": -8, "drain": 20}
	Ioff = d.terminalCurrent("drain")
	d.solveDC {"gate": 24}
	Ion[W] = d.terminalCurrent("drain")
	sum = 0
	for n in d.nodes.indexes
		sum += d.terminalCurrent(n)
	end for
	print "    Ioff " + fmt(Ioff) + ", Ion " + fmt(Ion[W]) + " (" + fmt(Ion[W] / W) + " per LD of width)"
	check "currents sum to zero (" + fmt(sum) + ")", abs(sum) < 1e-6 * Ion[W]
	check "on/off ratio > 1e4 (" + fmt(Ion[W] / Ioff, 1) + ")", Ion[W] / Ioff > 1e4
	// mirror symmetry in y: the design and mesh are symmetric about the middle
	asym = 0
	for ix in range(0, d.Nx - 1)
		for iy in range(0, floor(d.Ny / 2) - 1)
			for iz in range(0, d.Nz - 1)
				e = abs(d.phi[d.index(ix, iy, iz)] - d.phi[d.index(ix, d.Ny - 1 - iy, iz)])
				if e > asym then asym = e
			end for
		end for
	end for
	check "potential symmetric in y (" + fmt(asym) + " VT)", asym < 1e-4
	// how much of the channel current flows within the gate's width
	j = d.currentDensity
	xMid = des.width / 2
	ix = 0
	while d.cx[ix] < xMid
		ix += 1
	end while
	inside = 0; total = 0
	for iy in range(0, d.Ny - 1)
		for iz in range(0, d.Nz - 1)
			c = d.index(ix, iy, iz)
			flow = abs(j[0][c]) * d.hy[iy] * d.hz[iz]
			total += flow
			if d.cy[iy] > 2 and d.cy[iy] < 2 + W then inside += flow
		end for
	end for
	print "    channel current within the gate's width: " + fmt(100 * inside / total, 2) + "%"
	check "the channel is under the gate (> 90%)", inside / total > 0.9
end for
// The same transistor in 2D (infinitely wide), on the same x and z mesh
d2 = design2d.designMOSFET("n", 8).mesh({"hmaxX": 2})
semisim.setSolver d2.handle, {"reuse": 0.5, "tol": 1e-6}
d2.solveDC {"gate": 24, "drain": 20}
I2 = d2.terminalCurrent("drain")
print "  Ion per LD of width: W = 4: " + fmt(Ion[4] / 4) + ", W = 8: " + fmt(Ion[8] / 8) + ", 2D: " + fmt(I2)
check "narrow-width effect: current per width rises with W, toward the 2D value",
  Ion[4] / 4 < Ion[8] / 8 and Ion[8] / 8 < I2

print
if failures then print failures + " FAILED." else print "All passed."
print "Total time: " + round(time - t0, 1) + " s"
