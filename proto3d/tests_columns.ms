// tests_columns.ms -- column meshes (semi3d.ColumnDevice, design3d.meshColumns).
// Run from this folder:  ../raylib-miniscript tests_columns.ms
//
// The tensor-grid engine (tests3d.ms) is the reference: a tensor grid given as
// columns must reproduce it, a field that varies only normal to a size change
// must come out exact, and the same designs meshed both ways must agree to
// within discretization error.

import "design3d"
semi3d = design3d.semi3d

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

maxDiff = function(a, b, relative=false)
	m = 0
	for i in a.indexes
		e = abs(a[i] - b[i])
		if relative then e /= abs(a[i]) + 1e-300
		if e > m then m = e
	end for
	return m
end function

t0 = time

//----------------------------------------------------------------------
print "1. A tensor grid given as columns reproduces the tensor engine"
des = design3d.designMOSFET("n", 8, 4)
coarse = {"hmaxX": 2, "hmaxY": 2, "hEdgeY": 1}
dt = des.mesh(coarse, false)
cols = []
for ix in range(0, dt.Nx - 1)
	for iy in range(0, dt.Ny - 1)
		x0 = dt.cx[ix] - dt.hx[ix] / 2; y0 = dt.cy[iy] - dt.hy[iy] / 2
		cols.push [x0, y0, dt.hx[ix], dt.hy[iy]]
	end for
end for
dc = semi3d.ColumnDevice.make(cols, dt.hz)
dc.mat = dt.mat[:]; dc.C = dt.C[:]; dc.node = dt.node[:]; dc.wf = dt.wf[:]
dt.build; dc.build
print "  " + dt.Nx + "x" + dt.Ny + "x" + dt.Nz + " = " + dt.N + " cells"
for d in [dt, dc]
	semisim.setSolver d.handle, {"tol": 1e-8}
	d.solveDC {"gate": 20, "drain": 10}
end for
e = maxDiff(dt.phi, dc.phi)
check "phi matches (" + fmt(e) + " VT)", e < 1e-8
e = maxDiff(dt.n, dc.n, true)
check "n matches (relative " + fmt(e) + ")", e < 1e-6
It = dt.terminalCurrent("drain"); Ic = dc.terminalCurrent("drain")
check "drain current matches (" + fmt(It) + ", " + fmt(Ic) + ")", abs(Ic / It - 1) < 1e-8

//----------------------------------------------------------------------
print
print "2. A resistor whose mesh halves partway along it (non-matching faces)"
// A 3 x 3 bar along x, length 12, N-type (doping 1): columns 1 x 1 (cross
// section 3 x 3 columns) for x < 6, then 0.5 x 0.5 (6 x 6), with metal end
// contacts 1 long.  Fields vary only along x, so two-point fluxes across the
// mismatched faces are exact: the current is the coarse-mesh current.
bar = function(fine)
	cols = []
	for x in range(0, 13)
		h = 1
		if fine and x >= 6 and x < 13 then h = 0.5
		for sx in range(0, round(1 / h) - 1)
			for y in range(0, round(3 / h) - 1)
				cols.push [x + sx * h, y * h, h, h]
			end for
		end for
	end for
	d = semi3d.ColumnDevice.make(cols, [1, 1, 1])
	d.paint 0, 14, 0, 3, 0, 3, "si", 1
	d.paint 0, 1, 0, 3, 0, 3, "metal", 0, "left"
	d.paint 13, 14, 0, 3, 0, 3, "metal", 0, "right"
	return d.build
end function
bc = bar(false); bf = bar(true)
for d in [bc, bf]
	d.solveDC {"right": 2}
end for
Ic = bc.terminalCurrent("right"); If = bf.terminalCurrent("right")
print "  " + bc.ncol + " and " + bf.ncol + " columns: I = " + fmt(Ic, 8) + ", " + fmt(If, 8)
check "the same current through the size change", abs(If / Ic - 1) < 1e-9
check "currents sum to zero", abs(bf.terminalCurrent("left") + If) < 1e-9 * abs(If)

//----------------------------------------------------------------------
print
print "3. 3D NMOS, L = 8, W = 8: column mesh against the tensor mesh"
des = design3d.designMOSFET("n", 8, 8)
results = {}
for kind in ["tensor", "columns"]
	if kind == "tensor" then d = des.mesh else d = des.meshColumns
	semisim.setSolver d.handle, {"tol": 1e-6, "reuse": 0.5}
	d.solveDC {"gate": -8, "drain": 20}
	Ioff = d.terminalCurrent("drain")
	d.solveDC {"gate": 24}
	Ion = d.terminalCurrent("drain")
	sum = 0
	for nm in d.nodes.indexes
		sum += d.terminalCurrent(nm)
	end for
	results[kind] = {"Ion": Ion, "Ioff": Ioff, "sum": sum, "N": d.N}
	print "  " + kind + ": " + d.N + " cells; Ioff " + fmt(Ioff) + ", Ion " + fmt(Ion)
end for
r = results.columns; t = results.tensor
check "currents sum to zero on the column mesh (" + fmt(r.sum) + ")", abs(r.sum) < 1e-6 * r.Ion
check "Ion within 5% of the tensor mesh's (" + fmt(100 * (r.Ion / t.Ion - 1), 2) + "%)", abs(r.Ion / t.Ion - 1) < 0.05
check "Ioff within a factor 2 (" + fmt(r.Ioff / t.Ioff) + "x)", r.Ioff / t.Ioff > 0.5 and r.Ioff / t.Ioff < 2

//----------------------------------------------------------------------
print
print "4. A 3D CMOS inverter: column mesh against the tensor mesh"
des = design3d.designInverterArray(1, 1)
outs = {}
for kind in ["tensor", "columns"]
	if kind == "tensor" then
		d = design3d.meshInverterArray(des)
	else
		d = des.meshColumns
		d.setFloating "r0n1"
	end if
	semisim.setSolver d.handle, {"tol": 1e-6, "reuse": 0.5}
	d.solveDC {"vdd": 40}
	dcOut = d.nodes.r0n1.v
	Isup = d.terminalCurrent("vdd")
	for k in range(1, 10)
		d.setBias "in", 4 * k
		d.step 4
	end for
	outs[kind] = {"dc": dcOut, "final": d.nodes.r0n1.v, "N": d.N, "Isup": Isup}
	print "  " + kind + ": " + d.N + " cells; DC out " + fmt(dcOut) + ", after the ramp " + fmt(d.nodes.r0n1.v)
end for
a = outs.tensor; b = outs.columns
check "DC output within 0.1 VT", abs(a.dc - b.dc) < 0.1
check "output after the ramp within 1 VT (" + fmt(b.final - a.final) + ")", abs(a.final - b.final) < 1
check "fewer cells (" + fmt(b.N / a.N, 3) + "x)", b.N < a.N

//----------------------------------------------------------------------
print
print "5. Tiles and idle regions: two rows of one inverter, only row 0 switching"
des = design3d.designInverterArray(1, 2, 8, 8, 1, 8, 6, 3, 0.5, true)
runs = {}
for kind in ["direct", "tiles", "tiles, idle skipped"]
	d = des.meshColumns
	d.setFloating "r0n1"
	d.setFloating "r1n1"
	opts = {"tol": 1e-3, "reuse": 0.5, "linearTol": 1e-3, "predict": 1}
	if kind == "direct" then
		opts.linear = 2
	else
		opts.linear = 4
		opts.tileSize = 12
		opts.skipIdle = (kind != "tiles")
	end if
	semisim.setSolver d.handle, opts
	d.solveDC {"vdd": 40}
	activeMin = 1
	for k in range(1, 10)
		d.setBias "in0", 4 * k
		d.step 4
		st = semisim.status(d.handle)
		frac = st.activeUnknowns / d.size.unknowns
		if kind != "direct" and frac < activeMin then activeMin = frac
	end for
	runs[kind] = {"r0": d.nodes.r0n1.v, "r1": d.nodes.r1n1.v, "active": activeMin, "tiles": st.tiles}
	print "  " + kind + ": r0n1 " + fmt(d.nodes.r0n1.v) + ", r1n1 " + fmt(d.nodes.r1n1.v) +
	  "; fewest active unknowns " + fmt(100 * activeMin, 3) + "% (" + st.tiles + " tiles)"
end for
a = runs.direct; b = runs.tiles; c = runs["tiles, idle skipped"]
check "tiles: outputs within 0.5 VT of direct LU", abs(b.r0 - a.r0) < 0.5 and abs(b.r1 - a.r1) < 0.5
check "idle skipped: outputs within 0.5 VT of direct LU", abs(c.r0 - a.r0) < 0.5 and abs(c.r1 - a.r1) < 0.5
check "idle skipped: row 0 switched (" + fmt(c.r0) + ") and row 1 did not (" + fmt(c.r1) + ")", c.r0 < 20 and c.r1 > 20
check "idle skipped: some tiles idle (fewest active: " + fmt(100 * c.active, 3) + "%)", c.active < 1
check "all active without skipping", b.active == 1

print
if failures == 0 then
	print "All passed."
else
	print failures + " FAILED."
end if
print "Total time: " + round(time - t0, 1) + " s"
