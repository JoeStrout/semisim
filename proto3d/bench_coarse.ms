// bench_coarse.ms -- coarse columns far from features: cost and accuracy on
// whole-volume designs (nmos, inverter, d_flipflop from designs/).
// Run from this folder:  ../raylib-miniscript bench_coarse.ms [design ...] [--hmax a,b,...] [--grow g]
// (--grow sets growFar, the size growth beyond farFrom LD from any edge;
// --far sets farFrom; by default both are meshColumns' defaults, 1 and 4)
//
// Each design is meshed over its whole 256 x 256 volume (no cropping) with
// meshColumns' largest column side hmaxXY set to each value given, and
// solved at a few operating points; also cropped (2 cells around the
// features) as a reference for cost.
//   nmos:       drain current at Vd = 20 with Vg = 24 (on) and Vg = 0 (off)
//   inverter:   output at in = 0, 14 (the steep part of the transfer curve),
//               and the supply current there
//   d_flipflop: DC with d = VDD, clk = 0: outputs q and qb, and the supply
//               current (leakage, so it feels the substrate around the
//               features)
// Rows: "cropped" (2 cells around the features, as a cost reference; the
// crop's boundary changes the physics), "baseline" (the whole volume with
// meshColumns' defaults), then the whole volume with hmaxXY = each value
// given, and growFar / farFrom if given ("baseline" uses growFar null, the
// old behavior: meshColumns' defaults are now hmaxXY 64, growFar 1, farFrom
// 4).  The linear solver is the engine's automatic choice.

import "designfile"
import "design3d"

VDD = 40
base = {"hEdgeX": 1, "hSurf": 0.5, "hJunc": 2, "hmaxOx": 3, "hmaxZ": 6}

fmt = function(x, digits=4)
	if x == 0 then return "0"
	if abs(x) < 1e-3 or abs(x) >= 1e6 then
		e = floor(log(abs(x), 10))
		return str(round(x / 10^e, 3)) + "e" + e
	end if
	return str(round(x, digits))
end function

floatAllBut = function(dev, driven)
	for nm in dev.nodes.indexes
		if driven.indexOf(nm) == null then dev.setFloating nm
	end for
end function

runs = {}
runs.nmos = function(dev)
	floatAllBut dev, ["source", "gate", "drain", "body"]
	dev.solveDC {"drain": 20, "gate": 24}
	on = dev.terminalCurrent("drain")
	dev.solveDC {"gate": 0}
	return {"Ion": on, "Ioff": dev.terminalCurrent("drain")}
end function
runs.inverter = function(dev)
	floatAllBut dev, ["vdd", "gnd", "a"]
	dev.solveDC {"vdd": VDD}
	y0 = dev.nodes.y.v
	dev.solveDC {"a": 14}
	return {"y(0)": y0, "y(14)": dev.nodes.y.v, "Ivdd(14)": dev.terminalCurrent("vdd")}
end function
runs.d_flipflop = function(dev)
	floatAllBut dev, ["vdd", "gnd", "d", "clk"]
	dev.solveDC {"vdd": VDD, "d": VDD}
	return {"q": dev.nodes.q.v, "qb": dev.nodes.qb.v, "Ivdd": dev.terminalCurrent("vdd")}
end function

designs = ["nmos", "inverter", "d_flipflop"]
hmaxes = [8, 16, 32, 64]
grow = null
far = null
args = shellArgs[1:]
picked = []
i = 0
while i < args.len
	a = args[i]
	if a == "--hmax" and i + 1 < args.len then
		hmaxes = []
		for s in args[i + 1].split(",")
			hmaxes.push s.val
		end for
		i += 1
	else if a == "--far" and i + 1 < args.len then
		far = args[i + 1].val
		i += 1
	else if a == "--grow" and i + 1 < args.len then
		grow = args[i + 1].val
		i += 1
	else
		picked.push a
	end if
	i += 1
end while
if picked.len > 0 then designs = picked

for name in designs
	print name
	df = designfile.load(file.child(file.child(file.curdir, "designs"), name + ".design"))
	cases = [["cropped", 8], ["baseline", 8]]
	for h in hmaxes
		cases.push ["full", h]
	end for
	for c in cases
		o = {}
		for k in base.indexes
			o[k] = base[k]
		end for
		o.hmaxXY = c[1]
		if c[0] != "full" then
			o.growFar = null; o.farFrom = 16      // the mesher's old behavior
		end if
		if grow != null and c[0] == "full" then o.growFar = grow
		if far != null and c[0] == "full" then o.farFrom = far
		src = df
		if c[0] == "cropped" then src = df.crop(2)
		t0 = time
		dev = src.toDesign3.meshColumns(o)
		tm = time - t0
		semisim.setSolver dev.handle, {"tol": 1e-6, "reuse": 0.5}
		t0 = time
		f = runs[name]
		r = f(dev)
		ts = time - t0
		s = []
		for k in r.indexes
			s.push k + " " + fmt(r[k])
		end for
		label = c[0] + " hmax " + c[1]
		print "  " + (label + "                ")[:18] + (dev.ncol + " cols, " + dev.N + " cells          ")[:26] + "mesh " + (str(round(tm, 1)) + "s    ")[:6] + " solve " + (str(round(ts, 1)) + "s     ")[:7] + "  " + s.join(", ")
	end for
end for
