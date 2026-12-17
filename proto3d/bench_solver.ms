// bench_solver.ms -- sparse LU against GMRES with tiles, on 3D meshes of many
// sizes, for the automatic linear solver choice (setSolver's linear: 0).
// Run from this folder:  ../raylib-miniscript bench_solver.ms [case ...] [--solvers 2,4,0]
//
// Each case is meshed afresh for each solver (linear 2: sparse LU, 4: tiles,
// 0: automatic), then timed in DC (a bias continuation) and in a transient
// (an input ramp, then a hold).  Prints the mesh size and shape (cells,
// columns, rows), the times, and the solver's counts.

import "designfile"
import "design3d"

VDD = 40

// The coarse mesh tests_designs.ms uses.
coarse = {"hEdgeX": 1, "hSurf": 0.5, "hJunc": 2, "hmaxOx": 3, "hmaxZ": 6}

fromFile = function(name, opts=null)
	return designfile.load(file.child(file.child(file.curdir, "designs"), name + ".design")).toDesign3.meshColumns(opts)
end function

floatAllBut = function(dev, driven)
	for nm in dev.nodes.indexes
		if driven.indexOf(nm) == null then dev.setFloating nm
	end for
end function

// A case: make (returns the device), dc (biases, in order), ramp (node,
// from, to), and the nodes to drive.
cases = {}
order = []
add = function(name, make, driven, dc, ramp)
	cases[name] = {"make": @make, "driven": driven, "dc": dc, "ramp": ramp}
	order.push name
end function

mosDC = [{"drain": 20}, {"gate": 24}]
add "nmos", function; return fromFile("nmos"); end function, ["source", "gate", "drain", "body"], mosDC, ["gate", 24, 0]
add "npn", function; return fromFile("npn"); end function, ["emitter", "base", "collector"], [{"collector": 30}, {"base": 18}], ["base", 18, 10]
add "nmos_cols", function; return design3d.designMOSFET("n", 8, 8).meshColumns; end function, ["source", "gate", "drain", "body"], mosDC, ["gate", 24, 0]
add "nmos_tensor", function; return design3d.designMOSFET("n", 8, 8).mesh; end function, ["source", "gate", "drain", "body"], mosDC, ["gate", 24, 0]
add "diode_p", function; return fromFile("diode_p"); end function, ["anode", "cathode", "sub"], [{"cathode": 30}, {"anode": 40}], ["anode", 40, 20]
add "pmos", function; return fromFile("pmos"); end function, ["source", "gate", "drain", "body", "sub"], [{"source": VDD, "body": VDD, "gate": VDD, "drain": 20}, {"gate": 16}], ["gate", 16, 40]
add "inv_array_cols", function; return design3d.designInverterArray(1, 1).meshColumns; end function, ["vdd", "gnd", "in"], [{"vdd": VDD}], ["in", 0, 40]
add "inverter", function; return fromFile("inverter"); end function, ["vdd", "gnd", "a"], [{"vdd": VDD}], ["a", 0, 40]
add "inv_array_tensor", function; return design3d.meshInverterArray(design3d.designInverterArray(1, 1), null); end function, ["vdd", "gnd", "in"], [{"vdd": VDD}], ["in", 0, 40]
add "nand2", function; return fromFile("nand2"); end function, ["vdd", "gnd", "a", "b"], [{"vdd": VDD, "b": VDD}], ["a", 0, 40]
add "and2", function; return fromFile("and2"); end function, ["vdd", "gnd", "a", "b"], [{"vdd": VDD, "b": VDD}], ["a", 0, 40]
// the same designs on tests_designs.ms's coarse mesh
add "diode_p_c", function; return fromFile("diode_p", coarse); end function, ["anode", "cathode", "sub"], [{"cathode": 30}, {"anode": 40}], ["anode", 40, 20]
add "pmos_c", function; return fromFile("pmos", coarse); end function, ["source", "gate", "drain", "body", "sub"], [{"source": VDD, "body": VDD, "gate": VDD, "drain": 20}, {"gate": 16}], ["gate", 16, 40]
add "inverter_c", function; return fromFile("inverter", coarse); end function, ["vdd", "gnd", "a"], [{"vdd": VDD}], ["a", 0, 40]
add "nand2_c", function; return fromFile("nand2", coarse); end function, ["vdd", "gnd", "a", "b"], [{"vdd": VDD, "b": VDD}], ["a", 0, 40]
// cropped-style designs (2 LD margins) of other sizes
add "nmos_w16_cols", function; return design3d.designMOSFET("n", 8, 16).meshColumns; end function, ["source", "gate", "drain", "body"], mosDC, ["gate", 24, 0]
add "inv_row2_cols", function; return design3d.designInverterArray(2, 1).meshColumns; end function, ["vdd", "gnd", "in"], [{"vdd": VDD}], ["in", 0, 40]

solvers = [2, 4]
names = order
args = shellArgs[1:]
picked = []
i = 0
while i < args.len
	if args[i] == "--solvers" and i + 1 < args.len then
		solvers = []
		for s in args[i + 1].split(",")
			solvers.push s.val
		end for
		i += 1
	else
		picked.push args[i]
	end if
	i += 1
end while
if picked.len > 0 then names = picked

label = {0: "auto", 2: "LU", 4: "tiles"}
for name in names
	c = cases[name]
	for lin in solvers
		mk = c.make
		dev = mk
		so = {"tol": 1e-6, "reuse": 0.5}
		if lin != 0 then so.linear = lin
		semisim.setSolver dev.handle, so
		floatAllBut dev, c.driven
		ncol = 0
		if dev.hasIndex("ncol") then ncol = dev.ncol
		t0 = time
		ok = true
		for b in c.dc
			dev.solveDC b
		end for
		tdc = time - t0
		st = semisim.status(dev.handle)
		n0 = st.newtonTotal; f0 = st.factorCount
		r = c.ramp
		t0 = time
		for k in range(1, 10)
			dev.setBias r[0], r[1] + (r[2] - r[1]) * k / 10
			if not dev.step(4) then ok = false
		end for
		for k in range(1, 5)
			if not dev.step(20) then ok = false
		end for
		ttr = time - t0
		st = semisim.status(dev.handle)
		s = (name + "                ")[:17] + (label[lin] + "     ")[:6]
		s += (dev.N + " cells      ")[:13] + (ncol + " cols    ")[:11] + (dev.hz.len + " rows ")[:8]
		s += "DC " + (str(round(tdc, 2)) + "s       ")[:8] + "transient " + (str(round(ttr, 2)) + "s       ")[:8]
		s += " (" + st.solver + "; newton " + n0 + "+" + (st.newtonTotal - n0) + ", factors " + f0 + "+" + (st.factorCount - f0) + ", tFactor " + round(st.tFactor, 2) + ", tSolve " + round(st.tSolve, 2) + ")"
		if not ok then s += "  STEP FAILED"
		print s
	end for
end for
