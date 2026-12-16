// dumpjac.ms -- write Newton Jacobians from 3D devices, for the solver
// benchmark in bench/.  Run from this folder:
//   ../raylib-miniscript dumpjac.ms [folder] [case ...]
// folder defaults to bench/dumps; cases are nmos8, inv4 and inv8 (default all).
// Each case writes <folder>/<case>_K.bin (format: Device::DumpJacobian in
// ../plugins/semisim/engine.cpp).  Uses the exact banded solver, so inv8
// needs a few GB of memory and some minutes.

import "design3d"
semi3d = design3d.semi3d
semi2d = semi3d.semi2d

args = shellArgs[1:]
folder = "bench/dumps"
if args and args[0].indexOf("/") != null then folder = args.pull
cases = args
if not cases then cases = ["nmos8", "inv4", "inv8"]
if not file.exists(folder) then file.makedir folder

t0 = time
note = function(s)
	print "  [" + round(time - t0, 1) + " s] " + s
end function

dump = function(d, name, count=1)
	semisim.setSolver d.handle, {"dumpPath": file.child(folder, name), "dumpCount": count}
end function

size = function(d)
	s = d.size
	return d.hx.len + "x" + d.hy.len + "x" + d.hz.len + " = " + s.cells + " cells, half-bandwidth " + s.band
end function

// The default-mesh NMOS, L = 8, W = 8, at an on-state continuation step
// (three Jacobians: the first Newton iterations from gate 24 to 28).
if cases.indexOf("nmos8") != null then
	d = design3d.designMOSFET("n", 8, 8).mesh
	print "nmos8: " + size(d)
	semisim.setSolver d.handle, {"tol": 1e-6}
	d.solveDC {"gate": -8, "drain": 20}
	note "off"
	d.solveDC {"gate": 24}
	note "on, Id " + d.terminalCurrent("drain")
	dump d, "nmos8", 3
	d.solveDC {"gate": 28}
	note "dumped"
end if

// The CMOS inverter, extruded n cells deep, output floating, mid-switch:
// the first Jacobian of the time step that takes the input to 20.
inverter = function(name, hy)
	inv2 = semi2d.makeInverter(12)
	d = semi3d.extrude(inv2, hy).build
	print name + ": " + size(d)
	semisim.setSolver d.handle, {"tol": 1e-6}
	d.setFloating "out"
	d.solveDC {"vdd": 40}
	note "DC"
	for i in range(1, 4)
		d.setBias "in", 4 * i
		d.step 4
	end for
	note "in " + d.nodes["in"].v + ", out " + d.nodes.out.v
	d.setBias "in", 20
	dump d, name, 2
	d.step 4
	note "dumped; out " + d.nodes.out.v
end function
if cases.indexOf("inv4") != null then inverter "inv4", [1, 2, 2, 1]
if cases.indexOf("inv8") != null then inverter "inv8", [1, 1.5, 2, 2, 2, 2, 1.5, 1]
