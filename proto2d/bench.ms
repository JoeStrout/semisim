// bench.ms -- speed against fidelity for solver and mesh shortcuts.
// Run from this folder:  ../raylib-miniscript bench.ms [config ...]
//
// Each configuration (a map of solver settings, mesh choices and time-step
// policy; see configs below) runs the same scenarios, and the key numbers are
// compared with the first configuration (the exact baseline):
//   NMOS (L = 16):  drain current at Vd = 40 for Vg = 8, 16, 40 (on), 0 (off);
//                   time for an Id-Vg sweep (Vg 0..40 by 2, Vd = 40)
//   CMOS inverter:  DC transfer (Vin 0..40 by 2): switching threshold Vm, peak
//                   gain (2 VT steps), output rails, static supply current;
//                   switching transient: times the output crosses VDD/2
// Times are wall-clock seconds for the native engine.

import "semi2d"
import "design2d"
params = semi2d.params

fmt = function(x, places=4)
	if x == null then return "-"
	if x == 0 then return "0"
	if abs(x) >= 1e5 or abs(x) < 1e-3 then
		e = floor(log(abs(x)))
		return str(round(x / 10^e, places)) + "e" + e
	end if
	return str(round(x, places))
end function

pad = function(s, w=10)
	s = str(s)
	if s.len >= w then return s + " "
	return s + " " * (w - s.len)
end function

VDD = 40

// Configurations.  Keys: solver (map for semisim.setSolver), dx (column width),
// rowScale (multiplies the silicon row heights), dt0 / dtMax / grow (time steps:
// first step, largest step, growth factor per step once the input ramp ends).
base = {"solver": {"tol": 1e-8, "reuse": 0}, "unit": null, "mesh": null, "ref": "baseline", "dx": 0.5, "rowScale": 1, "dt0": 0.25, "dtMax": 20, "grow": 1.25}
configs = {}
configs.baseline = {}
configs.tol5 = {"solver": {"tol": 1e-5}}
configs.tol3 = {"solver": {"tol": 1e-3}}
configs.reuse = {"solver": {"reuse": 0.5}}
configs.reuse5 = {"solver": {"tol": 1e-5, "reuse": 0.5}}
configs.reuse3 = {"solver": {"tol": 1e-3, "reuse": 0.5}}
configs.bigdt = {"dt0": 0.5, "dtMax": 100, "grow": 1.5}
configs.cheap = {"solver": {"tol": 1e-3, "reuse": 0.5}, "dt0": 0.5, "dtMax": 100, "grow": 1.5}
configs.reuse8 = {"solver": {"tol": 1e-3, "reuse": 0.8}, "dt0": 0.5, "dtMax": 100, "grow": 1.5}
configs.hugedt = {"solver": {"tol": 1e-3, "reuse": 0.5}, "dt0": 1, "dtMax": 400, "grow": 2}
configs.dx1 = {"dx": 1}
configs.rows2 = {"rowScale": 2}
configs.coarse = {"dx": 1, "rowScale": 2}
configs.coarse4 = {"dx": 1, "rowScale": 4}
configs.coarseCheap = {"solver": {"tol": 1e-3, "reuse": 0.5}, "dt0": 0.5, "dtMax": 100, "grow": 1.5, "dx": 1, "rowScale": 2}
configs.deep2 = {"rowScale": [1, 2]}
configs.deep4 = {"rowScale": [1, 4]}
configs.mixed = {"dx": 1, "rowScale": [1, 4]}
configs.mixedCheap = {"solver": {"tol": 1e-3, "reuse": 0.5}, "dt0": 0.5, "dtMax": 100, "grow": 1.5, "dx": 1, "rowScale": [1, 4]}
// Designs meshed by design2d (unit: design grid in LD; mesh: options for
// design2d's mesher; ref: the configuration to compare with)
fine = design2d.meshFine
cheapSolver = {"tol": 1e-3, "reuse": 0.5}
configs.fine1 = {"unit": 1, "mesh": fine}
configs.auto1 = {"unit": 1, "ref": "fine1"}
configs.auto1merge = {"unit": 1, "mesh": {"hmaxX": 2}, "ref": "fine1"}
configs.fine2 = {"unit": 2, "mesh": fine, "ref": "fine1"}
configs.auto2 = {"unit": 2, "ref": "fine2"}
configs.auto1cheap = {"unit": 1, "ref": "fine1", "solver": cheapSolver, "dt0": 0.5, "dtMax": 100, "grow": 1.5}
configs.auto2cheap = {"unit": 2, "ref": "fine2", "solver": cheapSolver, "dt0": 0.5, "dtMax": 100, "grow": 1.5}
configs.auto1g5 = {"unit": 1, "ref": "fine1", "mesh": {"grow": 0.5}}
configs.auto1coarse = {"unit": 1, "ref": "fine1", "mesh": {"hEdgeX": 1, "hSurf": 0.5, "hJunc": 1}}
// Gummel iteration on the default design mesh, compared with Newton on the same mesh
configs.gum = {"unit": 1, "ref": "auto1", "solver": {"gummel": 1, "gummelRelax": 1}}
configs.gum5 = {"unit": 1, "ref": "auto1", "solver": {"gummel": 1, "gummelRelax": 1, "tol": 1e-5}}
configs.gum3 = {"unit": 1, "ref": "auto1", "solver": {"gummel": 1, "gummelRelax": 1, "tol": 1e-3}}
configs.gum3in3 = {"unit": 1, "ref": "auto1", "solver": {"gummel": 1, "gummelRelax": 1, "tol": 1e-3, "gummelInner": 3}}
configs.gumCheap = {"unit": 1, "ref": "auto1", "solver": {"gummel": 1, "gummelRelax": 1, "tol": 1e-3}, "dt0": 0.5, "dtMax": 100, "grow": 1.5}
configs.auto1t1 = {"unit": 1, "ref": "auto1", "solver": {"threads": 1}}
configs.auto1cheapT1 = {"unit": 1, "ref": "auto1", "solver": {"tol": 1e-3, "reuse": 0.5, "threads": 1}, "dt0": 0.5, "dtMax": 100, "grow": 1.5}
order = ["baseline", "tol5", "tol3", "reuse", "reuse5", "reuse3", "bigdt", "cheap", "reuse8", "hugedt",
  "dx1", "rows2", "coarse", "coarse4", "coarseCheap", "deep2", "deep4", "mixed", "mixedCheap",
  "fine1", "auto1", "auto1merge", "fine2", "auto2", "auto1cheap", "auto2cheap", "auto1coarse", "auto1g5"]

// a config's full settings: base, overridden by its own entries
settings = function(name)
	s = {}
	for k in base.indexes
		s[k] = base[k]
	end for
	c = configs[name]
	for k in c.indexes
		if k == "solver" then
			sv = {}
			for j in base.solver.indexes
				sv[j] = base.solver[j]
			end for
			for j in c.solver.indexes
				sv[j] = c.solver[j]
			end for
			s.solver = sv
		else
			s[k] = c[k]
		end if
	end for
	return s
end function

counts = function(d)
	st = semisim.status(d.handle)
	return [st.iterCount, st.factorCount]
end function

runNMOS = function(s)
	r = {}
	t = time
	if s.unit then
		d = design2d.designMOSFET("n", 16, s.unit).mesh(s.mesh)
	else
		d = semi2d.makeMOSFET("n", 16, 0.5, s.dx, s.rowScale)
	end if
	r.tBuild = time - t
	semisim.setSolver d.handle, s.solver
	t = time
	d.solveDC {"drain": VDD, "gate": 0}
	r.off = d.terminalCurrent("drain")
	for vg in range(2, VDD, 2)
		d.solveDC {"gate": vg}
		if vg == 8 then r.id8 = d.terminalCurrent("drain")
		if vg == 16 then r.id16 = d.terminalCurrent("drain")
	end for
	r.on = d.terminalCurrent("drain")
	r.tSweep = time - t
	r.counts = counts(d)
	r.cells = d.N
	return r
end function

runInverter = function(s)
	r = {}
	t = time
	if s.unit then
		inv = design2d.meshInverter(design2d.designInverter(12, s.unit), s.mesh)
	else
		inv = semi2d.makeInverter(12, 10, 3, 14, 0.5, s.dx, s.rowScale)
	end if
	r.tBuild = time - t
	semisim.setSolver inv.handle, s.solver
	r.cells = inv.N

	// power up: ramp the supply over 4 time units, then let it settle (DC
	// continuation of the supply alone can fail at coarse meshes: with both
	// transistors off, the floating output is barely determined)
	t = time
	dt = 0.25
	while inv.time < 1e4
		v = VDD * (inv.time + dt) / 4
		if v > VDD then v = VDD
		inv.setBias "vdd", v
		if not inv.step(dt) then break
		if inv.time >= 4 then dt *= 1.5
	end while
	r.tPower = time - t

	// DC transfer
	t = time
	inv.solveDC {"in": 0}
	vout = {}; idd = {}
	for vin in range(0, VDD, 2)
		inv.solveDC {"in": vin}
		vout[vin] = inv.nodes.out.v
		idd[vin] = inv.terminalCurrent("vdd")
	end for
	r.tDC = time - t
	r.high = vout[0]; r.low = vout[VDD]
	r.static = idd[0]
	r.gain = 0; r.vm = null
	for vin in range(2, VDD, 2)
		g = (vout[vin-2] - vout[vin]) / 2
		if g > r.gain then r.gain = g
		if r.vm == null and vout[vin] < VDD/2 then
			r.vm = vin - 2 * (VDD/2 - vout[vin]) / (vout[vin-2] - vout[vin])
		end if
	end for
	r.dcCounts = counts(inv)

	// switching transient (as in tests_cmos.ms, with the config's step policy)
	inv.solveDC {"in": 0}
	c0 = counts(inv)
	t = time
	r.steps = 0
	for edge in ["fall", "rise"]
		if edge == "fall" then
			v0 = 0; v1 = VDD
		else
			v0 = VDD; v1 = 0
		end if
		tStart = inv.time
		dt = s.dt0
		cross = null
		prevOut = inv.nodes.out.v
		while inv.time - tStart < 2000
			te = inv.time + dt - tStart
			f = te / 2; if f > 1 then f = 1
			inv.setBias "in", v0 + (v1 - v0) * f
			if not inv.step(dt) then break
			r.steps += 1
			out = inv.nodes.out.v
			if cross == null and (out - VDD/2) * (prevOut - VDD/2) <= 0 then
				cross = inv.time - dt * (out - VDD/2) / (out - prevOut) - tStart
			end if
			if te > 2 then
				if abs(out - prevOut) < 1e-4 then break
				if dt < s.dtMax then dt = dt * s.grow
				if dt > s.dtMax then dt = s.dtMax
			end if
			prevOut = out
		end while
		r[edge] = cross
	end for
	r.tTran = time - t
	c = counts(inv)
	r.tranCounts = [c[0] - c0[0], c[1] - c0[1]]
	st = semisim.status(inv.handle)
	r.split = [st.tAssemble, st.tFactor, st.tSolve]
	return r
end function

// relative difference, as a percentage string
rel = function(x, ref)
	if x == null or ref == null then return "-"
	if ref == 0 then return fmt(x)
	return fmt(100 * (x - ref) / abs(ref), 2) + "%"
end function

names = shellArgs[1:]
want = []
for a in names
	if configs.hasIndex(a) then want.push a
end for
if not want then want = order
if want[0] != "baseline" then want.insert 0, "baseline"
// run each configuration's reference first
i = 0
while i < want.len
	r = settings(want[i]).ref
	if want.indexOf(r) == null then
		want.insert i, r
	else
		i += 1
	end if
end while

results = {}
for name in want
	s = settings(name)
	results[name] = {"nmos": runNMOS(s), "inv": runInverter(s), "ref": s.ref}
	print "ran " + name
end for

ref = results.baseline
print
print "NMOS (" + ref.nmos.cells + " cells at baseline): sweep time, and current errors against the baseline"
print pad("config", 12) + pad("cells") + pad("sweep s") + pad("its/fact", 12) + pad("Id(8)") + pad("Id(16)") + pad("Id(40)") + pad("off")
for name in want
	r = results[name].nmos
	q = results[results[name].ref].nmos
	print pad(name, 12) + pad(r.cells) + pad(fmt(r.tSweep, 3)) + pad(r.counts[0] + "/" + r.counts[1], 12) +
	  pad(rel(r.id8, q.id8)) + pad(rel(r.id16, q.id16)) + pad(rel(r.on, q.on)) + pad(rel(r.off, q.off)) + results[name].ref
end for
print "  baseline: Id(8) = " + fmt(ref.nmos.id8) + ", Id(16) = " + fmt(ref.nmos.id16) + ", Id(40) = " + fmt(ref.nmos.on) + ", off = " + fmt(ref.nmos.off)

print
print "Inverter DC transfer (" + ref.inv.cells + " cells at baseline)"
print pad("config", 12) + pad("cells") + pad("power s") + pad("DC s") + pad("its/fact", 12) + pad("Vm") + pad("gain") + pad("high") + pad("low") + pad("static")
for name in want
	r = results[name].inv
	print pad(name, 12) + pad(r.cells) + pad(fmt(r.tPower, 3)) + pad(fmt(r.tDC, 3)) + pad(r.dcCounts[0] + "/" + r.dcCounts[1], 12) +
	  pad(fmt(r.vm)) + pad(fmt(r.gain)) + pad(fmt(r.high)) + pad(fmt(r.low)) + pad(rel(r.static, results[results[name].ref].inv.static))
end for

print
print "Inverter switching transient"
print pad("config", 12) + pad("tran s") + pad("steps") + pad("its/fact", 12) + pad("fall") + pad("rise") + pad("build s") + "assemble/factor/solve s (DC + transient)"
for name in want
	r = results[name].inv
	print pad(name, 12) + pad(fmt(r.tTran, 3)) + pad(r.steps) + pad(r.tranCounts[0] + "/" + r.tranCounts[1], 12) +
	  pad(fmt(r.fall)) + pad(fmt(r.rise)) + pad(fmt(r.tBuild, 3)) + fmt(r.split[0], 2) + " / " + fmt(r.split[1], 2) + " / " + fmt(r.split[2], 2)
end for
