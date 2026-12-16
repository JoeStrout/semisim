// ring.ms -- a ring oscillator (milestone 7): an odd number of CMOS inverters
// in a loop, all on one substrate, simulated as one device.
// Run from this folder:  ../raylib-miniscript ring.ms [options]
//   --stages N   number of inverters (odd; default 3)
//   --unit U     design grid in LD (default 1)
//   --periods P  periods to measure after startup (default 4)
//   --dv V       target change of the fastest node per time step, VT (default 1)
//   --exact      Newton to 1e-8 with fresh factorizations (default: 1e-3, reuse)
//   --nokick     power up with every node floating (no startup perturbation)
//   --plot       print the node voltages as a strip chart
// Imported (as tests_ring.ms does), it only defines runRing.
//
// Nothing in the engine knows about the loop: the stage nets are floating
// nodes, each touching the drains of one stage and the gates of the next.
//
// Startup: n0 is held at 0 while the supply ramps up, so the ring powers up in
// a definite but inconsistent state (n1 high, n2 low, ..., and n0 low although
// the last stage drives it high).  Releasing n0 starts the oscillation at full
// swing.

import "semi2d"
import "design2d"
params = semi2d.params

VDD = 40

max = function(a, b)
	if a > b then return a
	return b
end function
min = function(a, b)
	if a < b then return a
	return b
end function

fmt = function(x, places=4)
	if x == null then return "-"
	if x == 0 then return "0"
	if abs(x) >= 1e5 or abs(x) < 1e-3 then
		e = floor(log(abs(x)))
		return str(round(x / 10^e, places)) + "e" + e
	end if
	return str(round(x, places))
end function

avg = function(xs)
	if not xs then return null
	return xs.sum / xs.len
end function

ringDefaults = {"stages": 3, "unit": 1, "L": 12, "periods": 4, "dv": 1, "exact": false, "kick": true, "tMax": 50000}

// Build, power up and run a ring; returns a map of results:
//   ring (the device), cells, tPower (s)
//   rises: times n0 rose through VDD/2 (time 0 = release); periods
//   crossings: [time, stage, direction] for every node crossing VDD/2
//   trace: [time, v0, v1, ...] after every step
//   fall, rise: average stage delays over the last period (input crossing to
//     output crossing, by the output's direction)
//   lo, hi: node voltage extremes over the last period
//   qVdd, qGnd: charge through the supply and ground terminals over the last period
//   steps, tRun (s), iterations, factorizations (after the release)
runRing = function(o=null)
	opt = {}
	for k in ringDefaults.indexes
		opt[k] = ringDefaults[k]
	end for
	if o != null then
		for k in o.indexes
			opt[k] = o[k]
		end for
	end if
	S = opt.stages
	nets = []
	for k in range(0, S - 1)
		nets.push "n" + k
	end for
	r = {"opt": opt}

	ring = design2d.meshRing(design2d.designRing(S, opt.L, opt.unit))
	r.ring = ring; r.cells = ring.N
	if opt.exact then
		semisim.setSolver ring.handle, {"tol": 1e-8, "reuse": 0}
	else
		semisim.setSolver ring.handle, {"tol": 1e-3, "reuse": 0.5}
	end if

	// power up: ramp the supply over 4 time units, then settle
	t0 = time
	if opt.kick then ring.setDriven "n0", 0
	dt = 0.25
	while ring.time < 2000
		v = VDD * (ring.time + dt) / 4
		if v > VDD then v = VDD
		ring.setBias "vdd", v
		if not ring.step(dt) then return null
		if ring.time >= 4 then dt *= 1.5
	end while
	r.tPower = time - t0
	r.powered = []
	for name in nets
		r.powered.push ring.nodes[name].v
	end for

	// release n0 and run; steps adapt so the fastest node moves about opt.dv
	if opt.kick then ring.setFloating "n0"
	volts = function
		result = []
		for name in nets
			result.push ring.nodes[name].v
		end for
		return result
	end function
	tRel = ring.time
	st0 = semisim.status(ring.handle)
	t0 = time
	dt = 0.5; dtMin = 0.05; dtMax = 20
	prev = volts
	r.rises = []; r.crossings = []; r.trace = [[0] + prev]
	qv = 0; qg = 0; qvAt = []; qgAt = []
	r.steps = 0
	while r.rises.len < opt.periods + 2 and ring.time - tRel < opt.tMax
		if not ring.step(dt) then break
		r.steps += 1
		t = ring.time - tRel
		v = volts
		qv += dt * ring.terminalCurrent("vdd")
		qg += dt * ring.terminalCurrent("gnd")
		for k in range(0, S - 1)
			if (v[k] - VDD/2) * (prev[k] - VDD/2) < 0 then
				tc = t - dt * (v[k] - VDD/2) / (v[k] - prev[k])
				r.crossings.push [tc, k, sign(v[k] - prev[k])]
				if k == 0 and v[k] > prev[k] then
					r.rises.push tc
					qvAt.push qv; qgAt.push qg
				end if
			end if
		end for
		r.trace.push [t] + v
		dvMax = 0
		for k in range(0, S - 1)
			dvMax = max(dvMax, abs(v[k] - prev[k]))
		end for
		prev = v
		f = 1.5
		if dvMax > 0 then f = min(1.5, max(0.5, opt.dv / dvMax))
		dt = min(dtMax, max(dtMin, dt * f))
	end while
	r.tRun = time - t0
	st = semisim.status(ring.handle)
	r.iterations = st.iterCount - st0.iterCount
	r.factorizations = st.factorCount - st0.factorCount
	r.final = prev
	r.tEnd = ring.time - tRel
	if r.rises.len < 2 then return r

	r.periods = []
	for i in range(1, r.rises.len - 1)
		r.periods.push r.rises[i] - r.rises[i-1]
	end for
	r.period = r.periods[-1]
	last = r.rises[-2]
	falls = []; rises = []
	for c in r.crossings
		if c[0] < last then continue
		nk = (c[1] + 1) % S
		for c2 in r.crossings
			if c2[1] != nk or c2[0] <= c[0] then continue
			if c2[2] < 0 then falls.push c2[0] - c[0] else rises.push c2[0] - c[0]
			break
		end for
	end for
	r.fall = avg(falls); r.rise = avg(rises)
	r.lo = VDD; r.hi = 0
	for row in r.trace
		if row[0] < last then continue
		for k in range(1, S)
			r.lo = min(r.lo, row[k]); r.hi = max(r.hi, row[k])
		end for
	end for
	r.qVdd = qvAt[-1] - qvAt[-2]
	r.qGnd = qgAt[-1] - qgAt[-2]
	return r
end function

// Node voltages as a strip chart, from time t0, one line every dt.
plotRing = function(r, t0=0, dt=null)
	S = r.opt.stages
	if dt == null then dt = r.period / 16
	print "node voltages (columns 0 .. " + VDD + " VT; the digits are the stage nets n0, n1, ...)"
	width = 60
	tNext = t0
	for row in r.trace
		if row[0] < tNext then continue
		tNext = row[0] + dt
		line = [" "] * (width + 1)
		line[width/2] = ":"
		for k in range(0, S - 1)
			x = round(row[k+1] / VDD * width)
			line[min(width, max(0, x))] = str(k)
		end for
		print ("      " + round(row[0]))[-6:] + " |" + line.join("") + "|"
	end for
end function

//----------------------------------------------------------------------
if locals == globals then
	o = {"plot": false}
	args = shellArgs[1:]
	i = 0
	while i < args.len
		a = args[i]
		if a == "--exact" then
			o.exact = true
		else if a == "--nokick" then
			o.kick = false
		else if a == "--plot" then
			o.plot = true
		else if a[:2] == "--" and ringDefaults.hasIndex(a[2:]) and i + 1 < args.len then
			o[a[2:]] = val(args[i+1])
			i += 1
		else
			print "ring.ms: unknown option " + a
		end if
		i += 1
	end while
	S = ringDefaults.stages
	if o.hasIndex("stages") then S = o.stages
	if S % 2 == 0 or S < 3 then
		print "ring.ms: the number of stages must be odd and at least 3"
		exit
	end if

	t0 = time
	r = runRing(o)
	if r == null then
		print "power-up failed"
		exit
	end if
	print r.ring.title + ": " + r.cells + " cells (" + r.ring.Nx + " x " + r.ring.Nz + ")"
	s = "powered up in " + fmt(r.tPower, 3) + " s:"
	for k in range(0, S - 1)
		s += "  n" + k + " = " + fmt(r.powered[k], 3)
	end for
	print s
	if r.rises.len < 2 then
		s = "no oscillation: n0 rose " + r.rises.len + " time(s) by t = " + fmt(r.tEnd) + "; final"
		for k in range(0, S - 1)
			s += "  n" + k + " = " + fmt(r.final[k], 3)
		end for
		print s
		exit
	end if
	s = "periods:"
	for p in r.periods
		s += " " + fmt(p, 2)
	end for
	print s
	print "period " + fmt(r.period, 2) + " time units; T / 2N = " + fmt(r.period / (2 * S), 3)
	print "stage delay: output falling " + fmt(r.fall, 3) + ", rising " + fmt(r.rise, 3) + " (last period)"
	print "swing: " + fmt(r.lo, 3) + " to " + fmt(r.hi, 3) + " VT (VDD = " + VDD + ")"
	print "charge per period: " + fmt(r.qVdd) + " from the supply, " + fmt(r.qGnd) + " from ground; average supply current " + fmt(r.qVdd / r.period)
	print "simulated " + fmt(r.tEnd, 1) + " time units in " + r.steps + " steps: " + fmt(r.tRun, 3) + " s, " +
	  r.iterations + " Newton iterations, " + r.factorizations + " factorizations"
	if o.plot then
		print
		plotRing r, r.rises[-2] - r.period
	end if
end if
