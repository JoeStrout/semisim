// layout.ms -- layouts for the designs in designs/ (make_designs.ms writes them).
//
// Every design uses one process: a standard stack in fixed slots of the
// 256 x 256 x 32 volume (slot 0 the top), unit 1 LD.  Slots a design doesn't
// need are left unused; 10 and below are never used.
//
//   slot  name  thickness  holds
//    0    m2    1          metal 2 (horizontal routing tracks)
//    1    ild2  2          oxide; vias (m) from metal 1 to metal 2
//    2    m1    1          metal 1 (rails, vertical wires, plates)
//    3    ild1  3          oxide; contacts (m) from metal 1 down to poly and
//                          to the contacts at the poly level
//    4    poly  1          oxide; gates (g, G) and contacts (m)
//    5    gox   0.5        gate oxide; contacts (m)
//    6    si1   4          silicon: wells, source/drain, emitters, taps
//    7    si2   10         silicon: N-well (si1 + si2), bipolar base
//    8    si3   10         silicon
//    9    base  1          metal: the substrate (or collector) contact
//
// Metal 1 is 4.5 LD above the silicon (gate oxide + poly level + ild1), so
// that a wire at VDD doesn't invert the field beneath it.
//
// Devices (discrete components) use slots 4-9; terminals sit on their
// contacts at the poly level.  Logic uses metal: see cellRow.

import "designfile"

SLOT = {"m2": 0, "ild2": 1, "m1": 2, "ild1": 3, "poly": 4, "gox": 5, "si1": 6, "si2": 7, "si3": 8, "base": 9}
STACK = [["m2", 1, "o"], ["ild2", 2, "o"], ["m1", 1, "o"], ["ild1", 3, "o"], ["poly", 1, "o"], ["gox", 0.5, "o"], ["si1", 4, "p"], ["si2", 10, "p"], ["si3", 10, "p"], ["base", 1, "m"]]
SIZE = 256

// A new design in the standard volume with the stack's slots from firstSlot
// down (each filled with its usual material, or as fills overrides), and
// the base named baseName.
newDesign = function(title, firstSlot=4, baseName="body", fills=null)
	df = designfile.make(SIZE, SIZE, 32, 1)
	df.title = title
	for z in range(firstSlot, 9)
		s = STACK[z]
		f = s[2]
		if fills != null and fills.hasIndex(s[0]) then f = fills[s[0]]
		df.addLayer z, s[1], f, s[0]
	end for
	if baseName != null then df.addTerminal baseName, 0, 0, SLOT.base
	return df
end function

// Paint box [x0, x1) x [y0, y1) in the named slots (a name or a list).
box = function(df, x0, x1, y0, y1, slots, code)
	if slots isa string then slots = [slots]
	for s in slots
		df.fillBox x0, x1, y0, y1, SLOT[s], code
	end for
end function

// A contact from the silicon up to the poly level (and through ild1 to
// metal 1, with toM1).
contact = function(df, x0, x1, y0, y1, toM1=false)
	box df, x0, x1, y0, y1, ["gox", "poly"], "m"
	if toM1 then box df, x0, x1, y0, y1, "ild1", "m"
end function

// A terminal at the middle of box [x0, x1) x [y0, y1) in slot s.
pin = function(df, name, x0, x1, y0, y1, s)
	df.addTerminal name, floor((x0 + x1 - 1) / 2), floor((y0 + y1 - 1) / 2), SLOT[s]
end function

//----------------------------------------------------------------------
// Cell rows: CMOS logic as one row of transistors, NMOS below (y small),
// PMOS above in an N-well, wired automatically.
//
// spec.segments is a list of diffusion segments, left to right, each
//   {"n": [...], "p": [...]}: the NMOS and PMOS strips, aligned by column.
//   A list alternates source/drain nets (even indexes) and gate nets (odd),
//   starting and ending with a source/drain: [sd, gate, sd, gate, sd].  A
//   source/drain net of null has no contact (an internal node of a series
//   stack).  "gnd" (NMOS) and "vdd" (PMOS) connect to the rails.  Either
//   list may be null or shorter than the other.
// or {"jumper": [netA, netB]}: a vertical wire between two segments, joining
//   two names for one net (each gets its own track: see below).
// spec.pins: the nets that get terminals (inputs and outputs).
//
// Geometry (LD), y from the row's bottom: gnd rail (metal 1) 0-3; NMOS
// active 6-14 (W = 8); routing channel from 16, a track every 4; PMOS active
// pa..pa+8 (W = 8), in an N-well from pa-16 to the top, pa at least 16 above
// the NMOS; N+ well tap and vdd rail (metal 1) pa+12..pa+16; top pa+18.
// Along x, each column is 8 wide: source/drain 8, gate L = 8 (poly 10,
// overlapping each side by 1).  Segments are 10 apart; the row (and so the
// N-well) has 16 at each end.
//
// The 16s (ROW.wellMargin, nGap, margin) matter: the N-well is doped only 1,
// and at VDD = 40 VT its junction with the substrate depletes about 8 LD into
// it, and a P+ region's about 7 more.  With 10, holes punch through the well
// from the PMOS sources to the substrate: an inverter's supply current with
// its input low was 26 (its NMOS's on-current is about 40), and its high
// output 37.2.  With 16, 0.02 and 39.99.
//
// Wiring: every source/drain and gate contact on a signal net gets a
// vertical metal-1 strip (4 wide).  A net with one strip needs nothing more;
// a net with several gets a horizontal metal-2 track across them, with a
// via on each strip: NMOS strips run up to the track, PMOS strips down to
// it, and a strip with both an NMOS and a PMOS contact of the net runs the
// whole way.  Where a column has an NMOS contact on net A and a PMOS contact
// on net B, A's track must be below B's.  Tracks are assigned by the
// constrained left-edge algorithm; a cycle in those constraints (transmission
// gates driven by both a clock and its inverse) is broken by giving a net
// two names joined by a jumper: e.g. "clk" for NMOS gates and "clk'" for
// PMOS gates.

ROW = {"nA": 6, "W": 8, "track0": 16, "pitch": 4, "tw": 2, "gap": 10, "margin": 16, "col": 8, "wellMargin": 16, "nGap": 16}

// Lay the row out: returns a map with the placements, tracks and sizes (no
// painting).  Null on error (printed).
planRow = function(spec)
	plan = {"segs": [], "jumpers": [], "entries": {}}
	x = ROW.margin
	prevDiff = false
	for seg in spec.segments
		if seg.hasIndex("jumper") then
			// in the middle of the gap after the previous segment
			plan.jumpers.push {"x": x + 3, "nets": seg.jumper}
			x += ROW.gap
			prevDiff = false
			continue
		end if
		if prevDiff then x += ROW.gap
		n = null; p = null
		if seg.hasIndex("n") then n = seg.n
		if seg.hasIndex("p") then p = seg.p
		ncols = 0
		if n != null then ncols = n.len
		if p != null and p.len > ncols then ncols = p.len
		if ncols % 2 == 0 then
			print "planRow: a strip must have an odd length"
			return null
		end if
		plan.segs.push {"x": x, "n": n, "p": p, "ncols": ncols}
		x += ncols * ROW.col
		prevDiff = true
	end for
	plan.width = x + ROW.margin

	// strips: per net, a list of {sx, side}
	nets = {}
	addEntry = function(net, sx, side)
		if not nets.hasIndex(net) then nets[net] = []
		nets[net].push {"sx": sx, "side": side}
	end function
	constraints = []    // [below, above]
	for s in plan.segs
		for i in range(0, s.ncols - 1)
			cx = s.x + i * ROW.col
			nn = null; pn = null
			if s.n != null and i < s.n.len then nn = s.n[i]
			if s.p != null and i < s.p.len then pn = s.p[i]
			if nn == "vdd" or pn == "gnd" then
				print "planRow: vdd on an NMOS or gnd on a PMOS"
				return null
			end if
			if i % 2 == 1 and ((s.n != null and i < s.n.len and nn == null) or (s.p != null and i < s.p.len and pn == null)) then
				print "planRow: a gate needs a net"
				return null
			end if
			if nn == "gnd" then nn = null
			if pn == "vdd" then pn = null
			if nn != null and nn == pn then
				addEntry nn, cx + 2, "both"
			else
				if nn != null then addEntry nn, cx + 2, "n"
				if pn != null then addEntry pn, cx + 2, "p"
				if nn != null and pn != null then constraints.push [nn, pn]
			end if
		end for
	end for
	for j in plan.jumpers
		addEntry j.nets[0], j.x, "jumper"
		addEntry j.nets[1], j.x, "jumper"
	end for
	plan.nets = nets

	// tracks: nets with more than one strip
	tracked = []
	for net in nets.indexes
		if nets[net].len > 1 then tracked.push net
	end for
	ivs = {}
	for net in tracked
		lo = 1e9; hi = -1e9
		for e in nets[net]
			if e.sx < lo then lo = e.sx
			if e.sx + 4 > hi then hi = e.sx + 4
		end for
		ivs[net] = [lo, hi]
	end for
	below = {}     // net -> nets that must be below it
	for net in tracked
		below[net] = []
	end for
	for c in constraints
		if ivs.hasIndex(c[0]) and ivs.hasIndex(c[1]) then below[c[1]].push c[0]
	end for
	tracked.sort
	order = []
	for net in tracked
		order.push [ivs[net][0], net]
	end for
	order.sort 0
	track = {}
	t = 0
	while track.len < tracked.len
		lastHi = -1e9
		placedHere = []
		for o in order
			net = o[1]
			if track.hasIndex(net) then continue
			iv = ivs[net]
			if iv[0] < lastHi + 2 then continue
			ok = true
			for b in below[net]
				if not track.hasIndex(b) or track[b] == t then
					ok = false
					break
				end if
			end for
			if not ok then continue
			placedHere.push net
			lastHi = iv[1]
		end for
		if placedHere.len == 0 then
			print "planRow: the track constraints have a cycle; use a jumper"
			return null
		end if
		for net in placedHere
			track[net] = t
		end for
		t += 1
	end while
	plan.ntracks = t
	plan.trackY = {}
	for net in track.indexes
		plan.trackY[net] = ROW.track0 + ROW.pitch * track[net]
	end for
	plan.pa = ROW.nA + ROW.W + ROW.nGap + ROW.wellMargin
	if ROW.track0 + ROW.pitch * t + 2 > plan.pa then plan.pa = ROW.track0 + ROW.pitch * t + 2
	plan.height = plan.pa + 18
	return plan
end function

// Paint a cell row into df with its bottom-left corner at (x0, y0).
paintRow = function(df, plan, x0, y0, pins)
	pa = y0 + plan.pa
	nA = y0 + ROW.nA; nB = nA + ROW.W
	pA = pa; pB = pa + ROW.W
	W = plan.width
	// N-well with tap, and the rails
	box df, x0, x0 + W, pa - ROW.wellMargin, y0 + plan.height, ["si1", "si2"], "n"
	box df, x0, x0 + W, pa + 12, pa + 16, "si1", "N"
	contact df, x0 + 1, x0 + W - 1, pa + 13, pa + 15, true
	box df, x0, x0 + W, pa + 12, pa + 16, "m1", "m"
	box df, x0, x0 + W, y0, y0 + 3, "m1", "m"
	df.addTerminal "vdd", x0 + 1, pa + 13, SLOT.m1
	df.addTerminal "gnd", x0 + 1, y0 + 1, SLOT.m1

	// transistors
	for s in plan.segs
		for side in ["n", "p"]
			lst = s[side]
			if lst == null then continue
			if side == "n" then
				a = nA; b = nB; dcode = "N"; pcode = "g"
			else
				a = pA; b = pB; dcode = "P"; pcode = "G"
			end if
			for i in lst.indexes
				cx = x0 + s.x + i * ROW.col
				net = lst[i]
				if i % 2 == 0 then
					box df, cx, cx + 8, a, b, "si1", dcode
					if net != null then contact df, cx + 2, cx + 6, a + 2, a + 6, true
					if net == "gnd" then box df, cx + 2, cx + 6, y0, a + 6, "m1", "m"
					if net == "vdd" then box df, cx + 2, cx + 6, a + 2, pa + 16, "m1", "m"
				else
					box df, cx - 1, cx + 9, a, b, "poly", pcode
					box df, cx + 2, cx + 6, a + 2, a + 6, "ild1", "m"
				end if
			end for
		end for
	end for

	// strips, vias and tracks
	for net in plan.nets.indexes
		ty = null
		if plan.trackY.hasIndex(net) then ty = y0 + plan.trackY[net]
		lo = 1e9; hi = -1e9
		for e in plan.nets[net]
			sx = x0 + e.sx
			if e.side == "both" then
				ya = nA + 2; yb = pA + 6
			else if e.side == "n" then
				ya = nA + 2; yb = nA + 6
				if ty != null then yb = ty + ROW.tw
			else if e.side == "p" then
				ya = pA + 2; yb = pA + 6
				if ty != null then ya = ty
			else
				// jumper: from its own track to the other name's
				ya = ty; yb = ty + ROW.tw
				for j in plan.jumpers
					if j.x + x0 != sx then continue
					for other in j.nets
						oy = y0 + plan.trackY[other]
						if oy < ya then ya = oy
						if oy + ROW.tw > yb then yb = oy + ROW.tw
					end for
				end for
			end if
			box df, sx, sx + 4, ya, yb, "m1", "m"
			if ty != null then box df, sx, sx + 4, ty, ty + ROW.tw, "ild2", "m"
			if sx < lo then lo = sx
			if sx + 4 > hi then hi = sx + 4
		end for
		if ty != null then box df, lo, hi, ty, ty + ROW.tw, "m2", "m"
	end for

	// pins: on the net's first strip, at its contact (or track)
	for name in pins
		e = plan.nets[name][0]
		sx = x0 + e.sx
		if e.side == "p" then
			y = pA + 3
		else if e.side == "jumper" then
			y = y0 + plan.trackY[name]
		else
			y = nA + 3
		end if
		df.addTerminal name, sx + 1, y, SLOT.m1
	end for
end function

// A design holding one cell row, centered in the volume.  Uses metal 2 only
// if some net needs a track.
cellRow = function(title, spec)
	plan = planRow(spec)
	if plan == null then return null
	firstSlot = SLOT.m1
	if plan.ntracks > 0 then firstSlot = SLOT.m2
	df = newDesign(title, firstSlot, "gnd")
	if plan.width > SIZE or plan.height > SIZE then
		print "cellRow: " + title + " is " + plan.width + " x " + plan.height + ", larger than the volume"
		return null
	end if
	x0 = floor((SIZE - plan.width) / 2); y0 = floor((SIZE - plan.height) / 2)
	paintRow df, plan, x0, y0, spec.pins
	df.rowPlan = plan
	return df
end function
