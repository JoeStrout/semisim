// make_designs.ms -- write the example designs in designs/ (see designs/README.md).
// Run from this folder:  ../raylib-miniscript make_designs.ms [name ...]
//
// Each design is drawn here with layout.ms (its standard layer stack and
// cell-row router) and written as a design file.  With names, writes only
// those.

import "layout"
box = @layout.box
contact = @layout.contact
pin = @layout.pin
SIZE = layout.SIZE

designs = {}      // name -> function returning a DesignFile
order = []
add = function(name, f)
	designs[name] = @f
	order.push name
end function

// Device-scale drawing: boxes relative to an origin chosen so that a device
// of size w x h sits in the middle of the volume.
Dev = {}
Dev.make = function(df, w, h)
	d = new Dev
	d.df = df
	d.ox = floor((SIZE - w) / 2); d.oy = floor((SIZE - h) / 2)
	return d
end function
Dev.box = function(x0, x1, y0, y1, slots, code)
	box self.df, self.ox + x0, self.ox + x1, self.oy + y0, self.oy + y1, slots, code
end function
Dev.contact = function(x0, x1, y0, y1)
	contact self.df, self.ox + x0, self.ox + x1, self.oy + y0, self.oy + y1
end function
Dev.pin = function(name, x0, x1, y0, y1, slot="poly")
	pin self.df, name, self.ox + x0, self.ox + x1, self.oy + y0, self.oy + y1, slot
end function

//----------------------------------------------------------------------
// Transistors

// MOSFET, L = 8, W = 8: source x 0-8, channel 8-16, drain 16-24; active
// y 0-8; gate poly 7-17.  The PMOS sits in an N-well with a body tap; its
// P+ regions are 16 LD from the well's edges (the well, doped 1, depletes
// about 8 LD in from each side at 40 VT, so 10 punches through).
mosfet = function(kind)
	if kind == "n" then
		df = layout.newDesign("NMOS transistor, L = 8, W = 8", 4, "body")
		d = Dev.make(df, 24, 8)
		sd = "N"; gate = "g"
	else
		df = layout.newDesign("PMOS transistor in an N-well, L = 8, W = 8", 4, "sub")
		d = Dev.make(df, 24, 8)
		d.box -16, 40, -16, 22, ["si1", "si2"], "n"
		d.box 0, 24, 12, 16, "si1", "N"
		d.contact 1, 23, 13, 15
		d.pin "body", 1, 23, 13, 15
		sd = "P"; gate = "G"
	end if
	d.box 0, 8, 0, 8, "si1", sd
	d.box 16, 24, 0, 8, "si1", sd
	d.box 7, 17, 0, 8, "poly", gate
	d.contact 2, 6, 2, 6
	d.contact 18, 22, 2, 6
	d.pin "source", 2, 6, 2, 6
	d.pin "gate", 7, 17, 0, 8
	d.pin "drain", 18, 22, 2, 6
	return df
end function
add "nmos", function; return mosfet("n"); end function
add "pmos", function; return mosfet("p"); end function

// Vertical bipolar transistor: emitter (heavily doped, 12 x 12) in si1, base
// in si1 + si2 (a base 10 LD thick under the emitter), collector in si3,
// contacted by the base layer.  The base contact is a heavily doped strip
// beside the emitter.
bipolar = function(kind)
	if kind == "npn" then
		fills = {"si1": "p", "si2": "p", "si3": "n"}
		em = "N"; bc = "P"; title = "NPN bipolar transistor (vertical)"
	else
		fills = {"si1": "n", "si2": "n", "si3": "p"}
		em = "P"; bc = "N"; title = "PNP bipolar transistor (vertical)"
	end if
	df = layout.newDesign(title, 4, "collector", fills)
	d = Dev.make(df, 20, 12)
	d.box 0, 12, 0, 12, "si1", em
	d.contact 2, 10, 2, 10
	d.pin "emitter", 2, 10, 2, 10
	d.box 16, 20, 0, 12, "si1", bc
	d.contact 17, 19, 1, 11
	d.pin "base", 17, 19, 1, 11
	return df
end function
add "npn", function; return bipolar("npn"); end function
add "pnp", function; return bipolar("pnp"); end function

// N-channel JFET: a heavily doped N channel 4 wide (y) and 16 long (x),
// between heavily doped P gates on both sides; the P substrate beneath is
// the back gate, tied to the gate by the base layer.  The channel pinches
// off at a gate bias of roughly -12 VT.
add "njfet", function
	df = layout.newDesign("N-channel JFET (lateral, gates on both sides)", 4, "gate")
	d = Dev.make(df, 32, 18)
	// y: lower gate 0-5, channel 5-9, upper gate 9-14; pads 1-13
	d.box 0, 8, 1, 13, "si1", "N"
	d.box 24, 32, 1, 13, "si1", "N"
	d.box 8, 24, 5, 9, "si1", "N"
	d.box 10, 22, 0, 5, "si1", "P"
	d.box 10, 22, 9, 14, "si1", "P"
	d.contact 2, 6, 3, 11
	d.contact 26, 30, 3, 11
	d.contact 12, 20, 1, 3
	d.contact 12, 20, 11, 13
	d.pin "source", 2, 6, 3, 11
	d.pin "drain", 26, 30, 3, 11
	d.pin "gate", 12, 20, 1, 3
	d.pin "gate", 12, 20, 11, 13
	return df
end function

//----------------------------------------------------------------------
// Resistors

// A lightly doped N-well bar, 64 x 16, contacted through N+ at each end.
add "resistor_nwell", function
	df = layout.newDesign("N-well resistor, 64 x 16", 4, "body")
	d = Dev.make(df, 64, 16)
	d.box 0, 64, 0, 16, ["si1", "si2"], "n"
	d.box 2, 10, 2, 14, "si1", "N"
	d.box 54, 62, 2, 14, "si1", "N"
	d.contact 4, 8, 4, 12
	d.contact 56, 60, 4, 12
	d.pin "a", 4, 8, 4, 12
	d.pin "b", 56, 60, 4, 12
	return df
end function

// A heavily doped N strip, 40 x 4, between two contact pads.
add "resistor_nplus", function
	df = layout.newDesign("N+ diffusion resistor, 40 x 4", 4, "body")
	d = Dev.make(df, 56, 8)
	d.box 0, 8, 0, 8, "si1", "N"
	d.box 48, 56, 0, 8, "si1", "N"
	d.box 8, 48, 2, 6, "si1", "N"
	d.contact 2, 6, 2, 6
	d.contact 50, 54, 2, 6
	d.pin "a", 2, 6, 2, 6
	d.pin "b", 50, 54, 2, 6
	return df
end function

//----------------------------------------------------------------------
// Capacitors

// MOS capacitor: an N+ poly plate 24 x 24 on the gate oxide over the P body.
add "capacitor_mos", function
	df = layout.newDesign("MOS capacitor, 24 x 24 on gate oxide", 4, "body")
	d = Dev.make(df, 24, 24)
	d.box 0, 24, 0, 24, "poly", "g"
	d.pin "gate", 0, 24, 0, 24
	return df
end function

// Metal-insulator-metal: metal-1 and metal-2 plates, 32 x 32, 2 LD of oxide
// apart (ild2).
add "capacitor_mim", function
	df = layout.newDesign("Metal-insulator-metal capacitor, 32 x 32", 0, "body")
	d = Dev.make(df, 32, 32)
	d.box 0, 32, 0, 32, "m2", "m"
	d.box 0, 32, 0, 32, "m1", "m"
	d.pin "top", 0, 32, 0, 32, "m2"
	d.pin "bottom", 0, 32, 0, 32, "m1"
	return df
end function

//----------------------------------------------------------------------
// Diodes

// N+ / P: an N+ region 16 x 16 in the P substrate.  The base is the anode.
add "diode_n", function
	df = layout.newDesign("Diode: N+ in the P substrate", 4, "anode")
	d = Dev.make(df, 16, 16)
	d.box 0, 16, 0, 16, "si1", "N"
	d.contact 2, 14, 2, 14
	d.pin "cathode", 2, 14, 2, 14
	return df
end function

// P+ / N-well: a P+ region 16 x 16 in an N-well, which is the cathode
// (through an N+ tap).  The base contacts the P substrate.
add "diode_p", function
	df = layout.newDesign("Diode: P+ in an N-well", 4, "sub")
	d = Dev.make(df, 16, 24)
	d.box -16, 32, -16, 30, ["si1", "si2"], "n"
	d.box 0, 16, 0, 16, "si1", "P"
	d.contact 2, 14, 2, 14
	d.pin "anode", 2, 14, 2, 14
	d.box 0, 16, 20, 24, "si1", "N"
	d.contact 1, 15, 21, 23
	d.pin "cathode", 1, 15, 21, 23
	return df
end function

//----------------------------------------------------------------------
// Logic: CMOS cell rows (layout.cellRow).  Each list is [sd, gate, sd, ...].
row = function(title, segs, pins)
	return layout.cellRow(title, {"segments": segs, "pins": pins})
end function
inv = function(a, y)
	return {"n": ["gnd", a, y], "p": ["vdd", a, y]}
end function
nand2 = function(a, b, y)
	return {"n": ["gnd", a, null, b, y], "p": ["vdd", a, y, b, "vdd"]}
end function
nor2 = function(a, b, y)
	return {"n": [y, a, "gnd", b, y], "p": ["vdd", a, null, b, y]}
end function
// two inverters sharing their source: a -> b, b -> c
inv2 = function(a, b, c)
	return {"n": [b, a, "gnd", b, c], "p": [b, a, "vdd", b, c]}
end function

add "inverter", function
	return row("CMOS inverter", [inv("a", "y")], ["a", "y"])
end function
add "buffer", function
	return row("CMOS buffer (two inverters)", [inv2("a", "ab", "y")], ["a", "y"])
end function
add "nand2", function
	return row("CMOS 2-input NAND", [nand2("a", "b", "y")], ["a", "b", "y"])
end function
add "nor2", function
	return row("CMOS 2-input NOR", [nor2("a", "b", "y")], ["a", "b", "y"])
end function
add "and2", function
	return row("CMOS 2-input AND (NAND + inverter)", [nand2("a", "b", "yb"), inv("yb", "y")], ["a", "b", "y"])
end function
add "or2", function
	return row("CMOS 2-input OR (NOR + inverter)", [nor2("a", "b", "yb"), inv("yb", "y")], ["a", "b", "y"])
end function
add "nand3", function
	seg = {"n": ["gnd", "a", null, "b", null, "c", "y"], "p": ["vdd", "a", "y", "b", "vdd", "c", "y"]}
	return row("CMOS 3-input NAND", [seg], ["a", "b", "c", "y"])
end function
add "nor3", function
	seg = {"n": ["y", "a", "gnd", "b", "y", "c", "gnd"], "p": ["vdd", "a", null, "b", null, "c", "y"]}
	return row("CMOS 3-input NOR", [seg], ["a", "b", "c", "y"])
end function
add "xor2", function
	segs = [nand2("a", "b", "n1"), nand2("a", "n1", "n2"), nand2("n1", "b", "n3"), nand2("n2", "n3", "y")]
	return row("XOR from four NANDs", segs, ["a", "b", "y"])
end function

// Transmission gate: an NMOS and a PMOS in parallel, gates on en and enb.
add "tgate", function
	seg = {"n": ["a", "en", "y"], "p": ["a", "enb", "y"]}
	return row("CMOS transmission gate", [seg], ["a", "en", "enb", "y"])
end function

// SR latch: two cross-coupled NORs.  q = nor(r, qb), qb = nor(s, q).
add "sr_latch", function
	segs = [nor2("r", "qb", "q"), nor2("s", "q", "qb")]
	return row("SR latch (cross-coupled NORs)", segs, ["s", "r", "q", "qb"])
end function

// D latch, transparent while en is high: en -> enb; a transmission gate
// passes d to x while en is high, another closes the loop from q while it
// is low; x -> qb -> q.  The second gate's PMOS takes en from its own track
// (en'), joined to en by a jumper.
add "d_latch", function
	segs = [inv("en", "enb"),
	  {"n": ["d", "en", "x", "enb", "q"], "p": ["d", "enb", "x", "en'", "q"]},
	  {"jumper": ["en", "en'"]},
	  inv2("x", "qb", "q")]
	return row("D latch (transmission gates), transparent while en is high", segs, ["d", "en", "q", "qb"])
end function

// D flip-flop, positive edge: a master latch (transparent while clk is low)
// then a slave (transparent while clk is high), each two transmission gates
// and two inverters.  NMOS gates take clk and clkb, PMOS gates clk' and
// clkb' (jumpers join them).
add "d_flipflop", function
	segs = [inv("clk", "clkb"),
	  {"jumper": ["clk", "clk'"]},
	  {"n": ["d", "clkb", "x1", "clk", "y1"], "p": ["d", "clk'", "x1", "clkb'", "y1"]},
	  {"jumper": ["clkb", "clkb'"]},
	  inv2("x1", "m", "y1"),
	  {"n": ["m", "clk", "x2", "clkb", "qb"], "p": ["m", "clkb'", "x2", "clk'", "qb"]},
	  inv2("x2", "q", "qb")]
	return row("D flip-flop (master-slave), positive edge", segs, ["d", "clk", "q", "qb"])
end function

// Ring oscillator: three inverters in a loop.
add "ring_oscillator", function
	segs = [inv("n0", "n1"), inv("n1", "n2"), inv("n2", "n0")]
	return row("Ring oscillator, three inverters", segs, ["n0", "n1", "n2"])
end function

//----------------------------------------------------------------------
names = order
args = shellArgs[1:]
if args.len > 0 then names = args

dir = file.child(file.curdir, "designs")
if not file.exists(dir) then file.makedir dir
for name in names
	if not designs.hasIndex(name) then
		print "no design " + name
		continue
	end if
	f = designs[name]
	df = f
	if df == null then
		print "FAILED: " + name
		continue
	end if
	lines = df.format
	bytes = 0
	for s in lines
		bytes += s.len + 1
	end for
	df.save file.child(dir, name + ".design")
	b = df.bounds
	print name + ": " + (b[1] - b[0]) + " x " + (b[3] - b[2]) + ", " + df.usedSlots.len + " layers, " + lines.len + " lines, " + bytes + " bytes"
end for
