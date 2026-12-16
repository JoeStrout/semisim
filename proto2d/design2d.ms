// design2d.ms -- device designs on a coarse grid, and an automatic mesher.
//
// A design is what a player would draw: a stack of layers (top to bottom), each
// with its own thickness, crossed with a lateral grid of columns of equal width
// (the design unit, in LD).  Each design cell (layer, column) holds a material
// ("si", "ox", "vac" or "metal"), net doping, node name (metal) and work-function
// offset.  Thin features such as the gate oxide are layers, so they need no
// fine grid to draw.
//
// mesh turns a design into a semi2d Device on a tensor-product mesh:
//   columns: every column boundary where any layer changes is kept as a mesh
//     line, and the cells grade from hEdgeX there up to hmaxX away from it
//     (default: the unit, so design columns are only subdivided; a larger
//     hmaxX merges identical design columns);
//   rows: every layer boundary is kept; inside a silicon layer the rows grade
//     from hSurf at a boundary with a dielectric (the surface, where the
//     inversion layer forms), hJunc at a doping change, or hContact at metal
//     (null: no refinement), up to hmaxZ.  Other
//     layers grade only to their maximum (hmaxOx), and a layer that is all
//     metal gets a single row.
// Grading: the local cell size is h0 + grow * (distance from the edge), capped
// at the maximum, and cells are placed so that each holds about one cell size
// (equidistribution), so sizes change smoothly and every interval is filled
// exactly.

import "semi2d"
params = semi2d.params
ln = @semi2d.ln

meshDefaults = {"hEdgeX": 0.5, "hmaxX": null, "hSurf": 0.25, "hJunc": 1, "hContact": null, "hmaxZ": 4, "hmaxOx": 1, "grow": 0.3}
// About as fine as semi2d's hand-made MOS meshes (the reference for comparisons)
meshFine = {"hEdgeX": 0.5, "hmaxX": 0.5, "hSurf": 0.25, "hJunc": 0.25, "hContact": 0.25, "hmaxZ": 2, "hmaxOx": 0.5, "grow": 0.15}

//----------------------------------------------------------------------
Design = {}

// cols columns of width unit; layers is a list of [name, thickness], top first.
Design.make = function(cols, unit, layers)
	d = new Design
	d.cols = cols; d.unit = unit; d.width = cols * unit
	d.layers = []; d.layerIndex = {}
	for ly in layers
		d.layerIndex[ly[0]] = d.layers.len
		d.layers.push {"name": ly[0], "thickness": ly[1],
		  "mat": ["vac"] * cols, "C": [0] * cols, "node": [null] * cols, "wf": [0] * cols}
	end for
	return d
end function

// Paint columns from x0 to x1 (LD, multiples of the unit) in the named layer
// (or list of layer names).
Design.paint = function(x0, x1, layers, material, doping=0, node=null, offset=0)
	if layers isa string then layers = [layers]
	c0 = round(x0 / self.unit); c1 = round(x1 / self.unit)
	if abs(c0 * self.unit - x0) > 1e-9 or abs(c1 * self.unit - x1) > 1e-9 then
		print "design: x = " + x0 + " .. " + x1 + " is not on the " + self.unit + " LD grid; rounded"
	end if
	for name in layers
		ly = self.layers[self.layerIndex[name]]
		for c in range(c0, c1 - 1, 1)
			ly.mat[c] = material
			if material == "si" then ly.C[c] = doping else ly.C[c] = 0
			if material == "metal" then
				ly.node[c] = node; ly.wf[c] = offset
			else
				ly.node[c] = null; ly.wf[c] = 0
			end if
		end for
	end for
	return self
end function

// A string that differs between design cells that differ
Design.cellKey = function(ly, c)
	return ly.mat[c] + "|" + ly.C[c] + "|" + ly.node[c] + "|" + ly.wf[c]
end function

// Sizes filling an interval of length len: local size min(hmax, h0 + grow*x,
// h1 + grow*(len-x)), where h0 or h1 null means no refinement at that end.
gradeInterval = function(len, h0, h1, hmax, grow)
	samples = 400
	dxs = len / samples
	G = [0]
	for i in range(1, samples)
		x = (i - 0.5) * dxs
		t = hmax
		if h0 != null and h0 + grow * x < t then t = h0 + grow * x
		if h1 != null and h1 + grow * (len - x) < t then t = h1 + grow * (len - x)
		G.push G[-1] + dxs / t
	end for
	n = ceil(G[-1] - 1e-6)
	if n < 1 then n = 1
	xs = [0]; j = 0
	for k in range(1, n - 1, 1)
		g = k * G[-1] / n
		while G[j+1] < g
			j += 1
		end while
		xs.push (j + (g - G[j]) / (G[j+1] - G[j])) * dxs
	end for
	xs.push len
	sizes = []
	for k in range(1, n)
		sizes.push xs[k] - xs[k-1]
	end for
	return sizes
end function

// Make the semi2d Device (and build it).  opts overrides meshDefaults.
Design.mesh = function(opts=null)
	o = {}
	for k in meshDefaults.indexes
		o[k] = meshDefaults[k]
	end for
	if opts != null then
		for k in opts.indexes
			o[k] = opts[k]
		end for
	end if

	if o.hmaxX == null then o.hmaxX = self.unit

	// columns: break where any layer changes
	breaks = [0]
	for c in range(1, self.cols - 1, 1)
		for ly in self.layers
			if self.cellKey(ly, c) != self.cellKey(ly, c - 1) then
				breaks.push c
				break
			end if
		end for
	end for
	breaks.push self.cols
	hx = []; colOf = []
	for i in range(1, breaks.len - 1, 1)
		h0 = null; h1 = null
		if breaks[i-1] > 0 then h0 = o.hEdgeX
		if breaks[i] < self.cols then h1 = o.hEdgeX
		hx += gradeInterval((breaks[i] - breaks[i-1]) * self.unit, h0, h1, o.hmaxX, o.grow)
	end for

	// rows: grade each layer from its boundaries
	hz = []; layerOf = []
	nL = self.layers.len
	for i in range(0, nL - 1)
		ly = self.layers[i]
		hasSi = false; allMetal = true
		for c in range(0, self.cols - 1)
			if ly.mat[c] == "si" then hasSi = true
			if ly.mat[c] != "metal" then allMetal = false
		end for
		if allMetal then
			sizes = [ly.thickness]
		else if not hasSi then
			sizes = gradeInterval(ly.thickness, null, null, o.hmaxOx, o.grow)
		else
			ends = []
			for other in [i - 1, i + 1]
				h = null
				if other >= 0 and other < nL then
					nb = self.layers[other]
					for c in range(0, self.cols - 1)
						if ly.mat[c] != "si" then continue
						e = null
						if nb.mat[c] == "metal" then
							e = o.hContact
						else if nb.mat[c] != "si" then
							e = o.hSurf
						else if nb.C[c] != ly.C[c] then
							e = o.hJunc
						end if
						if e != null and (h == null or e < h) then h = e
					end for
				end if
				ends.push h
			end for
			sizes = gradeInterval(ly.thickness, ends[0], ends[1], o.hmaxZ, o.grow)
		end if
		hz += sizes
		layerOf += [i] * sizes.len
	end for

	// paint the device from the design cells (by cell centers)
	d = semi2d.Device.make(hx, hz)
	for ix in range(0, d.Nx - 1)
		c = floor(d.cx[ix] / self.unit)
		for iz in range(0, d.Nz - 1)
			ly = self.layers[layerOf[iz]]
			k = ix * d.Nz + iz
			d.mat[k] = ly.mat[c]; d.C[k] = ly.C[c]; d.node[k] = ly.node[c]; d.wf[k] = ly.wf[c]
		end for
	end for
	d.title = self.title
	d.design = self
	return d.build
end function

//----------------------------------------------------------------------
// Designs matching semi2d's MOSFET and inverter.  On a unit coarser than 1 LD,
// the 1 LD details (contact insets, gate overlap) round up to the unit.

PLUS = semi2d.PLUS
JUNCTION = semi2d.JUNCTION

// Layers: top (gate electrodes and contacts, in oxide), gate oxide, silicon in
// three layers (source/drain wells to JUNCTION, the N-well to 14, and the
// rest to 24), and the body contact.
mosLayers = function(tox=0.5)
	return [["top", 1], ["gox", tox], ["si1", JUNCTION], ["si2", 10], ["si3", 10], ["base", 1]]
end function

Design.snap = function(x)
	return ceil(x / self.unit - 1e-9) * self.unit
end function

mosBase = function(width, bodyDoping, unit, tox, bodyName)
	d = Design.make(round(width / unit), unit, mosLayers(tox))
	d.paint 0, d.width, ["top", "gox"], "ox"
	d.paint 0, d.width, ["si1", "si2", "si3"], "si", bodyDoping
	d.paint 0, d.width, "base", "metal", 0, bodyName
	return d
end function

// As semi2d.paintMOSFET: wells x0 .. x0+well and after a gap L, contacts on
// them, gate over the channel overlapping each well by 1 LD (or the unit).
paintMOSFET = function(d, x0, kind, L, leftName, gateName, rightName, well)
	if kind == "n" then sgn = 1 else sgn = -1
	inset = d.snap(1); inner = d.snap(3); overlap = d.snap(1)
	xr = x0 + well + L
	d.paint x0, x0 + well, "si1", "si", sgn * PLUS
	d.paint xr, xr + well, "si1", "si", sgn * PLUS
	d.paint x0 + inset, x0 + well - inner, ["top", "gox"], "metal", 0, leftName
	d.paint xr + inner, xr + well - inset, ["top", "gox"], "metal", 0, rightName
	d.paint x0 + well - overlap, xr + overlap, "top", "metal", 0, gateName, sgn * ln(PLUS / params.ni)
end function

designMOSFET = function(kind="n", L=16, unit=1, tox=0.5)
	if kind == "n" then sgn = 1 else sgn = -1
	margin = 2; well = 10
	d = mosBase(margin + well + L + well + margin, -sgn, unit, tox, "body")
	paintMOSFET d, margin, kind, L, "source", "gate", "drain", well
	d.title = kind.upper + "MOS design, L = " + L + ", unit " + unit + " LD"
	return d
end function

// An inverter's layout, from its left edge: NMOS (source on the left), a gap,
// the N-well holding the PMOS (source on the right) and its VDD tap.
inverterLayout = function(L, unit, gap)
	lay = {"margin": 2, "well": 8}
	lay.inset = ceil(1 / unit - 1e-9) * unit
	lay.tap = 4; if 2 * lay.inset + unit > lay.tap then lay.tap = 2 * lay.inset + unit
	lay.xn = lay.margin
	lay.xw = lay.xn + lay.well + L + lay.well + gap
	lay.xp = lay.xw + gap
	lay.xt = lay.xp + lay.well + L + lay.well + 2
	lay.width = lay.xt + lay.tap + lay.margin
	return lay
end function

// Paint an inverter (layout lay) at x0, with gates on net inName and drains on
// outName; the N-well runs to the layout's right edge.
paintInverter = function(d, x0, L, lay, nwell, inName, outName)
	d.paint x0 + lay.xw, x0 + lay.width, ["si1", "si2"], "si", nwell
	paintMOSFET d, x0 + lay.xn, "n", L, "gnd", inName, outName, lay.well
	paintMOSFET d, x0 + lay.xp, "p", L, outName, inName, "vdd", lay.well
	xt = x0 + lay.xt
	d.paint xt, xt + lay.tap, "si1", "si", PLUS
	d.paint xt + lay.inset, xt + lay.tap - lay.inset, ["top", "gox"], "metal", 0, "vdd"
end function

designInverter = function(L=12, unit=1, gap=10, nwell=3, wellDepth=14, tox=0.5)
	lay = inverterLayout(L, unit, gap)
	d = mosBase(lay.width, -1, unit, tox, "gnd")
	if wellDepth != JUNCTION + 10 then print "designInverter: the N-well depth is fixed by the layers (14)"
	paintInverter d, 0, L, lay, nwell, "in", "out"
	d.title = "CMOS inverter design, L = " + L + ", unit " + unit + " LD"
	return d
end function

// Mesh an inverter design and float its output, as semi2d.makeInverter does.
meshInverter = function(design, opts=null)
	d = design.mesh(opts)
	if d != null then d.setFloating "out"
	return d
end function

// A ring oscillator: an odd number of inverters side by side on one substrate,
// stage k driving net "n(k+1)" from its input "nk", and the last stage driving
// "n0".  Each N-well is followed by a gap of P substrate (the same gap as
// between an NMOS and its N-well), so the next stage's NMOS source is not
// punched through to VDD.  Nets are labels, as everywhere in a slice: the wires
// between stages are ideal, so each stage's load is the next stage's gates
// (and its own drains).
designRing = function(stages=3, L=12, unit=1, gap=10, nwell=3, tox=0.5)
	lay = inverterLayout(L, unit, gap)
	pitch = lay.width + gap
	d = mosBase(stages * pitch - gap, -1, unit, tox, "gnd")
	for k in range(0, stages - 1)
		paintInverter d, k * pitch, L, lay, nwell, "n" + k, "n" + ((k + 1) % stages)
	end for
	d.stages = stages
	d.title = stages + "-stage ring oscillator design, L = " + L + ", unit " + unit + " LD"
	return d
end function

// Mesh a ring design with all its stage nets floating.
meshRing = function(design, opts=null)
	d = design.mesh(opts)
	if d == null then return null
	for k in range(0, design.stages - 1)
		d.setFloating "n" + k
	end for
	d.stages = design.stages
	return d
end function
