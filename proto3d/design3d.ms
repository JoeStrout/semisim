// design3d.ms -- 3D device designs on a coarse grid, and an automatic mesher.
//
// The 3D form of ../proto2d/design2d.ms.  A design is a stack of layers (top
// to bottom), each with its own thickness, crossed with a lateral grid of
// cols x rows square design cells (the design unit, in LD): x across, y back.
// Each design cell (layer, column, row) holds a material, net doping, node
// name (metal) and work-function offset.
//
// mesh turns a design into a semi3d Device on a tensor-product mesh, by
// design2d's rules applied to each axis:
//   x (and y): every column (row) boundary where anything changes, in any
//     layer and any row (column), is a mesh plane; cells grade from hEdgeX
//     (hEdgeY) there up to hmaxX (hmaxY);
//   z: every layer boundary is kept; silicon layers grade from their surfaces,
//     junctions and contacts (looking at every design cell), as in design2d.
// hEdgeY and hmaxY default to the x values.  A tensor mesh carries every fine
// plane across the whole device, so a small feature refines a whole slab; this
// is the price of the banded exact solver, for now.

if env.MS_IMPORT_PATH.indexOf("proto2d") == null then
	env.MS_IMPORT_PATH += ":$MS_SCRIPT_DIR/../proto2d:$MS_SCRIPT_DIR/../proto1d"
end if
import "semi3d"
import "design2d"

params = semi3d.params
ln = @semi3d.ln
gradeInterval = @design2d.gradeInterval
PLUS = design2d.PLUS
JUNCTION = design2d.JUNCTION

meshDefaults = {}
for k in design2d.meshDefaults.indexes
	meshDefaults[k] = design2d.meshDefaults[k]
end for
meshDefaults.hEdgeY = null      // null: hEdgeX
meshDefaults.hmaxY = null       // null: hmaxX

//----------------------------------------------------------------------
Design3 = {}

// cols x rows design cells of side unit; layers is a list of [name,
// thickness], top first.  Design cell k = ix*rows + iy.
Design3.make = function(cols, rows, unit, layers)
	d = new Design3
	d.cols = cols; d.rows = rows; d.unit = unit
	d.width = cols * unit; d.length = rows * unit
	K = cols * rows
	d.layers = []; d.layerIndex = {}
	for ly in layers
		d.layerIndex[ly[0]] = d.layers.len
		d.layers.push {"name": ly[0], "thickness": ly[1],
		  "mat": ["vac"] * K, "C": [0] * K, "node": [null] * K, "wf": [0] * K}
	end for
	return d
end function

Design3.snap = function(x)
	return ceil(x / self.unit - 1e-9) * self.unit
end function

// Design-cell index range of [a, b] (LD, multiples of the unit).
Design3.span = function(a, b)
	c0 = round(a / self.unit); c1 = round(b / self.unit)
	if abs(c0 * self.unit - a) > 1e-9 or abs(c1 * self.unit - b) > 1e-9 then
		print "design: " + a + " .. " + b + " is not on the " + self.unit + " LD grid; rounded"
	end if
	return range(c0, c1 - 1, 1)
end function

// Paint the rectangle [x0, x1] x [y0, y1] (LD) in the named layer (or list of
// layer names).
Design3.paint = function(x0, x1, y0, y1, layers, material, doping=0, node=null, offset=0)
	if layers isa string then layers = [layers]
	if material != "si" then doping = 0
	if material != "metal" then
		node = null; offset = 0
	end if
	ys = self.span(y0, y1)
	for name in layers
		ly = self.layers[self.layerIndex[name]]
		for ix in self.span(x0, x1)
			for iy in ys
				k = ix * self.rows + iy
				ly.mat[k] = material; ly.C[k] = doping
				ly.node[k] = node; ly.wf[k] = offset
			end for
		end for
	end for
	return self
end function

// A 3D design made by extruding a design2d design through rows design rows.
extrude = function(d2, rows)
	names = []
	for ly in d2.layers
		names.push [ly.name, ly.thickness]
	end for
	d = Design3.make(d2.cols, rows, d2.unit, names)
	for i in d2.layers.indexes
		a = d2.layers[i]; b = d.layers[i]
		for ix in range(0, d2.cols - 1)
			for iy in range(0, rows - 1)
				k = ix * rows + iy
				b.mat[k] = a.mat[ix]; b.C[k] = a.C[ix]; b.node[k] = a.node[ix]; b.wf[k] = a.wf[ix]
			end for
		end for
	end for
	if d2.hasIndex("title") then d.title = d2.title + ", extruded " + rows * d2.unit
	return d
end function

Design3.cellKey = function(ly, k)
	return ly.mat[k] + "|" + ly.C[k] + "|" + ly.node[k] + "|" + ly.wf[k]
end function

// Mesh sizes along one lateral axis: n design cells, where neighbors i-1 and
// i differ when differs(i) is true.
Design3.axisSizes = function(n, differs, hEdge, hmax, grow)
	breaks = [0]
	for i in range(1, n - 1, 1)
		if differs(i) then breaks.push i
	end for
	breaks.push n
	h = []
	for i in range(1, breaks.len - 1, 1)
		h0 = null; h1 = null
		if breaks[i-1] > 0 then h0 = hEdge
		if breaks[i] < n then h1 = hEdge
		h += gradeInterval((breaks[i] - breaks[i-1]) * self.unit, h0, h1, hmax, grow)
	end for
	return h
end function

// Make the semi3d Device (and build it).  opts overrides meshDefaults.
// With build = false, return the device unbuilt (to inspect its size).
Design3.mesh = function(opts=null, build=true)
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
	if o.hEdgeY == null then o.hEdgeY = o.hEdgeX
	if o.hmaxY == null then o.hmaxY = o.hmaxX

	// keys of every design cell, per layer
	keys = []
	for ly in self.layers
		kl = []
		for k in range(0, self.cols * self.rows - 1)
			kl.push self.cellKey(ly, k)
		end for
		keys.push kl
	end for
	rows = self.rows; cols = self.cols

	xDiffers = function(ix)
		for kl in keys
			for iy in range(0, rows - 1)
				if kl[ix * rows + iy] != kl[(ix - 1) * rows + iy] then return true
			end for
		end for
		return false
	end function
	yDiffers = function(iy)
		for kl in keys
			for ix in range(0, cols - 1)
				if kl[ix * rows + iy] != kl[ix * rows + iy - 1] then return true
			end for
		end for
		return false
	end function
	hx = self.axisSizes(cols, @xDiffers, o.hEdgeX, o.hmaxX, o.grow)
	hy = self.axisSizes(rows, @yDiffers, o.hEdgeY, o.hmaxY, o.grow)

	// rows in z: grade each layer from its boundaries (design2d's rules,
	// over every design cell)
	hz = []; layerOf = []
	nL = self.layers.len
	K = cols * rows
	for i in range(0, nL - 1)
		ly = self.layers[i]
		hasSi = ly.mat.indexOf("si") != null
		allMetal = true
		for m in ly.mat
			if m != "metal" then
				allMetal = false
				break
			end if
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
					for k in range(0, K - 1)
						if ly.mat[k] != "si" then continue
						e = null
						if nb.mat[k] == "metal" then
							e = o.hContact
						else if nb.mat[k] != "si" then
							e = o.hSurf
						else if nb.C[k] != ly.C[k] then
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
	d = semi3d.Device3.make(hx, hy, hz)
	colOf = []
	for x in d.cx
		colOf.push floor(x / self.unit)
	end for
	rowOf = []
	for y in d.cy
		rowOf.push floor(y / self.unit)
	end for
	Ny = d.Ny; Nz = d.Nz
	for ix in range(0, d.Nx - 1)
		for iy in range(0, Ny - 1)
			k = colOf[ix] * rows + rowOf[iy]
			base = (ix * Ny + iy) * Nz
			for iz in range(0, Nz - 1)
				ly = self.layers[layerOf[iz]]
				c = base + iz
				d.mat[c] = ly.mat[k]; d.C[c] = ly.C[k]; d.node[c] = ly.node[k]; d.wf[c] = ly.wf[k]
			end for
		end for
	end for
	if self.hasIndex("title") then d.title = self.title
	d.design = self
	if not build then return d
	return d.build
end function

//----------------------------------------------------------------------
// Designs

// A MOSFET of channel length L and width W.  Its cross-section through the
// channel (y in the middle) is design2d's MOSFET: wells, contacts and gate
// run W in y, with margin of body silicon (under oxide) beyond them on each
// side, so the channel's side edges and the gate's fringe field are part of
// the device.  The gate ends flush with the wells (no overhang onto the field).
designMOSFET = function(kind="n", L=16, W=8, unit=1, tox=0.5, margin=2, well=10)
	if kind == "n" then sgn = 1 else sgn = -1
	width = margin + well + L + well + margin
	d = Design3.make(round(width / unit), round((W + 2 * margin) / unit), unit, design2d.mosLayers(tox))
	d.paint 0, d.width, 0, d.length, ["top", "gox"], "ox"
	d.paint 0, d.width, 0, d.length, ["si1", "si2", "si3"], "si", -sgn
	d.paint 0, d.width, 0, d.length, "base", "metal", 0, "body"
	y0 = margin; y1 = margin + W
	inset = d.snap(1); inner = d.snap(3); overlap = d.snap(1)
	x0 = margin; xr = x0 + well + L
	d.paint x0, x0 + well, y0, y1, "si1", "si", sgn * PLUS
	d.paint xr, xr + well, y0, y1, "si1", "si", sgn * PLUS
	d.paint x0 + inset, x0 + well - inner, y0 + inset, y1 - inset, ["top", "gox"], "metal", 0, "source"
	d.paint xr + inner, xr + well - inset, y0 + inset, y1 - inset, ["top", "gox"], "metal", 0, "drain"
	d.paint x0 + well - overlap, xr + overlap, y0, y1, "top", "metal", 0, "gate", sgn * ln(PLUS / params.ni)
	d.kind = kind; d.L = L; d.W = W
	d.title = kind.upper + "MOS design, L = " + L + ", W = " + W + ", unit " + unit + " LD"
	return d
end function
