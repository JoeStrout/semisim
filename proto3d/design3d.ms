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
// plane across the whole device, so a small feature refines a whole slab.
//
// meshColumns instead makes a column mesh (semi3d.ColumnDevice): rectangles
// in x-y, fine only beside feature edges and only across them, growing fast
// beyond farFrom (4 LD) from them, up to hmaxXY (64 LD), with the same rows
// in z.  It needs the sparse solvers (any 3D
// device uses them).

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
meshDefaults.hmaxXY = 64        // meshColumns: the largest column side,
meshDefaults.sizeSlack = 1.3    //   how far a side may exceed the graded size,
meshDefaults.maxAspect = 8      //   and the largest ratio of a column's sides
meshDefaults.farFrom = 4        // meshColumns: beyond this distance (LD) from
meshDefaults.growFar = 1        //   any edge, sizes grow at growFar (null: grow)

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

// The mesh options: meshDefaults, overridden by opts.
Design3.meshOptions = function(opts=null)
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
	return o
end function

// Rows in z, as [hz, layerOf]: each layer graded from its boundaries
// (design2d's rules, over every design cell).
Design3.zSizes = function(o)
	rows = self.rows; cols = self.cols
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

	return [hz, layerOf]
end function

// Make the semi3d Device on a tensor-product mesh (and build it).  opts
// overrides meshDefaults.  With build = false, return the device unbuilt (to
// inspect its size).
Design3.mesh = function(opts=null, build=true)
	o = self.meshOptions(opts)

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

	zr = self.zSizes(o)
	hz = zr[0]; layerOf = zr[1]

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

// Make a semi3d ColumnDevice (and build it): columns in x-y, each a stack of
// the rows zSizes gives (the same as mesh's).  Columns are rectangles whose
// sides are the design unit times powers of 2 (down to hEdgeX), aligned to
// those sizes (a 2D tree of splits):
//   - a column covers only design cells that are alike in every layer;
//   - its width (x) is at most hEdgeX + grow * dx, where dx is the distance
//     from the design cells it covers to the nearest edge across x (a design
//     cell unlike its x neighbor), and likewise its depth (y), each to within
//     a factor sizeSlack (powers of 2 can't match the grading closely), so
//     columns are fine only beside a feature edge, and only across it; and
//     at most hmaxXY.  Beyond farFrom (LD) from the edge, the size grows at
//     growFar instead of grow, so a large empty volume costs few columns;
//   - sides are at most maxAspect times each other, and across a shared edge,
//     neighbors' widths and depths differ by at most 2x.
// opts overrides meshDefaults.  With build = false, return the device unbuilt.
Design3.meshColumns = function(opts=null, build=true)
	o = self.meshOptions(opts)
	u = self.unit; cols = self.cols; rows = self.rows; K = cols * rows
	hEdge = o.hEdgeX; grow = o.grow; hmax = o.hmaxXY
	slack = o.sizeSlack; maxAspect = o.maxAspect
	growFar = o.growFar; farFrom = o.farFrom
	if growFar == null then growFar = grow

	// an id per distinct stack (design cells alike in every layer share one)
	ids = [0] * K; idOf = {}; reps = []
	for k in range(0, K - 1)
		key = ""
		for ly in self.layers
			key += self.cellKey(ly, k) + ";"
		end for
		if not idOf.hasIndex(key) then
			idOf[key] = reps.len; reps.push k
		end if
		ids[k] = idOf[key]
	end for

	// distances (design cells, 8-connected) to the nearest x edge and y edge,
	// and the largest width and depth allowed over each design cell (LD)
	distance = function(isEdge)
		dist = [1e9] * K; queue = []
		for ix in range(0, cols - 1)
			for iy in range(0, rows - 1)
				k = ix * rows + iy
				if isEdge(ix, iy, k) then
					dist[k] = 0; queue.push k
				end if
			end for
		end for
		qi = 0
		while qi < queue.len
			k = queue[qi]; qi += 1
			ix = floor(k / rows); iy = k % rows; dn = dist[k] + 1
			for jx in range(ix - 1, ix + 1)
				if jx < 0 or jx >= cols then continue
				for jy in range(iy - 1, iy + 1)
					if jy < 0 or jy >= rows then continue
					k2 = jx * rows + jy
					if dist[k2] > dn then
						dist[k2] = dn; queue.push k2
					end if
				end for
			end for
		end while
		allowed = [0] * K
		for k in range(0, K - 1)
			dd = (dist[k] + 0.5) * u
			if dd <= farFrom then
				r = hEdge + grow * dd
			else
				r = hEdge + grow * farFrom + growFar * (dd - farFrom)
			end if
			if r > hmax then r = hmax
			allowed[k] = r * slack
		end for
		return allowed
	end function
	xEdge = function(ix, iy, k)
		return (ix > 0 and ids[k - rows] != ids[k]) or (ix < cols - 1 and ids[k + rows] != ids[k])
	end function
	yEdge = function(ix, iy, k)
		return (iy > 0 and ids[k - 1] != ids[k]) or (iy < rows - 1 and ids[k + 1] != ids[k])
	end function
	reqX = distance(@xEdge)
	reqY = distance(@yEdge)

	// a pyramid of 2x2 merges: per node, the stack id (-1: mixed, -2: partly
	// outside the design) and the smallest allowed width and depth
	levels = [{"nc": cols, "nr": rows, "id": ids, "rx": reqX, "ry": reqY}]
	while levels[-1].nc > 1 or levels[-1].nr > 1
		lv = levels[-1]
		nc = ceil(lv.nc / 2); nr = ceil(lv.nr / 2)
		id2 = [0] * (nc * nr); rx2 = [0] * (nc * nr); ry2 = [0] * (nc * nr)
		for i in range(0, nc - 1)
			for j in range(0, nr - 1)
				id = null; rx = 1e9; ry = 1e9
				for a in [0, 1]
					for b in [0, 1]
						ci = 2 * i + a; cj = 2 * j + b
						if ci >= lv.nc or cj >= lv.nr then
							id = -2
							continue
						end if
						ck = ci * lv.nr + cj
						cid = lv.id[ck]
						if id == -2 then
						else if cid < 0 then
							id = cid
						else if id == null then
							id = cid
						else if id != cid then
							id = -1
						end if
						if lv.rx[ck] < rx then rx = lv.rx[ck]
						if lv.ry[ck] < ry then ry = lv.ry[ck]
					end for
				end for
				id2[i * nr + j] = id; rx2[i * nr + j] = rx; ry2[i * nr + j] = ry
			end for
		end for
		levels.push {"nc": nc, "nr": nr, "id": id2, "rx": rx2, "ry": ry2}
	end while

	// What a rectangle of design cells [x, x+sx) x [y, y+sy) holds (sx, sy
	// powers of 2, at least 1, x and y multiples of them): [id, rx, ry]
	query = function(x, y, sx, sy)
		m = sx; if sy < m then m = sy
		L = round(log(m, 2))
		lv = levels[L]
		id = null; rx = 1e9; ry = 1e9
		for i in range(x / m, (x + sx) / m - 1)
			for j in range(y / m, (y + sy) / m - 1)
				if i >= lv.nc or j >= lv.nr then return [-2, rx, ry]
				k = i * lv.nr + j
				nid = lv.id[k]
				if nid < 0 then return [nid, rx, ry]
				if id == null then
					id = nid
				else if id != nid then
					id = -1
				end if
				if lv.rx[k] < rx then rx = lv.rx[k]
				if lv.ry[k] < ry then ry = lv.ry[k]
			end for
		end for
		return [id, rx, ry]
	end function

	// leaves [x, y, sx, sy] in design cells, from the top down
	leaves = []
	visit = function(x, y, sx, sy)
		if x >= cols or y >= rows then return
		if sx >= 1 and sy >= 1 then
			q = query(x, y, sx, sy)
		else
			k = floor(x) * rows + floor(y)
			q = [ids[k], reqX[k], reqY[k]]
		end if
		splitX = false; splitY = false
		if q[0] < 0 then
			// mixed or partly outside: halve the longer side(s)
			splitX = sx >= sy; splitY = sy >= sx
		else
			splitX = sx * u > q[1] and sx * u > hEdge * 1.0001
			splitY = sy * u > q[2] and sy * u > hEdge * 1.0001
			if not splitX and not splitY then
				if sx > maxAspect * sy then splitX = true
				if sy > maxAspect * sx then splitY = true
			end if
		end if
		if not splitX and not splitY then
			leaves.push [x, y, sx, sy]
			return
		end if
		hx = sx; hy = sy
		if splitX then hx = sx / 2
		if splitY then hy = sy / 2
		for a in range(0, sx / hx - 1)
			for b in range(0, sy / hy - 1)
				visit x + a * hx, y + b * hy, hx, hy
			end for
		end for
	end function
	top = 2 ^ (levels.len - 1)
	visit 0, 0, top, top

	// balance: across a shared edge, widths and depths within 2x
	while true
		gx = [1e9] * K; gy = [1e9] * K
		for lf in leaves
			for ix in range(floor(lf[0]), ceil(lf[0] + lf[2]) - 1)
				for iy in range(floor(lf[1]), ceil(lf[1] + lf[3]) - 1)
					k = ix * rows + iy
					if lf[2] < gx[k] then gx[k] = lf[2]
					if lf[3] < gy[k] then gy[k] = lf[3]
				end for
			end for
		end for
		// [split x, split y] for a leaf beside design cell (ix, iy)
		check = function(ix, iy, sx, sy, res)
			if ix < 0 or iy < 0 or ix >= cols or iy >= rows then return
			k = ix * rows + iy
			if gx[k] < sx / 2 then res[0] = true
			if gy[k] < sy / 2 then res[1] = true
		end function
		out = []; changed = false
		for lf in leaves
			x = lf[0]; y = lf[1]; sx = lf[2]; sy = lf[3]
			res = [false, false]
			fx = floor(x); fy = floor(y)
			x1 = ceil(x + sx) - 1; y1 = ceil(y + sy) - 1
			if x == fx then
				for iy in range(fy, y1)
					check fx - 1, iy, sx, sy, res
				end for
			end if
			if x + sx == x1 + 1 then
				for iy in range(fy, y1)
					check x1 + 1, iy, sx, sy, res
				end for
			end if
			if y == fy then
				for ix in range(fx, x1)
					check ix, fy - 1, sx, sy, res
				end for
			end if
			if y + sy == y1 + 1 then
				for ix in range(fx, x1)
					check ix, y1 + 1, sx, sy, res
				end for
			end if
			if res[0] or res[1] then
				hx = sx; hy = sy
				if res[0] then hx = sx / 2
				if res[1] then hy = sy / 2
				for a in range(0, sx / hx - 1)
					for b in range(0, sy / hy - 1)
						out.push [x + a * hx, y + b * hy, hx, hy]
					end for
				end for
				changed = true
			else
				out.push lf
			end if
		end for
		leaves = out
		if not changed then break
	end while

	// columns and their stacks
	zr = self.zSizes(o)
	hz = zr[0]; layerOf = zr[1]
	colList = []
	for lf in leaves
		colList.push [lf[0] * u, lf[1] * u, lf[2] * u, lf[3] * u]
	end for
	d = semi3d.ColumnDevice.make(colList, hz)
	Nz = hz.len
	stacks = {}
	i = 0
	for lf in leaves
		k = floor(lf[0]) * rows + floor(lf[1])
		id = ids[k]
		if stacks.hasIndex(id) then
			st = stacks[id]
		else
			st = {"mat": [], "C": [], "node": [], "wf": []}
			for iz in range(0, Nz - 1)
				ly = self.layers[layerOf[iz]]
				st.mat.push ly.mat[k]; st.C.push ly.C[k]; st.node.push ly.node[k]; st.wf.push ly.wf[k]
			end for
			stacks[id] = st
		end if
		for iz in range(0, Nz - 1)
			d.mat[i] = st.mat[iz]; d.C[i] = st.C[iz]; d.node[i] = st.node[iz]; d.wf[i] = st.wf[iz]
			i += 1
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

// Paint a MOSFET into a 3D design: as designMOSFET's, at x0 and spanning y0..y1.
paintMOSFET3 = function(d, x0, y0, y1, kind, L, leftName, gateName, rightName, well)
	if kind == "n" then sgn = 1 else sgn = -1
	inset = d.snap(1); inner = d.snap(3); overlap = d.snap(1)
	xr = x0 + well + L
	d.paint x0, x0 + well, y0, y1, "si1", "si", sgn * PLUS
	d.paint xr, xr + well, y0, y1, "si1", "si", sgn * PLUS
	d.paint x0 + inset, x0 + well - inner, y0 + inset, y1 - inset, ["top", "gox"], "metal", 0, leftName
	d.paint xr + inner, xr + well - inset, y0 + inset, y1 - inset, ["top", "gox"], "metal", 0, rightName
	d.paint x0 + well - overlap, xr + overlap, y0, y1, "top", "metal", 0, gateName, sgn * ln(PLUS / params.ni)
end function

// An array of CMOS inverters, for solver tests at scale: rows (along y) of
// chains of stages (along x).  Each inverter is design2d's (inverterLayout),
// W wide in y, with its own N-well extending margin beyond the transistors;
// rows are gapY apart (P substrate between).  Row r's stage k drives net
// "r<r>n<k+1>" from "r<r>n<k>"; every row's first input is net "in" (or,
// with separateInputs, row r's is "in<r>").
// Nets are labels (ideal wires), as in design2d's ring.
designInverterArray = function(stages=2, rows=2, L=8, W=8, unit=1, gap=8, gapY=6, nwell=3, tox=0.5, separateInputs=false)
	lay = design2d.inverterLayout(L, unit, gap)
	margin = 2
	pitchX = lay.width + gap
	pitchY = W + 2 * margin + gapY
	width = stages * pitchX - gap
	length = rows * pitchY - gapY
	d = Design3.make(round(width / unit), round(length / unit), unit, design2d.mosLayers(tox))
	d.paint 0, d.width, 0, d.length, ["top", "gox"], "ox"
	d.paint 0, d.width, 0, d.length, ["si1", "si2", "si3"], "si", -1
	d.paint 0, d.width, 0, d.length, "base", "metal", 0, "gnd"
	for r in range(0, rows - 1)
		yw0 = r * pitchY; y0 = yw0 + margin; y1 = y0 + W; yw1 = y1 + margin
		for k in range(0, stages - 1)
			x0 = k * pitchX
			inName = "r" + r + "n" + k
			if k == 0 then
				inName = "in"
				if separateInputs then inName = "in" + r
			end if
			outName = "r" + r + "n" + (k + 1)
			d.paint x0 + lay.xw, x0 + lay.width, yw0, yw1, ["si1", "si2"], "si", nwell
			paintMOSFET3 d, x0 + lay.xn, y0, y1, "n", L, "gnd", inName, outName, lay.well
			paintMOSFET3 d, x0 + lay.xp, y0, y1, "p", L, outName, inName, "vdd", lay.well
			xt = x0 + lay.xt
			d.paint xt, xt + lay.tap, y0, y1, "si1", "si", PLUS
			d.paint xt + lay.inset, xt + lay.tap - lay.inset, y0 + lay.inset, y1 - lay.inset, ["top", "gox"], "metal", 0, "vdd"
		end for
	end for
	d.arrayStages = stages; d.arrayRows = rows
	d.title = rows + " x " + stages + " inverter array, L = " + L + ", W = " + W
	return d
end function

// Mesh an inverter array, with its stage nets floating.
meshInverterArray = function(design, opts=null)
	d = design.mesh(opts)
	if d == null then return null
	for r in range(0, design.arrayRows - 1)
		for k in range(1, design.arrayStages)
			d.setFloating "r" + r + "n" + k
		end for
	end for
	return d
end function
