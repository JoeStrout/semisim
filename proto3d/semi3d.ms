// semi3d.ms -- 3D devices, on the native engine (the semisim plugin).
//
// Same physics, scaled units and parameters as ../proto2d/semi2d.ms, whose
// native-device interface (solveDC, step, setFloating, terminalCurrent,
// nodeCharge, ...) this reuses.  x runs across, y runs back (into the page of
// a 2D slice), z runs down from the top.  The grid is a tensor product of
// column widths hx, depths hy and row heights hz, and cells are numbered
//     c = (ix*Ny + iy)*Nz + iz
// so a 2D slice is the special case Ny = 1, hy = [1] (per unit depth), and the
// engine then does exactly what it does for a semi2d device.
//
// There is no script engine in 3D: the 2D script engine is the float64
// oracle, through the engine's 2D case and extrusion (see tests3d.ms).
//
// The native engine still factors the Newton systems exactly, by banded LU
// with a half-bandwidth of about 3*Ny*Nz.  That is an exact reference for
// small 3D devices, but its cost grows as Ny^3 for an extruded device: a few
// thousand cells per y-z plane is about the limit.

if env.MS_IMPORT_PATH.indexOf("proto2d") == null then
	env.MS_IMPORT_PATH += ":$MS_SCRIPT_DIR/../proto2d:$MS_SCRIPT_DIR/../proto1d"
end if
import "semi2d"

params = semi2d.params
ln = @semi2d.ln

// Linear solves in float64 (0) or float32 (1).  Unlike 2D, 3D defaults to
// float64: as the band widens, float32 banded LU loses enough accuracy that
// Newton slows from quadratic to linear convergence (a 2-plane inverter: 21
// iterations instead of 8) and then stalls (4 planes).
single = 0
if shellArgs.indexOf("--single") != null then single = 1
// The linear solver (see semisim.setSolver): --linear N (default 0: sparse in 3D)
linear = 0
if shellArgs.indexOf("--linear") != null then linear = shellArgs[shellArgs.indexOf("--linear") + 1].val

if semi2d.engine != "native" then
	print "ERROR: semi3d needs the native engine (the semisim plugin; run with the engine built in ../build)."
end if

// Cell centers and total length of a list of cell sizes.
centers = function(h)
	cs = []; pos = 0
	for w in h
		cs.push pos + w/2; pos += w
	end for
	return [cs, pos]
end function

//----------------------------------------------------------------------
Device3 = new semi2d.NativeDevice

// Start a device on a grid with the given column widths (x), depths (y) and
// row heights (z).
Device3.make = function(hx, hy, hz)
	d = new Device3
	d.hx = hx; d.hy = hy; d.hz = hz
	d.Nx = hx.len; d.Ny = hy.len; d.Nz = hz.len
	cw = centers(hx); d.cx = cw[0]; d.width = cw[1]
	cw = centers(hy); d.cy = cw[0]; d.length = cw[1]
	cw = centers(hz); d.cz = cw[0]; d.depth = cw[1]
	N = d.Nx * d.Ny * d.Nz
	d.N = N
	d.mat = ["vac"] * N
	d.C = [0] * N
	d.node = [null] * N     // node name painted on metal (may be null)
	d.wf = [0] * N          // work-function offset of metal (VT)
	return d
end function

Device3.index = function(ix, iy, iz)
	return (ix * self.Ny + iy) * self.Nz + iz
end function

// Indexes of the cells whose centers lie in [a, b].
inRange = function(cs, a, b)
	out = []
	for i in cs.indexes
		if cs[i] >= a and cs[i] <= b then out.push i
	end for
	return out
end function

// Paint the cells whose centers lie in [x0, x1] x [y0, y1] x [z0, z1] (as
// semi2d's Device.paint).
Device3.paint = function(x0, x1, y0, y1, z0, z1, material, doping=0, node=null, offset=0)
	if material != "si" then doping = 0
	if material != "metal" then
		node = null; offset = 0
	end if
	izs = inRange(self.cz, z0, z1)
	Ny = self.Ny; Nz = self.Nz
	for ix in inRange(self.cx, x0, x1)
		for iy in inRange(self.cy, y0, y1)
			base = (ix * Ny + iy) * Nz
			for iz in izs
				c = base + iz
				self.mat[c] = material; self.C[c] = doping
				self.node[c] = node; self.wf[c] = offset
			end for
		end for
	end for
	return self
end function

// A 3D device made by extruding a 2D (semi2d) device through the depths hy.
extrude = function(d2, hy)
	d = Device3.make(d2.hx, hy, d2.hz)
	Ny = d.Ny; Nz = d.Nz
	for ix in range(0, d.Nx - 1)
		for iz in range(0, Nz - 1)
			c2 = ix * Nz + iz
			for iy in range(0, Ny - 1)
				c = (ix * Ny + iy) * Nz + iz
				d.mat[c] = d2.mat[c2]; d.C[c] = d2.C[c2]
				d.node[c] = d2.node[c2]; d.wf[c] = d2.wf[c2]
			end for
		end for
	end for
	if d2.hasIndex("title") then d.title = d2.title + ", extruded"
	return d
end function

// Make the native device: label the metal and solve equilibrium.  Returns
// self, or null on error.
Device3.build = function
	p = {}
	for k in params.indexes
		p[k] = params[k]
	end for
	p.single = single
	p.linear = linear
	p.hy = self.hy
	h = semisim.create(self.hx, self.hz, self.mat, self.C, self.node, self.wf, p)
	if h isa error then
		print "ERROR: " + h
		return null
	end if
	self.engine = "native"
	self.handle = h
	self.si = []; self.metal = []
	for m in self.mat
		self.si.push m == "si"
		self.metal.push m == "metal"
	end for
	self.nodes = {}
	for nd in semisim.nodes(h)
		self.nodes[nd.name] = nd
	end for
	self.metalPieces = semisim.pieces(h)
	self.pull
	self.labelCells
	return self
end function

// The cell containing point (x, y, z).
Device3.cellAt = function(x, y, z)
	pick = function(cs, h, v)
		for i in cs.indexes
			if v < cs[i] + h[i]/2 then return i
		end for
		return cs.len - 1
	end function
	return self.index(pick(self.cx, self.hx, x), pick(self.cy, self.hy, y), pick(self.cz, self.hz, z))
end function

// A 2D slice of a per-cell list (such as self.phi): axis "x", "y" or "z" held
// at index i.  Returns a list of rows: for "y", rows are z and columns x (as a
// semi2d slice); for "x", rows z, columns y; for "z", rows y, columns x.
Device3.slice = function(field, axis, i)
	out = []
	if axis == "y" then
		for iz in range(0, self.Nz - 1)
			row = []
			for ix in range(0, self.Nx - 1)
				row.push field[self.index(ix, i, iz)]
			end for
			out.push row
		end for
	else if axis == "x" then
		for iz in range(0, self.Nz - 1)
			row = []
			for iy in range(0, self.Ny - 1)
				row.push field[self.index(i, iy, iz)]
			end for
			out.push row
		end for
	else
		for iy in range(0, self.Ny - 1)
			row = []
			for ix in range(0, self.Nx - 1)
				row.push field[self.index(ix, iy, i)]
			end for
			out.push row
		end for
	end if
	return out
end function

// Unknowns, and the Newton half-bandwidth that sets the exact solver's cost.
Device3.size = function
	return {"cells": self.N, "unknowns": 3 * self.N, "band": 3 * self.Ny * self.Nz}
end function

//----------------------------------------------------------------------
// A device on a column mesh: x-y rectangles of any sizes (cols, a list of
// [x0, y0, wx, wy]), each a stack of the rows hz; cell c = k*Nz + iz.  See
// semisim.createColumns, and design3d's meshColumns for the mesher.
ColumnDevice = new semi2d.NativeDevice

ColumnDevice.make = function(cols, hz)
	d = new ColumnDevice
	d.cols = cols; d.hz = hz
	d.ncol = cols.len; d.Nz = hz.len
	cw = centers(hz); d.cz = cw[0]; d.depth = cw[1]
	d.width = 0; d.length = 0
	for c in cols
		if c[0] + c[2] > d.width then d.width = c[0] + c[2]
		if c[1] + c[3] > d.length then d.length = c[1] + c[3]
	end for
	N = d.ncol * d.Nz
	d.N = N
	d.mat = ["vac"] * N
	d.C = [0] * N
	d.node = [null] * N
	d.wf = [0] * N
	return d
end function

ColumnDevice.index = function(k, iz)
	return k * self.Nz + iz
end function

// Paint the cells whose centers lie in [x0, x1] x [y0, y1] x [z0, z1].
ColumnDevice.paint = function(x0, x1, y0, y1, z0, z1, material, doping=0, node=null, offset=0)
	if material != "si" then doping = 0
	if material != "metal" then
		node = null; offset = 0
	end if
	izs = inRange(self.cz, z0, z1)
	Nz = self.Nz
	for k in self.cols.indexes
		c = self.cols[k]
		x = c[0] + c[2]/2; y = c[1] + c[3]/2
		if x < x0 or x > x1 or y < y0 or y > y1 then continue
		for iz in izs
			i = k * Nz + iz
			self.mat[i] = material; self.C[i] = doping
			self.node[i] = node; self.wf[i] = offset
		end for
	end for
	return self
end function

ColumnDevice.build = function
	p = {}
	for k in params.indexes
		p[k] = params[k]
	end for
	p.linear = linear
	flat = []
	for c in self.cols
		flat.push c[0]; flat.push c[1]; flat.push c[2]; flat.push c[3]
	end for
	h = semisim.createColumns(flat, self.hz, self.mat, self.C, self.node, self.wf, p)
	if h isa error then
		print "ERROR: " + h
		return null
	end if
	self.engine = "native"
	self.handle = h
	self.si = []; self.metal = []
	for m in self.mat
		self.si.push m == "si"
		self.metal.push m == "metal"
	end for
	self.nodes = {}
	for nd in semisim.nodes(h)
		self.nodes[nd.name] = nd
	end for
	self.metalPieces = semisim.pieces(h)
	self.pull
	self.labelCells
	return self
end function

// The column containing (x, y), found through a grid of buckets (made on
// first use) that lists the columns overlapping each bucket.
ColumnDevice.columnAt = function(x, y)
	if not self.hasIndex("buckets") then
		b = 1e9
		for c in self.cols
			if c[2] < b then b = c[2]
			if c[3] < b then b = c[3]
		end for
		b *= 4
		nx = ceil(self.width / b); ny = ceil(self.length / b)
		grid = []
		for i in range(0, nx * ny - 1)
			grid.push []
		end for
		for k in self.cols.indexes
			c = self.cols[k]
			for i in range(floor(c[0] / b), ceil((c[0] + c[2]) / b) - 1)
				for j in range(floor(c[1] / b), ceil((c[1] + c[3]) / b) - 1)
					if i < nx and j < ny then grid[i * ny + j].push k
				end for
			end for
		end for
		self.buckets = {"size": b, "nx": nx, "ny": ny, "grid": grid}
	end if
	bk = self.buckets
	i = floor(x / bk.size); j = floor(y / bk.size)
	if i < 0 then i = 0
	if j < 0 then j = 0
	if i >= bk.nx then i = bk.nx - 1
	if j >= bk.ny then j = bk.ny - 1
	for k in bk.grid[i * bk.ny + j]
		c = self.cols[k]
		if x >= c[0] and x <= c[0] + c[2] and y >= c[1] and y <= c[1] + c[3] then return k
	end for
	return null
end function

// The cell containing point (x, y, z).
ColumnDevice.cellAt = function(x, y, z)
	k = self.columnAt(x, y)
	iz = self.Nz - 1
	for i in self.cz.indexes
		if z < self.cz[i] + self.hz[i]/2 then
			iz = i
			break
		end if
	end for
	return k * self.Nz + iz
end function

// The columns crossed by the line y = v (axis "y": sorted by x) or x = v
// (axis "x": sorted by y), for drawing sections.
ColumnDevice.columnsAlong = function(axis, v)
	out = []
	for k in self.cols.indexes
		c = self.cols[k]
		if axis == "y" then
			if v >= c[1] and v < c[1] + c[3] then out.push k
		else
			if v >= c[0] and v < c[0] + c[2] then out.push k
		end if
	end for
	i = 0
	if axis == "x" then i = 1
	cols = self.cols
	keyed = []
	for k in out
		keyed.push {"k": k, "pos": cols[k][i]}
	end for
	keyed.sort "pos"
	result = []
	for e in keyed
		result.push e.k
	end for
	return result
end function

ColumnDevice.size = function
	return {"cells": self.N, "unknowns": 3 * self.N, "columns": self.ncol, "band": null}
end function
