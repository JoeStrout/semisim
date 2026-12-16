// view3d.ms -- slice viewer for 3D devices (a 3D NMOS, for now).
// Run from this folder:  ../raylib-miniscript view3d.ms
//
// Three orthogonal slices through the device: a plan view (x-y) at one depth,
// a cross-section along the channel (x-z) and one across it (y-z).  Lines in
// each panel show where the other two slices cut it; click a panel to move
// them there.
//
// Keys:  1-5          field: structure, potential, electrons, holes, current
//        Up / Down    gate voltage +/- 2 VT (Shift: 8)
//        Right / Left drain voltage +/- 2 VT (Shift: 8)
//        0            biases to zero
//        W            channel width 4 / 8 LD
//        M            mesh: columns (design3d.meshColumns) or tensor (design3d.mesh)
//        G            show the mesh lines
//        Z            sections: the top 8 LD (gate, oxide, channel) or the whole depth
//
//   view3d.ms --shot out.png [field] [Vg] [Vd] [W] [columns|tensor]
//       saves a screenshot and quits

if env.MS_IMPORT_PATH.indexOf("proto2d") == null then
	env.MS_IMPORT_PATH += ":$MS_SCRIPT_DIR/../proto2d:$MS_SCRIPT_DIR/../proto1d"
end if
import "design3d"

W = 1280; H = 800
raylib.SetConfigFlags raylib.FLAG_MSAA_4X_HINT
raylib.InitWindow W, H, "Semiconductor sandbox: 3D prototype"
raylib.SetTargetFPS 60
raylib.SetExitKey 0

rgb = function(r, g, b, a=255)
	return {"r": r, "g": g, "b": b, "a": a}
end function

BG = rgb(24, 26, 32)
GRID = rgb(60, 64, 76)
TEXT = rgb(220, 222, 228)
DIM = rgb(140, 145, 158)
MARK = rgb(255, 255, 255, 170)
LINES = rgb(0, 0, 0, 70)

//----------------------------------------------------------------------
// Text (DejaVu Sans, found relative to this script)

scriptDir = file.parent(shellArgs[0])
if scriptDir == "" or scriptDir == null then scriptDir = "."
FONT_FILE = file.child(file.child(file.child(scriptDir, ".."), "proto1d"), "fonts")
FONT_FILE = file.child(FONT_FILE, "DejaVuSans.ttf")
fonts = {}
for size in [12, 14, 16, 20]
	f = raylib.LoadFontEx(FONT_FILE, size)
	if f == null then
		print "Could not load " + FONT_FILE + "; using raylib's default font"
		break
	end if
	raylib.SetTextureFilter f.texture, raylib.TEXTURE_FILTER_BILINEAR
	fonts[size] = f
end for

textWidth = function(text, size)
	if fonts.hasIndex(size) then return raylib.MeasureTextEx(fonts[size], text, size, 0).x
	return raylib.MeasureText(text, size)
end function

drawText = function(text, x, y, size, color)
	if fonts.hasIndex(size) then
		raylib.DrawTextEx fonts[size], text, [round(x), round(y)], size, 0, color
	else
		raylib.DrawText text, x, y, size, color
	end if
end function

fmt = function(x, places=3)
	if x == 0 then return "0"
	if abs(x) >= 1e4 or abs(x) < 1e-2 then
		e = floor(log(abs(x)))
		return str(round(x / 10^e, places)) + "e" + e
	end if
	return str(round(x, places))
end function

//----------------------------------------------------------------------
// Color maps (as view2d)

VIRIDIS = [[68,1,84], [59,82,139], [33,145,140], [94,201,98], [253,231,37]]

colormap = function(f)
	if f < 0 then f = 0
	if f > 1 then f = 1
	s = f * (VIRIDIS.len - 1)
	i = floor(s)
	if i >= VIRIDIS.len - 1 then i = VIRIDIS.len - 2
	t = s - i
	a = VIRIDIS[i]; b = VIRIDIS[i+1]
	return rgb(a[0] + (b[0]-a[0])*t, a[1] + (b[1]-a[1])*t, a[2] + (b[2]-a[2])*t)
end function

matColor = function(dev, c)
	m = dev.mat[c]
	if m == "metal" then return rgb(190, 190, 200)
	if m == "ox" then return rgb(200, 185, 140)
	if m == "vac" then return rgb(20, 20, 24)
	dop = dev.C[c]
	k = 0.45 + 0.15 * log(abs(dop) + 1e-9)
	if k < 0.3 then k = 0.3
	if k > 1 then k = 1
	if dop >= 0 then return rgb(50*k, 90*k, 200*k)
	return rgb(200*k, 60*k, 60*k)
end function

//----------------------------------------------------------------------
// State

FIELDS = ["structure", "potential", "electrons", "holes", "current"]
state = {}
state.W = 8
state.field = 2
state.vg = 0
state.vd = 0
state.status = ""
state.zoom = true
state.columns = true
state.lines = false
MESH = {"hmaxX": 2, "hmaxY": 2, "hEdgeY": 1}

// index of the cell whose span holds position v
cellOf = function(cs, h, v)
	for i in cs.indexes
		if v < cs[i] + h[i]/2 then return i
	end for
	return cs.len - 1
end function

// The device's columns [x0, y0, wx, wy]: column k holds cells k * Nz + iz.
columnsOf = function(dev)
	if dev.hasIndex("cols") then return dev.cols
	out = []
	for ix in range(0, dev.Nx - 1)
		for iy in range(0, dev.Ny - 1)
			out.push [dev.cx[ix] - dev.hx[ix] / 2, dev.cy[iy] - dev.hy[iy] / 2, dev.hx[ix], dev.hy[iy]]
		end for
	end for
	return out
end function

// Columns crossing the line y = v (axis "y"; [x0, wx, k] by x0) or x = v
// (axis "x"; [y0, wy, k] by y0).
section = function(axis, v)
	out = []
	cols = state.cols
	for k in cols.indexes
		c = cols[k]
		if axis == "y" then
			if c[1] <= v and v < c[1] + c[3] then out.push [c[0], c[2], k]
		else
			if c[0] <= v and v < c[0] + c[2] then out.push [c[1], c[3], k]
		end if
	end for
	out.sort 0
	return out
end function

makeDevice = function
	state.status = "building..."
	if state.hasIndex("dev") then redraw
	t0 = time
	state.design = design3d.designMOSFET("n", 8, state.W)
	if state.columns then
		dev = state.design.meshColumns
	else
		dev = state.design.mesh(MESH)
	end if
	semisim.setSolver dev.handle, {"reuse": 0.5, "tol": 1e-6}
	state.dev = dev
	state.cols = columnsOf(dev)
	state.vg = 0; state.vd = 0
	// slices: middle of the channel in x and y, just under the gate oxide in z
	if not state.hasIndex("x") then
		state.x = dev.width / 2; state.y = dev.length / 2
	end if
	state.iz = cellOf(dev.cz, dev.hz, 1.5 + 0.2)
	s = dev.size
	if state.columns then
		m = state.cols.len + " columns x " + dev.Nz
	else
		m = dev.Nx + " x " + dev.Ny + " x " + dev.Nz
	end if
	state.status = m + " = " + dev.N + " cells (" + s.unknowns + " unknowns), built in " + round((time - t0) * 1000) + " ms"
	recolor
end function

solve = function
	t0 = time
	ok = state.dev.solveDC({"gate": state.vg, "drain": state.vd})
	ms = round((time - t0) * 1000)
	if ok then
		state.status = "DC solve " + ms + " ms (" + state.dev.newtonTotal + " Newton iterations)"
	else
		state.status = "DC solve FAILED"
		state.vg = state.dev.nodes.gate.v; state.vd = state.dev.nodes.drain.v
	end if
	recolor
	return ok
end function

// Per-cell colors and the color bar range for the present field.
recolor = function
	dev = state.dev; N = dev.N
	f = FIELDS[state.field]
	state.colors = []
	if f == "structure" then
		for c in range(0, N - 1)
			state.colors.push matColor(dev, c)
		end for
		state.range = null
		return
	end if
	vals = [null] * N
	if f == "potential" then
		for c in range(0, N - 1)
			if not dev.metal[c] then vals[c] = dev.phi[c]
		end for
	else if f == "electrons" then
		for c in range(0, N - 1)
			if dev.si[c] then vals[c] = log(dev.n[c])
		end for
	else if f == "holes" then
		for c in range(0, N - 1)
			if dev.si[c] then vals[c] = log(dev.p[c])
		end for
	else
		j = dev.currentDensity("both")
		for c in range(0, N - 1)
			if dev.si[c] then vals[c] = log(sqrt(j[0][c]^2 + j[1][c]^2 + j[2][c]^2) + 1e-30)
		end for
	end if
	lo = null; hi = null
	for v in vals
		if v == null then continue
		if lo == null or v < lo then lo = v
		if hi == null or v > hi then hi = v
	end for
	if f == "current" and hi != null and lo < hi - 8 then lo = hi - 8
	if f == "electrons" or f == "holes" then
		lo = -12; hi = 2
	end if
	if hi - lo < 1e-6 then hi = lo + 1
	state.range = [lo, hi]
	for c in range(0, N - 1)
		if vals[c] == null then
			state.colors.push matColor(dev, c)
		else
			state.colors.push colormap((vals[c] - lo) / (hi - lo))
		end if
	end for
end function

//----------------------------------------------------------------------
// Panels.  The plan view draws every column at the slice depth; a section
// draws the columns its line crosses ([u0, w, k] each), each a stack of z
// rows.  Geometry is kept for mouse clicks.

panels = {}

// Number of z rows shown, and their extent, given an optional limit.
visible = function(hv, vMax)
	n = 0; v = 0
	for h in hv
		if vMax != null and v >= vMax - 1e-9 then break
		n += 1; v += h
	end for
	return [n, v]
end function

drawPlan = function(px, py, s, title)
	dev = state.dev; Nz = dev.Nz; iz = state.iz
	for k in state.cols.indexes
		c = state.cols[k]
		x = px + c[0] * s; y = py + c[1] * s
		raylib.DrawRectangle floor(x), floor(y), ceil(c[2] * s + 0.5), ceil(c[3] * s + 0.5), state.colors[k * Nz + iz]
		if state.lines then raylib.DrawRectangleLines floor(x), floor(y), ceil(c[2] * s), ceil(c[3] * s), LINES
	end for
	pw = dev.width * s; ph = dev.length * s
	mx = px + state.x * s; my = py + state.y * s
	raylib.DrawLineEx [mx, py], [mx, py + ph], 1, MARK
	raylib.DrawLineEx [px, my], [px + pw, my], 1, MARK
	raylib.DrawRectangleLines px, py, pw, ph, GRID
	drawText title, px, py - 18, 14, TEXT
	panels.plan = {"x": px, "y": py, "w": pw, "h": ph, "su": s}
end function

drawSection = function(key, px, py, su, sv, items, uLen, vMax, title, markU)
	dev = state.dev; Nz = dev.Nz; hv = dev.hz
	nv = visible(hv, vMax)[0]
	for it in items
		x = px + it[0] * su; w = it[1] * su
		y = py
		for iv in range(0, nv - 1)
			h = hv[iv] * sv
			raylib.DrawRectangle floor(x), floor(y), ceil(w + 0.5), ceil(h + 0.5), state.colors[it[2] * Nz + iv]
			if state.lines then raylib.DrawRectangleLines floor(x), floor(y), ceil(w), ceil(h), LINES
			y += h
		end for
	end for
	pw = uLen * su
	ph = 0
	for iv in range(0, nv - 1)
		ph += hv[iv] * sv
	end for
	// where the other slices cut this one
	mx = px + markU * su
	raylib.DrawLineEx [mx, py], [mx, py + ph], 1, MARK
	if state.iz < nv then
		my = py
		for iv in range(0, state.iz - 1, 1)
			my += hv[iv] * sv
		end for
		my += hv[state.iz] * sv / 2
		raylib.DrawLineEx [px, my], [px + pw, my], 1, MARK
	end if
	raylib.DrawRectangleLines px, py, pw, ph, GRID
	drawText title, px, py - 18, 14, TEXT
	panels[key] = {"x": px, "y": py, "w": pw, "h": ph, "su": su, "sv": sv, "hv": hv[:nv]}
end function

// Row index along h at panel offset t (pixels), at the given scale.
indexAt = function(h, s, t)
	pos = 0
	for i in h.indexes
		pos += h[i] * s
		if t < pos then return i
	end for
	return h.len - 1
end function

click = function(mx, my)
	for key in panels.indexes
		p = panels[key]
		if mx < p.x or mx > p.x + p.w or my < p.y or my > p.y + p.h then continue
		u = (mx - p.x) / p.su
		if key == "plan" then
			state.x = u; state.y = (my - p.y) / p.su
			return true
		end if
		iv = indexAt(p.hv, p.sv, my - p.y)
		if key == "along" then state.x = u else state.y = u
		state.iz = iv
		return true
	end for
	return false
end function

drawSlices = function
	dev = state.dev
	zMax = null
	if state.zoom then zMax = 8
	// x scale fits the plan and the section along x in 760 px; y and z share it,
	// but zoomed sections stretch z
	s = 760 / dev.width
	zs = s
	if dev.depth * zs > 360 then zs = 360 / dev.depth
	if state.zoom then zs = 240 / 8
	px = 30; py = 80
	drawPlan px, py, s, "plan (x-y) at depth " + fmt(dev.cz[state.iz]) + " LD"
	py2 = py + dev.length * s + 50
	drawSection "along", px, py2, s, zs, section("y", state.y), dev.width, zMax,
	  "along the channel (x-z) at y = " + fmt(state.y) + " LD", state.x
	drawSection "across", px + 760 + 60, py2, s, zs, section("x", state.x), dev.length, zMax,
	  "across (y-z) at x = " + fmt(state.x) + " LD", state.y
	state.barY = py2 + panels.along.h + 24
end function

drawColorBar = function
	y = state.barY
	f = FIELDS[state.field]
	if state.range == null then
		drawText "red: P-type   blue: N-type (brighter = more heavily doped)   tan: oxide   gray: metal", 30, y, 14, DIM
		return
	end if
	units = {"potential": "phi (VT)", "electrons": "log10 n", "holes": "log10 p", "current": "log10 |J|"}
	drawText units[f], 30, y, 14, TEXT
	bx = 120; bw = 400
	for i in range(0, bw - 1, 2)
		raylib.DrawRectangle bx + i, y + 2, 2, 14, colormap(i / bw)
	end for
	drawText fmt(state.range[0]), bx - 4 - textWidth(fmt(state.range[0]), 12), y + 2, 12, DIM
	drawText fmt(state.range[1]), bx + bw + 6, y + 2, 12, DIM
end function

drawInfo = function
	dev = state.dev
	drawText "3D NMOS, L = 8, W = " + state.W + " LD   field: " + FIELDS[state.field], 30, 14, 20, TEXT
	line = "gate " + fmt(state.vg) + " VT   drain " + fmt(state.vd) + " VT   Id = " + fmt(dev.terminalCurrent("drain"))
	drawText line, 30, 42, 16, TEXT
	x = 850; y = 90
	for k in ["1-5  field", "Up/Down  gate (Shift: 8)", "Right/Left  drain (Shift: 8)",
	          "0  biases to zero", "W  width 4 / 8", "M  mesh: columns / tensor", "G  mesh lines",
	          "Z  zoom sections", "click a panel to move the slices"]
		drawText k, x, y, 14, DIM
		y += 20
	end for
	drawText state.status, 30, H - 26, 14, DIM
end function

redraw = function
	raylib.BeginDrawing
	raylib.ClearBackground BG
	if state.hasIndex("colors") then
		drawSlices
		drawColorBar
		drawInfo
	else
		drawText state.status, 30, 30, 16, TEXT
	end if
	raylib.EndDrawing
end function

//----------------------------------------------------------------------
// Main

args = shellArgs
shot = args.indexOf("--shot")
if shot != null then
	out = args[shot + 1]
	rest = args[shot + 2:]
	if rest.len > 3 then state.W = val(rest[3])
	if rest.len > 4 then state.columns = rest[4] != "tensor"
	makeDevice
	if rest.len > 0 then state.field = FIELDS.indexOf(rest[0])
	if rest.len > 1 then state.vg = val(rest[1])
	if rest.len > 2 then state.vd = val(rest[2])
	if state.vg != 0 or state.vd != 0 then solve else recolor
	for i in range(1, 3)
		redraw
	end for
	raylib.TakeScreenshot out
	raylib.CloseWindow
	exit
end if

makeDevice
while not raylib.WindowShouldClose
	shift = raylib.IsKeyDown(raylib.KEY_LEFT_SHIFT) or raylib.IsKeyDown(raylib.KEY_RIGHT_SHIFT)
	stepV = 2; if shift then stepV = 8
	for i in range(1, 5)
		if raylib.IsKeyPressed(raylib.KEY_ZERO + i) then
			state.field = i - 1
			recolor
		end if
	end for
	if raylib.IsKeyPressed(raylib.KEY_UP) then
		state.vg += stepV; solve
	else if raylib.IsKeyPressed(raylib.KEY_DOWN) then
		state.vg -= stepV; solve
	else if raylib.IsKeyPressed(raylib.KEY_RIGHT) then
		state.vd += stepV; solve
	else if raylib.IsKeyPressed(raylib.KEY_LEFT) then
		state.vd -= stepV; solve
	else if raylib.IsKeyPressed(raylib.KEY_ZERO) then
		state.vg = 0; state.vd = 0; solve
	else if raylib.IsKeyPressed(raylib.KEY_W) then
		if state.W == 8 then state.W = 4 else state.W = 8
		makeDevice
	else if raylib.IsKeyPressed(raylib.KEY_M) then
		state.columns = not state.columns
		makeDevice
	else if raylib.IsKeyPressed(raylib.KEY_G) then
		state.lines = not state.lines
	else if raylib.IsKeyPressed(raylib.KEY_Z) then
		state.zoom = not state.zoom
	end if
	if raylib.IsMouseButtonPressed(raylib.MOUSE_BUTTON_LEFT) then
		click raylib.GetMouseX, raylib.GetMouseY
	end if
	redraw
end while
raylib.CloseWindow
