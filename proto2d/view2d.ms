// view2d.ms -- interactive viewer for the 2D prototype (device cross-sections).
// Run from the project folder:  ./raylib-miniscript proto2d/view2d.ms
//
// Keys:  1-5          field: structure, potential, electrons, holes, current
//        N / P / I    NMOS / PMOS / CMOS inverter
//        Up / Down    gate (inverter: input) voltage +/- 2 VT (Shift: 8)
//        Right / Left drain (inverter: supply) voltage +/- 2 VT (Shift: 8)
//        0            biases to zero (inverter: input to zero)
//        L            channel length 16 / 32 LD (MOSFETs)
//        G            sweep the gate (MOSFET: Id vs Vg; inverter: transfer curve)
//        D            sweep the drain (MOSFET: Id vs Vd)
//        C            clear the plots
//        Z            zoom: the top 8 LD (gate, oxide, channel) or the whole depth
//
//   view2d.ms --shot out.png [field] [Vg] [Vd] [zoom] [n|p|inv]   saves a screenshot
//   and quits (for the inverter, Vg is the input and Vd the supply; "sweep"
//   in place of Vg runs the transfer-curve sweep first).

import "semi2d"
params = semi2d.params

W = 1280; H = 800
raylib.SetConfigFlags raylib.FLAG_MSAA_4X_HINT
raylib.InitWindow W, H, "Semiconductor sandbox: 2D prototype"
raylib.SetTargetFPS 60
raylib.SetExitKey 0

rgb = function(r, g, b, a=255)
	return {"r": r, "g": g, "b": b, "a": a}
end function

BG = rgb(24, 26, 32)
PANEL = rgb(34, 37, 45)
GRID = rgb(60, 64, 76)
TEXT = rgb(220, 222, 228)
DIM = rgb(140, 145, 158)
NCOL = rgb(90, 160, 255)
PCOL = rgb(255, 110, 90)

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
// Color maps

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
	k = 0.45 + 0.15 * log(abs(dop) + 1e-9)    // brighter when more heavily doped
	if k < 0.3 then k = 0.3
	if k > 1 then k = 1
	if dop >= 0 then return rgb(50*k, 90*k, 200*k)
	return rgb(200*k, 60*k, 60*k)
end function

//----------------------------------------------------------------------
// State

FIELDS = ["structure", "potential", "electrons", "holes", "current"]
state = {}
state.kind = "n"       // "n", "p" or "inv"
state.L = 16
state.field = 2
state.vg = 0           // the "up/down" control: MOSFET gate, inverter input
state.vd = 0           // the "left/right" control: MOSFET drain, inverter supply
state.status = ""
state.plotA = []       // MOSFET: [Vg, Id];  inverter: [Vin, Vout]
state.plotB = []       // MOSFET: [Vd, Id];  inverter: [Vin, I(vdd)]
state.zoom = false
INV_VDD = 40

isInverter = function
	return state.kind == "inv"
end function

upNode = function
	if isInverter then return "in" else return "gate"
end function

rightNode = function
	if isInverter then return "vdd" else return "drain"
end function

makeDevice = function
	state.status = "building..."
	if state.hasIndex("dev") then redraw
	t0 = time
	if isInverter then
		state.dev = semi2d.makeInverter(12)
		state.dev.solveDC {"vdd": INV_VDD}
		state.vg = 0; state.vd = INV_VDD
	else
		state.dev = semi2d.makeMOSFET(state.kind, state.L)
		state.vg = 0; state.vd = 0
	end if
	state.status = "built in " + round((time - t0) * 1000) + " ms"
	state.plotA = []; state.plotB = []
	recolor
end function

solve = function
	t0 = time
	biases = {}
	biases[upNode] = state.vg
	biases[rightNode] = state.vd
	ok = state.dev.solveDC(biases)
	ms = round((time - t0) * 1000)
	if ok then
		state.status = "DC solve " + ms + " ms (" + state.dev.newtonTotal + " Newton iterations)"
	else
		state.status = "DC solve FAILED"
		state.vg = state.dev.nodes[upNode].v; state.vd = state.dev.nodes[rightNode].v
	end if
	recolor
	return ok
end function

// Per-cell colors and the color bar range for the present field.
recolor = function
	dev = state.dev; N = dev.N
	f = FIELDS[state.field]
	state.colors = []
	state.arrows = null
	vals = null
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
		state.arrows = j
		for c in range(0, N - 1)
			if dev.si[c] then vals[c] = log(sqrt(j[0][c]^2 + j[1][c]^2) + 1e-30)
		end for
	end if
	lo = null; hi = null
	for v in vals
		if v == null then continue
		if lo == null or v < lo then lo = v
		if hi == null or v > hi then hi = v
	end for
	if f == "current" and hi != null and lo < hi - 8 then lo = hi - 8   // show 8 decades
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
// Drawing the cross-section

MAPX = 30; MAPY = 70; MAPW = 760; MAPH = 500

// Map scales: x always fits the width; z shows the whole depth at the same
// scale, or (zoomed) the top 8 LD stretched to the map height.
drawMap = function
	dev = state.dev
	scale = MAPW / dev.width
	if state.zoom then
		zMax = 8; zscale = MAPH / zMax
	else
		zMax = dev.depth; zscale = scale
	end if
	state.mapH = zMax * zscale
	x = MAPX
	for ix in range(0, dev.Nx - 1)
		w = dev.hx[ix] * scale
		z = 0
		for iz in range(0, dev.Nz - 1)
			if z >= zMax then break
			h = dev.hz[iz]
			if z + h > zMax then h = zMax - z
			raylib.DrawRectangle floor(x), floor(MAPY + z * zscale), ceil(w + 0.5), ceil(h * zscale + 0.5), state.colors[ix * dev.Nz + iz]
			z += dev.hz[iz]
		end for
		x += w
	end for
	// current arrows on a coarse sampling of cells
	if state.arrows != null then
		jx = state.arrows[0]; jz = state.arrows[1]
		big = 0
		for c in range(0, dev.N - 1)
			m = jx[c]^2 + jz[c]^2
			if m > big then big = m
		end for
		big = sqrt(big)
		for ix in range(1, dev.Nx - 1, 4)
			for iz in range(0, dev.Nz - 1, 2)
				c = ix * dev.Nz + iz
				if not dev.si[c] or dev.cz[iz] > zMax then continue
				m = sqrt(jx[c]^2 + jz[c]^2)
				if m < big * 1e-3 then continue
				cx = MAPX + dev.cx[ix] * scale; cz = MAPY + dev.cz[iz] * zscale
				len = 4 + 10 * (log(m / big) + 3) / 3
				ex = jx[c] / m * len; ez = jz[c] / m * len
				raylib.DrawLineEx [cx - ex/2, cz - ez/2], [cx + ex/2, cz + ez/2], 1.5, rgb(255, 255, 255, 200)
				raylib.DrawCircle cx + ex/2, cz + ez/2, 2, rgb(255, 255, 255, 200)
			end for
		end for
	end if
	// electrode labels, one per piece of metal
	for piece in dev.metalPieces
		sx = 0; sz = 0; k = piece.len
		for c in piece
			sx += dev.cx[floor(c / dev.Nz)]; sz += dev.cz[c % dev.Nz]
		end for
		name = dev.node[piece[0]]
		label = name + " " + fmt(dev.nodes[name].v)
		tw = textWidth(label, 12)
		lz = sz/k
		if lz > zMax then lz = zMax - 0.4 * 16 / zscale    // body contact, below the zoomed view
		lx = MAPX + sx/k*scale - tw/2; ly = MAPY + lz*zscale - 7
		raylib.DrawRectangle lx - 3, ly - 1, tw + 6, 16, rgb(0, 0, 0, 150)
		drawText label, lx, ly, 12, TEXT
	end for
	raylib.DrawRectangleLines MAPX, MAPY, MAPW, state.mapH, GRID
	note = ""
	if state.zoom then note = " (zoomed: vertical scale x" + fmt(zscale / scale, 2) + "; Z for the whole depth)"
	drawText "x: 0 .. " + fmt(dev.width) + " LD   depth: 0 .. " + fmt(zMax) + " LD" + note, MAPX, MAPY + state.mapH + 6, 12, DIM
end function

drawColorBar = function
	y = MAPY + state.mapH + 30
	f = FIELDS[state.field]
	if state.range == null then
		drawText "red: P-type   blue: N-type (brighter = more heavily doped)   tan: oxide   gray: metal", MAPX, y, 14, DIM
		return
	end if
	units = {"potential": "phi (VT)", "electrons": "log10 n", "holes": "log10 p", "current": "log10 |J|"}
	drawText units[f], MAPX, y, 14, TEXT
	bx = MAPX + 90; bw = 400
	for i in range(0, bw - 1, 2)
		raylib.DrawRectangle bx + i, y + 2, 2, 14, colormap(i / bw)
	end for
	drawText fmt(state.range[0]), bx - 4 - textWidth(fmt(state.range[0]), 12), y + 2, 12, DIM
	drawText fmt(state.range[1]), bx + bw + 6, y + 2, 12, DIM
	if f == "current" then drawText "arrows: direction of conventional current", bx + bw + 60, y + 2, 12, DIM
end function

//----------------------------------------------------------------------
// I-V plots

// A plot of points [x, y]: log10 |y| (logY), or y itself between ylo and yhi.
drawPlot = function(x, y, w, h, title, pts, xlabel, xlo, xhi, logY=true, ylo=-9, yhi=1, ticks=null)
	raylib.DrawRectangle x, y, w, h, PANEL
	drawText title, x + 4, y - 20, 14, TEXT
	if ticks == null then ticks = [-8, -6, -4, -2, 0]
	for v in ticks
		yy = y + h - (v - ylo) / (yhi - ylo) * h
		raylib.DrawLine x, yy, x + w, yy, GRID
		drawText str(v), x - 6 - textWidth(str(v), 12), yy - 7, 12, DIM
	end for
	for p in pts
		if logY then v = log(abs(p[1]) + 1e-30) else v = p[1]
		if v < ylo or v > yhi then continue
		px = x + (p[0] - xlo) / (xhi - xlo) * w
		py = y + h - (v - ylo) / (yhi - ylo) * h
		if p[1] >= 0 then col = PCOL else col = NCOL
		raylib.DrawCircle px, py, 3, col
	end for
	drawText str(xlo), x - textWidth(str(xlo), 12)/2, y + h + 3, 12, DIM
	drawText xlabel, x + (w - textWidth(xlabel, 12))/2, y + h + 3, 12, DIM
	drawText str(xhi), x + w - textWidth(str(xhi), 12)/2, y + h + 3, 12, DIM
end function

drawPlots = function
	x = 880; w = 360
	if isInverter then
		drawPlot x, 90, w, 170, "Vout vs Vin (G to sweep)", state.plotA, "Vin (VT)", 0, INV_VDD, false, 0, INV_VDD, [0, 10, 20, 30, 40]
		drawPlot x, 320, w, 170, "log10 supply current vs Vin", state.plotB, "Vin (VT)", 0, INV_VDD
		return
	end if
	drawPlot x, 90, w, 170, "log10 |Id| vs gate voltage", state.plotA, "Vg (VT)", -32, 32
	drawPlot x, 320, w, 170, "log10 |Id| vs drain voltage", state.plotB, "Vd (VT)", -32, 32
	drawText "red: Id > 0   blue: Id < 0", x, 510, 12, DIM
end function

drawInfo = function
	dev = state.dev
	x = 880; y = 540
	lines = []
	for name in dev.nodes.indexes
		nd = dev.nodes[name]
		s = name + ": " + fmt(nd.v) + " VT"
		if nd.floating then s += " (floating)" else s += ",  I = " + fmt(dev.terminalCurrent(name))
		lines.push s
	end for
	lines.push state.status
	for i in lines.indexes
		drawText lines[i], x, y + i * 21, 16, TEXT
	end for
	if isInverter then
		help = "1-5 field   Up/Down input   Left/Right supply   0 input to 0   N/P/I device   G transfer sweep   C clear   Z zoom"
	else
		help = "1-5 field   Up/Down gate   Left/Right drain   0 zero   N/P/I device   L length   G/D sweep   C clear   Z zoom"
	end if
	drawText help, MAPX, H - 24, 14, DIM
end function

//----------------------------------------------------------------------
// Sweeps (blocking: they redraw as they go)

redraw = function
	raylib.BeginDrawing
	raylib.ClearBackground BG
	drawText state.dev.title + "  --  " + FIELDS[state.field], MAPX, 18, 20, TEXT
	drawMap
	drawColorBar
	drawPlots
	drawInfo
	raylib.EndDrawing
end function

sweep = function(which)
	dev = state.dev
	if isInverter then
		if which != "gate" then
			state.status = "(no drain sweep for the inverter; G sweeps the input)"
			return
		end if
		state.plotA = []; state.plotB = []
		vals = range(0, state.vd, 1)
	else if which == "gate" then
		state.plotA = []
		vals = range(-30, 30, 2)
	else
		state.plotB = []
		vals = range(0, 30, 2)
		if state.kind == "p" then vals = range(0, -30, -2)
	end if
	for v in vals
		if which == "gate" then state.vg = v else state.vd = v
		if not solve then break
		if isInverter then
			state.plotA.push [v, dev.nodes.out.v]
			state.plotB.push [v, dev.terminalCurrent("vdd")]
		else if which == "gate" then
			state.plotA.push [v, dev.terminalCurrent("drain")]
		else
			state.plotB.push [v, dev.terminalCurrent("drain")]
		end if
		redraw
		if raylib.WindowShouldClose then break
	end for
end function

//----------------------------------------------------------------------
// Main

makeDevice

shotFile = null
args = shellArgs
if args.len > 2 and args[1] == "--shot" then
	shotFile = args[2]
	if args.len > 7 and args[7] != state.kind then
		state.kind = args[7]
		makeDevice
	end if
	if args.len > 3 then state.field = args[3].val - 1
	if args.len > 6 then state.zoom = args[6] == "zoom"
	if args.len > 5 then state.vd = args[5].val
	if args.len > 4 and args[4] == "sweep" then
		sweep "gate"
		state.vg = round(state.vd * 0.3)
	else if args.len > 4 then
		state.vg = args[4].val
	end if
	solve
end if
frames = 0

while not raylib.WindowShouldClose
	frames += 1
	if shotFile != null and frames == 5 then
		raylib.TakeScreenshot shotFile
		break
	end if
	for k in range(1, 5)
		if raylib.IsKeyPressed(raylib.KEY_ZERO + k) then
			state.field = k - 1
			recolor
		end if
	end for
	big = raylib.IsKeyDown(raylib.KEY_LEFT_SHIFT) or raylib.IsKeyDown(raylib.KEY_RIGHT_SHIFT)
	stepV = 2
	if big then stepV = 8
	changed = false
	if raylib.IsKeyPressed(raylib.KEY_UP) or raylib.IsKeyPressedRepeat(raylib.KEY_UP) then
		state.vg += stepV; changed = true
	end if
	if raylib.IsKeyPressed(raylib.KEY_DOWN) or raylib.IsKeyPressedRepeat(raylib.KEY_DOWN) then
		state.vg -= stepV; changed = true
	end if
	if raylib.IsKeyPressed(raylib.KEY_RIGHT) or raylib.IsKeyPressedRepeat(raylib.KEY_RIGHT) then
		state.vd += stepV; changed = true
	end if
	if raylib.IsKeyPressed(raylib.KEY_LEFT) or raylib.IsKeyPressedRepeat(raylib.KEY_LEFT) then
		state.vd -= stepV; changed = true
	end if
	if raylib.IsKeyPressed(raylib.KEY_ZERO) then
		state.vg = 0
		if not isInverter then state.vd = 0
		changed = true
	end if
	if changed then solve
	if raylib.IsKeyPressed(raylib.KEY_N) then
		state.kind = "n"; makeDevice
	end if
	if raylib.IsKeyPressed(raylib.KEY_P) then
		state.kind = "p"; makeDevice
	end if
	if raylib.IsKeyPressed(raylib.KEY_I) then
		state.kind = "inv"; makeDevice
	end if
	if raylib.IsKeyPressed(raylib.KEY_L) and not isInverter then
		if state.L == 16 then state.L = 32 else state.L = 16
		makeDevice
	end if
	if raylib.IsKeyPressed(raylib.KEY_G) then sweep "gate"
	if raylib.IsKeyPressed(raylib.KEY_D) then sweep "drain"
	if raylib.IsKeyPressed(raylib.KEY_C) then
		state.plotA = []; state.plotB = []
	end if
	if raylib.IsKeyPressed(raylib.KEY_Z) then state.zoom = not state.zoom
	redraw
end while
raylib.CloseWindow
