// view.ms -- interactive viewer for the 1D prototype.
// Run from this folder:  ../raylib-miniscript view.ms
//
// Keys:  1 2 3          choose device (resistor, P-N junction, MOS capacitor)
//        Left / Right   change the left contact's bias by 1 VT (Shift: 4 VT)
//        0              bias back to zero
//        T              toggle DC / transient mode
//        [ ]            halve / double the transient time step
//        C              clear the I-V plot

import "semi1d"
Device = semi1d.Device
params = semi1d.params

W = 1200; H = 780
raylib.SetConfigFlags raylib.FLAG_MSAA_4X_HINT
raylib.InitWindow W, H, "Semiconductor sandbox: 1D prototype"
raylib.SetTargetFPS 60
raylib.SetExitKey 0

// Text: DejaVu Sans, rasterized once at each size used, so small labels stay
// crisp (raylib's built-in font is hard to read at small sizes).
// (Found relative to this script, so the viewer can run from any folder.)
scriptDir = file.parent(shellArgs[0])
if scriptDir == "" or scriptDir == null then scriptDir = "."
FONT_FILE = file.child(file.child(scriptDir, "fonts"), "DejaVuSans.ttf")
fonts = {}
for size in [12, 14, 16, 22]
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

rgb = function(r, g, b, a=255)
	return {"r": r, "g": g, "b": b, "a": a}
end function

BG = rgb(24, 26, 32)
PANEL = rgb(34, 37, 45)
GRID = rgb(60, 64, 76)
TEXT = rgb(220, 222, 228)
DIM = rgb(140, 145, 158)
ELECTRON = rgb(90, 160, 255)
HOLE = rgb(255, 110, 90)
POTENTIAL = rgb(255, 210, 90)
CHARGE = rgb(150, 230, 140)
DOPING = rgb(150, 150, 160)

fmt = function(x, places=3)
	if x == 0 then return "0"
	if abs(x) >= 1e4 or abs(x) < 1e-2 then
		e = floor(log(abs(x)))
		return str(round(x / 10^e, places)) + "e" + e
	end if
	return str(round(x, places))
end function

//----------------------------------------------------------------------
// Devices

makeDevice = function(which)
	if which == 1 then
		d = Device.make.add("si", 40, 1)
		d.title = "N-type resistor (N = 1)"
	else if which == 2 then
		d = Device.make.add("si", 30, -1).add("si", 30, 1)
		d.title = "P-N junction (NA = ND = 1)"
	else
		d = Device.make.add("ox", 0.5, 0, 0.25).add("si", 40, -1, 0.25)
		d.title = "MOS capacitor (gate | oxide | P-type, NA = 1)"
	end if
	d.build
	d.solveSteady
	return d
end function

state = {}
state.which = 2
state.dev = makeDevice(2)
state.bias = 0
state.transient = false
state.dt = 0.05
state.iv = []
state.status = "ok"

setDevice = function(which)
	state.which = which
	state.dev = makeDevice(which)
	state.bias = 0
	state.iv = []
	state.status = "ok"
end function

// The measured terminal quantity: current for silicon contacts, gate charge
// for a gate (a gate passes no DC current).
isGate = function
	return not state.dev.si[0]
end function

terminalValue = function
	if isGate then return state.dev.leftCharge
	return state.dev.leftCurrent
end function

applyBias = function(v)
	state.bias = v
	state.dev.setBias v, 0
	if state.transient then return
	t0 = time
	ok = state.dev.solveSteady
	ms = round((time - t0) * 1000)
	if ok then state.status = "DC solve " + ms + " ms" else state.status = "DC solve FAILED"
	state.iv.push [v, terminalValue]
end function

//----------------------------------------------------------------------
// Plotting

Plot = {}
Plot.make = function(x, y, w, h, title)
	p = new Plot
	p.x = x; p.y = y; p.w = w; p.h = h; p.title = title
	p.xlo = 0; p.xhi = 1; p.ylo = 0; p.yhi = 1
	return p
end function

Plot.px = function(v)
	return self.x + (v - self.xlo) / (self.xhi - self.xlo) * self.w
end function

Plot.py = function(v)
	f = (v - self.ylo) / (self.yhi - self.ylo)
	if f < -0.02 then f = -0.02
	if f > 1.02 then f = 1.02
	return self.y + self.h - f * self.h
end function

Plot.frame = function(yLabels=null)
	raylib.DrawRectangle self.x, self.y, self.w, self.h, PANEL
	drawText self.title, self.x + 6, self.y - 20, 16, TEXT
	if yLabels == null then yLabels = [self.ylo, self.yhi]
	for v in yLabels
		yy = self.py(v)
		raylib.DrawLine self.x, yy, self.x + self.w, yy, GRID
		drawText fmt(v), self.x - 6 - textWidth(fmt(v), 12), yy - 7, 12, DIM
	end for
end function

Plot.curve = function(xs, ys, color, thick=2)
	pts = []
	for i in xs.indexes
		pts.push [self.px(xs[i]), self.py(ys[i])]
	end for
	for i in range(1, pts.len - 1, 1)
		raylib.DrawLineEx pts[i-1], pts[i], thick, color
	end for
end function

// Auto range with a little headroom; symmetric about zero if asked.
autoRange = function(plot, values, symmetric=false)
	lo = values[0]; hi = values[0]
	for v in values
		if v < lo then lo = v
		if v > hi then hi = v
	end for
	if symmetric then
		m = abs(lo); if abs(hi) > m then m = abs(hi)
		if m < 1e-6 then m = 1e-6
		lo = -m; hi = m
	end if
	if hi - lo < 1e-6 then
		hi += 0.5; lo -= 0.5
	end if
	pad = (hi - lo) * 0.08
	plot.ylo = lo - pad; plot.yhi = hi + pad
end function

//----------------------------------------------------------------------
// Drawing

LEFT = 70; PW = 760

drawDeviceStrip = function(dev, y, h)
	scale = PW / dev.length
	for i in range(1, dev.N)
		x0 = LEFT + (dev.x[i] - dev.h[i]/2) * scale
		w = dev.h[i] * scale + 1
		if not dev.si[i] then
			c = rgb(200, 185, 140)
		else if dev.C[i] >= 0 then
			c = rgb(50, 80, 170)
		else
			c = rgb(170, 60, 60)
		end if
		raylib.DrawRectangle x0, y, w, h, c
	end for
	raylib.DrawRectangle LEFT - 8, y - 4, 8, h + 8, rgb(190, 190, 200)
	raylib.DrawRectangle LEFT + PW, y - 4, 8, h + 8, rgb(190, 190, 200)
	drawText "V = " + fmt(state.bias) + " VT", LEFT - 8, y + h + 6, 14, TEXT
	drawText "ground", LEFT + PW + 8 - textWidth("ground", 14), y + h + 6, 14, TEXT
	legend = "red: P-type   blue: N-type   tan: oxide"
	drawText legend, LEFT + (PW - textWidth(legend, 14))/2, y + h + 6, 14, DIM
end function

drawFields = function(dev)
	xs = []; xsAll = []; phi = []; ln = []; lp = []; lc = []; rho = []
	for i in range(0, dev.N + 1)
		xsAll.push dev.x[i]
		phi.push dev.phi[i]
	end for
	xsAll[-1] = dev.length
	for i in range(1, dev.N)
		if not dev.si[i] then continue
		xs.push dev.x[i]
		ln.push log(dev.n[i])
		lp.push log(dev.p[i])
		lc.push log(abs(dev.C[i]) + 1e-30)
		rho.push dev.p[i] - dev.n[i] + dev.C[i]
	end for

	p = Plot.make(LEFT, 150, PW, 160, "Potential phi (VT)")
	p.xhi = dev.length
	autoRange p, phi
	p.frame
	p.curve xsAll, phi, POTENTIAL

	p = Plot.make(LEFT, 350, PW, 200, "log10 density:  electrons (blue), holes (red), |doping| (gray)")
	p.xhi = dev.length; p.ylo = -14; p.yhi = 2
	p.frame [-12, -8, -4, 0]
	p.curve xs, lc, DOPING, 1
	p.curve xs, ln, ELECTRON
	p.curve xs, lp, HOLE

	p = Plot.make(LEFT, 590, PW, 150, "Space charge p - n + C")
	p.xhi = dev.length
	autoRange p, rho, true
	p.frame [p.ylo / 1.08, 0, p.yhi / 1.08]
	p.curve xs, rho, CHARGE
	drawText "position (Debye lengths)  0 .. " + fmt(dev.length), LEFT, 746, 14, DIM
end function

drawIV = function
	x = 900; y = 150; w = 270; h = 260
	if isGate then
		title = "Gate charge vs bias"
	else
		title = "log10 |I| vs bias"
	end if
	p = Plot.make(x, y, w, h, title)
	p.xlo = -30; p.xhi = 30
	if isGate then
		p.ylo = -12; p.yhi = 22
		labels = [-10, 0, 10, 20]
	else
		p.ylo = -12; p.yhi = 0
		labels = [-12, -8, -4, 0]
	end if
	p.frame labels
	raylib.DrawLine p.px(0), y, p.px(0), y + h, GRID
	for pt in state.iv
		v = pt[1]
		if isGate then
			yv = v
		else
			yv = log(abs(v) + 1e-30)
		end if
		if yv < p.ylo or yv > p.yhi then continue   // off the plot (e.g. I ~ 0)
		col = HOLE
		if v < 0 then col = ELECTRON
		raylib.DrawCircle p.px(pt[0]), p.py(yv), 3, col
	end for
	drawText "-30", x - textWidth("-30", 12)/2, y + h + 4, 12, DIM
	drawText "bias (VT)", x + (w - textWidth("bias (VT)", 12))/2, y + h + 4, 12, DIM
	drawText "30", x + w - textWidth("30", 12)/2, y + h + 4, 12, DIM
	if not isGate then drawText "red: I > 0   blue: I < 0", x, y + h + 20, 12, DIM
end function

drawInfo = function
	dev = state.dev
	x = 900; y = 470
	lines = []
	if state.transient then
		lines.push "Mode: TRANSIENT  (T for DC)"
		lines.push "time  " + fmt(dev.time) + "   dt " + fmt(state.dt)
	else
		lines.push "Mode: DC  (T for transient)"
	end if
	lines.push "bias  " + fmt(state.bias) + " VT  = " + fmt(state.bias * 0.02585) + " V"
	if isGate then
		lines.push "gate charge  " + fmt(dev.leftCharge)
		lines.push "conduction current  0 (oxide)"
		if state.transient then lines.push "gate current  " + fmt(dev.leftCurrent)
	else
		lines.push "current in (left)  " + fmt(dev.leftCurrent)
		lines.push "current out (right) " + fmt(dev.rightCurrent)
	end if
	lines.push state.status
	for i in lines.indexes
		drawText lines[i], x, y + i * 22, 16, TEXT
	end for
	help = ["1 2 3: device", "Left/Right: bias (Shift: x4)", "0: zero bias",
		"T: DC/transient", "[ ]: time step", "C: clear plot"]
	for i in help.indexes
		drawText help[i], x, y + 160 + i * 18, 14, DIM
	end for
end function

//----------------------------------------------------------------------
// Screenshot mode, for checking the display without a person at the keys:
//   view.ms --shot out.png [device] [bias]
// sweeps the bias up to the given value, draws a few frames, saves, quits.

shotFile = null
args = shellArgs
if args.len > 2 and args[1] == "--shot" then
	shotFile = args[2]
	if args.len > 3 then setDevice args[3].val
	target = 12
	if args.len > 4 then target = args[4].val
	v = -24
	while v <= target
		applyBias v
		v += 2
	end while
	applyBias target
end if
frames = 0

//----------------------------------------------------------------------
// Main loop

while not raylib.WindowShouldClose
	frames += 1
	if shotFile != null and frames == 5 then
		raylib.TakeScreenshot shotFile
		break
	end if
	if raylib.IsKeyPressed(raylib.KEY_ONE) then setDevice 1
	if raylib.IsKeyPressed(raylib.KEY_TWO) then setDevice 2
	if raylib.IsKeyPressed(raylib.KEY_THREE) then setDevice 3
	stepSize = 1
	if raylib.IsKeyDown(raylib.KEY_LEFT_SHIFT) or raylib.IsKeyDown(raylib.KEY_RIGHT_SHIFT) then stepSize = 4
	if raylib.IsKeyPressed(raylib.KEY_RIGHT) or raylib.IsKeyPressedRepeat(raylib.KEY_RIGHT) then applyBias state.bias + stepSize
	if raylib.IsKeyPressed(raylib.KEY_LEFT) or raylib.IsKeyPressedRepeat(raylib.KEY_LEFT) then applyBias state.bias - stepSize
	if raylib.IsKeyPressed(raylib.KEY_ZERO) then applyBias 0
	if raylib.IsKeyPressed(raylib.KEY_C) then state.iv = []
	if raylib.IsKeyPressed(raylib.KEY_LEFT_BRACKET) then state.dt /= 2
	if raylib.IsKeyPressed(raylib.KEY_RIGHT_BRACKET) then state.dt *= 2
	if raylib.IsKeyPressed(raylib.KEY_T) then
		state.transient = not state.transient
		if not state.transient then applyBias state.bias
	end if

	if state.transient then
		t0 = time
		if state.dev.step(state.dt) then
			state.status = "step " + round((time - t0) * 1000) + " ms"
		else
			state.status = "time step FAILED"
		end if
	end if

	raylib.BeginDrawing
	raylib.ClearBackground BG
	drawText state.dev.title, LEFT, 14, 22, TEXT
	drawDeviceStrip state.dev, 56, 34
	drawFields state.dev
	drawIV
	drawInfo
	raylib.EndDrawing
end while
raylib.CloseWindow
