// tests_designfile.ms -- design files (designfile.ms, ../notes/design_file_format.md).
// Run from this folder:  ../raylib-miniscript tests_designfile.ms
//
// 1. A hand-written file parses to the cells it describes, and is written back
//    in canonical form.
// 2. Random designs: format -> parse -> format gives the same lines, and the
//    same cells; a full 256 x 256 x 32 volume, with its size and speed.
// 3. Malformed files are refused, with the line that is wrong.
// 4. design3d designs (NMOS, inverter array) -> file -> design3d: every design
//    cell (material, doping, node, work function) comes back the same, except
//    what the nine presets can't express, which is reported.

import "designfile"
import "design3d"

failures = 0
check = function(label, ok)
	if ok then
		print "  PASS  " + label
	else
		print "  FAIL  " + label
		outer.failures += 1
	end if
end function

sameCells = function(a, b)
	if a.sizeX != b.sizeX or a.sizeY != b.sizeY or a.sizeZ != b.sizeZ then return false
	for z in range(0, a.sizeZ - 1)
		la = a.layers[z]; lb = b.layers[z]
		if (la == null) != (lb == null) then return false
		if la == null then continue
		if la.rows != lb.rows or la.thickness != lb.thickness or la.fill != lb.fill or la.name != lb.name then return false
	end for
	return true
end function

//----------------------------------------------------------------------
print "1. A hand-written file"
text = [
  "# a comment, then a blank line",
  "",
  "semisim-design 1",
  "title  A test,  with spaces   ",
  "size 10 6 4",
  "unit 0.5",
  "terminal gate 3 2 0",
  "terminal wire 0 1 3",
  "terminal wire 9 4 3",
  "",
  "layer 3 thickness 2 fill p",
  "	1-4:	1m 8p 1m",      // tabs, and an explicit count of 1
  "layer 0 name top thickness 1 fill o",
  "  5: 10o",               // a row the same as the fill
  "  2: 3o 4g 3o",
  "  3: 3o 4g 3o",
  "  0: 9o m",
  "  # comment between rows"]
df = designfile.parse(text)
check "parses " + designfile.lastError, df != null
if df != null then
	check "title, size and unit", df.title == "A test,  with spaces" and df.sizeX == 10 and df.sizeY == 6 and df.sizeZ == 4 and df.unit == 0.5
	check "unused slots", df.usedSlots == [0, 3]
	check "cells", df.get(3, 2, 0) == "g" and df.get(2, 2, 0) == "o" and df.get(9, 0, 0) == "m" and df.get(0, 1, 3) == "m" and df.get(0, 0, 3) == "p" and df.get(0, 0, 1) == null
	expect = [
	  "semisim-design 1",
	  "title A test,  with spaces",
	  "size 10 6 4",
	  "unit 0.5",
	  "terminal gate 3 2 0",
	  "terminal wire 0 1 3",
	  "terminal wire 9 4 3",
	  "",
	  "layer 0 name top thickness 1 fill o",
	  "  0: 9o m",
	  "  2-3: 3o 4g 3o",
	  "",
	  "layer 3 thickness 2 fill p",
	  "  1-4: m 8p m"]
	out = df.format
	check "canonical form", out == expect
	if out != expect then print out.join(char(10))
	// four conductors: the gate, the metal cell at (9, 0, 0) (unnamed), and
	// the two columns of layer 3, both named wire
	pi = df.conductorPieces
	names = df.pieceNames(pi)
	check "conductors and names " + names, names == [null, "gate", "wire", "wire"]
end if

//----------------------------------------------------------------------
print "2. Random designs"
randomDesign = function(X, Y, Z, boxes)
	df = designfile.make(X, Y, Z, 1)
	for z in range(0, Z - 1)
		if rnd < 0.3 then continue
		ly = df.addLayer(z, round(rnd * 10 + 0.1, 2), designfile.codes[floor(rnd * designfile.codes.len)], ["a", null][floor(rnd * 2)])
		for b in range(1, boxes)
			x0 = floor(rnd * X); x1 = x0 + 1 + floor(rnd * (X - x0))
			y0 = floor(rnd * Y); y1 = y0 + 1 + floor(rnd * (Y - y0))
			df.fillBox x0, x1, y0, y1, z, designfile.codes[floor(rnd * designfile.codes.len)]
		end for
		// a few single cells
		for i in range(1, 5)
			df.set floor(rnd * X), floor(rnd * Y), z, designfile.codes[floor(rnd * designfile.codes.len)]
		end for
	end for
	return df
end function
ok = true
for trial in range(1, 30)
	df = randomDesign(1 + floor(rnd * 40), 1 + floor(rnd * 30), 1 + floor(rnd * 6), floor(rnd * 8))
	a = df.format
	df2 = designfile.parse(a)
	if df2 == null then
		print "    trial " + trial + ": " + designfile.lastError
		ok = false
		continue
	end if
	if df2.format != a or not sameCells(df, df2) then
		print "    trial " + trial + " differs"
		ok = false
	end if
end for
check "30 random designs survive format -> parse -> format", ok

df = randomDesign(256, 256, 32, 40)
t0 = time
a = df.format
t1 = time
df2 = designfile.parse(a)
t2 = time
nchars = 0
for s in a
	nchars += s.len + 1
end for
check "256 x 256 x 32, " + df.usedSlots.len + " layers of 40 boxes: " + a.len + " lines, " + round(nchars / 1024) + " KB; format " + round(t1 - t0, 2) + " s, parse " + round(t2 - t1, 2) + " s", df2 != null and df2.format == a and sameCells(df, df2)
path = file.child(file.curdir, "_test.design")
df.save path
df3 = designfile.load(path)
file.delete path
check "save and load", df3 != null and sameCells(df, df3)

//----------------------------------------------------------------------
print "3. Malformed files"
base = ["semisim-design 1", "size 4 3 2", "terminal t 0 0 0", "layer 0 thickness 1 fill m", "layer 1 thickness 1 fill p", "  1: 4n"]
check "the base file parses", designfile.parse(base) != null
bad = function(label, lines, expect)
	df = designfile.parse(lines)
	err = designfile.lastError
	ok = df == null and err != null and err.indexOf(expect) != null
	check label + ": " + err, ok
end function
change = function(i, s)
	result = base[:]
	if s == null then result.remove i else result[i] = s
	return result
end function
bad "not a design file", ["size 4 3 2"], "not a design file"
bad "version 2", change(0, "semisim-design 2"), "unsupported version"
bad "short row", change(5, "  1: 3n"), "row has 3 cells, not 4"
bad "long row", change(5, "  1: 3n 2p"), "longer than 4"
bad "unknown material", change(5, "  1: 3n x"), "unknown material"
bad "zero count", change(5, "  1: 0p 4n"), "bad run"
bad "row out of range", change(5, "  3: 4n"), "bad rows"
bad "backward range", change(5, "  2-1: 4n"), "bad rows"
bad "overlapping rows", base + ["  0-1: 4p"], "given twice"
bad "slot out of range", change(4, "layer 2 thickness 1 fill p"), "bad layer slot"
bad "slot twice", change(4, "layer 0 thickness 1 fill p"), "given twice"
bad "no thickness", change(4, "layer 1 fill p"), "no thickness"
bad "bad thickness", change(4, "layer 1 thickness -1 fill p"), "bad thickness"
bad "bad fill", change(4, "layer 1 thickness 1 fill pp"), "bad fill"
bad "header after layers", base + ["unit 2"], "after the layers"
bad "unknown line", base[:2] + ["colour blue"] + base[2:], "unknown line"
bad "no size", base[:1] + base[3:], "before 'size'"
bad "terminal outside", change(2, "terminal t 4 0 0"), "outside the design"
bad "terminal on silicon", change(2, "terminal t 0 0 1"), "not on metal"
bad "terminal in an unused slot", ["semisim-design 1", "size 4 3 3", "terminal t 0 0 2", "layer 0 thickness 1 fill m"], "not on metal"
two = designfile.parse(base + ["terminal u 1 0 0"])
check "terminal after the layers is refused", two == null
two = designfile.parse(base[:3] + ["terminal u 3 2 0"] + base[3:])
check "two names on one conductor parse...", two != null
if two != null then
	d3 = two.toDesign3
	check "...but don't convert: " + designfile.lastError, d3 == null and designfile.lastError.indexOf("both") != null
end if

//----------------------------------------------------------------------
print "4. design3d designs"
// Compare every design cell of two Design3s; return a list of differences
// (at most a few, as text).
compare = function(a, b, skip=null)
	diffs = []
	if a.cols != b.cols or a.rows != b.rows or a.unit != b.unit or a.layers.len != b.layers.len then return ["shape"]
	for i in a.layers.indexes
		la = a.layers[i]; lb = b.layers[i]
		if la.name != lb.name or la.thickness != lb.thickness then diffs.push "layer " + i
		for k in la.mat.indexes
			if @skip != null and skip(la, k) then continue
			if la.mat[k] != lb.mat[k] or la.C[k] != lb.C[k] or la.node[k] != lb.node[k] or abs(la.wf[k] - lb.wf[k]) > 1e-12 then
				if diffs.len < 5 then diffs.push "layer " + i + " cell " + k + ": " + [la.mat[k], la.C[k], la.node[k], la.wf[k]] + " vs " + [lb.mat[k], lb.C[k], lb.node[k], lb.wf[k]]
			end if
		end for
	end for
	return diffs
end function

nm = design3d.designMOSFET("n", 16, 8)
df = designfile.fromDesign3(nm)
check "NMOS to a file: no warnings " + df.warnings, df.warnings.len == 0
text = df.format
print "    NMOS (" + nm.cols + " x " + nm.rows + " x " + nm.layers.len + "): " + text.len + " lines"
back = designfile.parse(text).toDesign3
diffs = compare(nm, back)
check "NMOS back from the file: every design cell the same " + diffs, diffs.len == 0
check "title", back.title == nm.title

// the inverter array: its N-well, doped 3 (written as n, 1), can't be
// expressed; everything else comes back, PMOS gates (G) included.
inv = design3d.designInverterArray(2, 2, 8, 8)
df = designfile.fromDesign3(inv, 32)
check "inverter array to a file: one warning " + df.warnings, df.warnings.len == 1
check "  in a 32-slot volume", df.sizeZ == 32 and df.usedSlots.len == inv.layers.len
text = df.format
print "    inverter array (" + inv.cols + " x " + inv.rows + " x " + inv.layers.len + "): " + text.len + " lines, " + df.terminals.len + " terminals"
back = designfile.parse(text)
if back != null then back = back.toDesign3
check "converts " + designfile.lastError, back != null
lossy = function(ly, k)
	return ly.mat[k] == "si" and ly.C[k] == 3
end function
diffs = compare(inv, back, @lossy)
check "inverter array back from the file: every other design cell the same " + diffs, diffs.len == 0

print
if failures == 0 then print "All tests passed." else print failures + " FAILED"
