// designfile.ms -- read and write design files (../notes/design_file_format.md).
//
// A DesignFile holds a volume of construction cells: sizeX cells across, sizeY
// rows, sizeZ layer slots (slot 0 the top).  Each used slot is a Layer whose
// rows are strings of sizeX material codes; an unused slot is null.
//
//   df = designfile.parse(lines)       // or designfile.load(path); null on error,
//                                      //   with the reason in designfile.lastError
//   df.get(x, y, z) / df.set(x, y, z, code) / df.fillBox(...)
//   lines = df.format                  // canonical text, a list of lines
//   df.save(path)
//   d3 = df.toDesign3                  // a design3d.Design3, ready to mesh
//   df = designfile.fromDesign3(d3)    // and back (see df.warnings)
//
// parse, format and the editing functions need nothing else; toDesign3 and
// fromDesign3 import design3d (and so the semisim plugin) when first called.

codes = ".opPnNgGm"         // the nine materials, in table order
conductors = "gGm"          // codes that conduct (form nodes)
digits = "0123456789"
lastError = null

fail = function(msg)
	outer.lastError = msg
	return null
end function

//----------------------------------------------------------------------
Layer = {}
Layer.name = null
Layer.thickness = 1
Layer.fill = "."
Layer.rows = null

DesignFile = {}
DesignFile.title = null
DesignFile.unit = 1
DesignFile.warnings = null

// A new, empty design: all slots unused, no terminals.
make = function(sizeX=256, sizeY=256, sizeZ=32, unit=1)
	df = new DesignFile
	df.sizeX = sizeX; df.sizeY = sizeY; df.sizeZ = sizeZ; df.unit = unit
	df.layers = [null] * sizeZ
	df.terminals = []
	df.warnings = []
	return df
end function

// Put a layer (all fill) in slot z, replacing any there; return it.
DesignFile.addLayer = function(z, thickness, fill=".", name=null)
	ly = new Layer
	ly.name = name; ly.thickness = thickness; ly.fill = fill
	ly.rows = [fill * self.sizeX] * self.sizeY
	self.layers[z] = ly
	return ly
end function

// Mark slot z unused.
DesignFile.removeLayer = function(z)
	self.layers[z] = null
end function

// The used slots, top first.
DesignFile.usedSlots = function
	result = []
	for z in range(0, self.sizeZ - 1, 1)
		if self.layers[z] != null then result.push z
	end for
	return result
end function

// Material code at (x, y, z); null in an unused slot.
DesignFile.get = function(x, y, z)
	ly = self.layers[z]
	if ly == null then return null
	return ly.rows[y][x]
end function

DesignFile.set = function(x, y, z, code)
	row = self.layers[z].rows[y]
	self.layers[z].rows[y] = row[:x] + code + row[x+1:]
end function

// Paint cells x0 <= x < x1, y0 <= y < y1 of slot z (or a list of slots).
DesignFile.fillBox = function(x0, x1, y0, y1, z, code)
	if not z isa list then z = [z]
	for zz in z
		ly = self.layers[zz]
		for y in range(y0, y1 - 1, 1)
			row = ly.rows[y]
			ly.rows[y] = row[:x0] + code * (x1 - x0) + row[x1:]
		end for
	end for
end function

DesignFile.addTerminal = function(name, x, y, z)
	self.terminals.push {"name": name, "x": x, "y": y, "z": z}
end function

// The smallest box [x0, x1) x [y0, y1) holding every cell unlike its layer's
// fill, and every terminal, as [x0, x1, y0, y1]; null if there is none.
DesignFile.bounds = function
	x0 = self.sizeX; x1 = 0; y0 = self.sizeY; y1 = 0
	for z in self.usedSlots
		ly = self.layers[z]
		fillRow = ly.fill * self.sizeX
		for y in range(0, self.sizeY - 1, 1)
			row = ly.rows[y]
			if row == fillRow then continue
			if y < y0 then y0 = y
			if y + 1 > y1 then y1 = y + 1
			a = 0
			while row[a] == ly.fill
				a += 1
			end while
			b = self.sizeX
			while row[b - 1] == ly.fill
				b -= 1
			end while
			if a < x0 then x0 = a
			if b > x1 then x1 = b
		end for
	end for
	for t in self.terminals
		if self.layers[t.z].fill == self.layers[t.z].rows[t.y][t.x] and t.x >= x0 and t.x < x1 and t.y >= y0 and t.y < y1 then continue
		if self.layers[t.z].rows[t.y] == self.layers[t.z].fill * self.sizeX then
			// a terminal on a uniform layer (such as the base) needs no room
			continue
		end if
		if t.x < x0 then x0 = t.x
		if t.x + 1 > x1 then x1 = t.x + 1
		if t.y < y0 then y0 = t.y
		if t.y + 1 > y1 then y1 = t.y + 1
	end for
	if x1 <= x0 then return null
	return [x0, x1, y0, y1]
end function

// A copy of the box [x0, x1) x [y0, y1) (every slot), with the terminals in
// it moved with it; a terminal outside it moves to the nearest cell inside
// (so one on a uniform layer, such as the base, stays on it).
DesignFile.cropTo = function(x0, x1, y0, y1)
	df = make(x1 - x0, y1 - y0, self.sizeZ, self.unit)
	df.title = self.title
	for z in self.usedSlots
		src = self.layers[z]
		ly = df.addLayer(z, src.thickness, src.fill, src.name)
		for y in range(y0, y1 - 1, 1)
			ly.rows[y - y0] = src.rows[y][x0:x1]
		end for
	end for
	for t in self.terminals
		x = t.x; y = t.y
		if x < x0 then x = x0
		if x >= x1 then x = x1 - 1
		if y < y0 then y = y0
		if y >= y1 then y = y1 - 1
		if self.layers[t.z].rows[y][x] != self.layers[t.z].rows[t.y][t.x] then
			print "cropTo: terminal " + t.name + " is outside the box"
			return null
		end if
		df.addTerminal t.name, x - x0, y - y0, t.z
	end for
	return df
end function

// A copy trimmed to bounds, plus margin cells on each side (within the volume).
DesignFile.crop = function(margin=4)
	b = self.bounds
	if b == null then return self
	x0 = b[0] - margin; x1 = b[1] + margin; y0 = b[2] - margin; y1 = b[3] + margin
	if x0 < 0 then x0 = 0
	if y0 < 0 then y0 = 0
	if x1 > self.sizeX then x1 = self.sizeX
	if y1 > self.sizeY then y1 = self.sizeY
	return self.cropTo(x0, x1, y0, y1)
end function

//----------------------------------------------------------------------
// Writing

// Run tokens for one row: "120. 16m 120."
encodeRow = function(row)
	toks = []
	n = row.len
	i = 0
	while i < n
		c = row[i]
		j = i + 1
		while j < n and row[j] == c
			j += 1
		end while
		if j - i == 1 then toks.push c else toks.push str(j - i) + c
		i = j
	end while
	return toks.join(" ")
end function

// The canonical text, as a list of lines.
DesignFile.format = function
	lines = ["semisim-design 1"]
	if self.title != null and self.title != "" then lines.push "title " + self.title
	lines.push "size " + self.sizeX + " " + self.sizeY + " " + self.sizeZ
	lines.push "unit " + str(self.unit)
	for t in self.terminals
		lines.push "terminal " + t.name + " " + t.x + " " + t.y + " " + t.z
	end for
	for z in self.usedSlots
		ly = self.layers[z]
		lines.push ""
		s = "layer " + z
		if ly.name != null then s += " name " + ly.name
		lines.push s + " thickness " + str(ly.thickness) + " fill " + ly.fill
		fillRow = ly.fill * self.sizeX
		rows = ly.rows
		y = 0
		while y < self.sizeY
			row = rows[y]
			y1 = y
			while y1 + 1 < self.sizeY and rows[y1 + 1] == row
				y1 += 1
			end while
			if row != fillRow then
				if y1 > y then s = y + "-" + y1 else s = str(y)
				lines.push "  " + s + ": " + encodeRow(row)
			end if
			y = y1 + 1
		end while
	end for
	return lines
end function

DesignFile.save = function(path)
	return file.writeLines(path, self.format)
end function

//----------------------------------------------------------------------
// Reading

// A non-negative integer, or null.
parseInt = function(s)
	if s.len == 0 or s.len > 9 then return null
	for c in s
		if digits.indexOf(c) == null then return null
	end for
	return s.val
end function

// A positive number, or null.
parsePositive = function(s)
	if s.len == 0 then return null
	for c in s
		if "0123456789.eE+-".indexOf(c) == null then return null
	end for
	v = s.val
	if not (v > 0) then return null
	return v
end function

// Split a line into fields (blanks or tabs between them).
fields = function(line)
	result = []
	for f in line.replace(char(9), " ").split(" ")
		if f != "" then result.push f
	end for
	return result
end function

// s without leading and trailing blanks.
trim = function(s)
	s = s.replace(char(9), " ")
	i = 0; j = s.len
	while i < j and s[i] == " "
		i += 1
	end while
	while j > i and s[j - 1] == " "
		j -= 1
	end while
	return s[i:j]
end function

isName = function(s)
	return s.len > 0 and s.indexOf("#") == null
end function

// Decode run tokens into a row of n cells: the row, or an error string
// (a list, to tell it apart).
decodeRow = function(toks, n)
	parts = []
	total = 0
	for tok in toks
		c = tok[-1]
		if codes.indexOf(c) == null then return ["unknown material '" + c + "' in '" + tok + "'"]
		count = 1
		if tok.len > 1 then
			count = parseInt(tok[:-1])
			if count == null or count < 1 then return ["bad run '" + tok + "'"]
		end if
		total += count
		if total > n then return ["row is longer than " + n + " cells"]
		parts.push c * count
	end for
	if total < n then return ["row has " + total + " cells, not " + n]
	return parts.join("")
end function

// Parse a design file from a list of lines (or one string).  Returns a
// DesignFile, or null with the reason in lastError.
parse = function(lines)
	outer.lastError = null
	if lines isa string then lines = lines.replace(char(13), "").split(char(10))
	df = null
	ly = null; z = null
	covered = null      // rows of the current layer given so far
	seen = {}           // header keys seen
	for li in lines.indexes
		line = lines[li]
		where = "line " + (li + 1) + ": "
		f = fields(line)
		if f.len == 0 or f[0][0] == "#" then continue
		key = f[0]
		if df == null then
			if key != "semisim-design" then return fail(where + "not a design file (no 'semisim-design' line)")
			if f.len != 2 or f[1] != "1" then return fail(where + "unsupported version '" + trim(line) + "'")
			df = make(0, 0, 0)
			continue
		end if

		if key == "layer" then
			if not seen.hasIndex("size") then return fail(where + "'layer' before 'size'")
			if f.len < 2 then return fail(where + "'layer' needs a slot")
			z = parseInt(f[1])
			if z == null or z >= df.sizeZ then return fail(where + "bad layer slot '" + f[1] + "'")
			if df.layers[z] != null then return fail(where + "layer " + z + " given twice")
			name = null; thickness = null; fillCode = null
			i = 2
			while i < f.len
				if i + 1 >= f.len then return fail(where + "'" + f[i] + "' needs a value")
				v = f[i + 1]
				if f[i] == "name" and name == null then
					if not isName(v) then return fail(where + "bad layer name '" + v + "'")
					name = v
				else if f[i] == "thickness" and thickness == null then
					thickness = parsePositive(v)
					if thickness == null then return fail(where + "bad thickness '" + v + "'")
				else if f[i] == "fill" and fillCode == null then
					if v.len != 1 or codes.indexOf(v) == null then return fail(where + "bad fill '" + v + "'")
					fillCode = v
				else
					return fail(where + "unexpected '" + f[i] + "'")
				end if
				i += 2
			end while
			if thickness == null then return fail(where + "layer " + z + " has no thickness")
			if fillCode == null then return fail(where + "layer " + z + " has no fill")
			ly = df.addLayer(z, thickness, fillCode, name)
			covered = [false] * df.sizeY
			continue
		end if

		if key[-1] == ":" then
			if ly == null then return fail(where + "row before any 'layer'")
			rng = key[:-1].split("-")
			if rng.len > 2 then return fail(where + "bad rows '" + key + "'")
			y0 = parseInt(rng[0]); y1 = y0
			if rng.len == 2 then y1 = parseInt(rng[1])
			if y0 == null or y1 == null or y1 < y0 or y1 >= df.sizeY then return fail(where + "bad rows '" + key + "'")
			row = decodeRow(f[1:], df.sizeX)
			if row isa list then return fail(where + row[0])
			for y in range(y0, y1)
				if covered[y] then return fail(where + "row " + y + " of layer " + z + " given twice")
				covered[y] = true
				ly.rows[y] = row
			end for
			continue
		end if

		// header lines
		if ly != null then return fail(where + "'" + key + "' after the layers")
		if key == "title" then
			if seen.hasIndex("title") then return fail(where + "second 'title'")
			df.title = trim(trim(line)[5:])
		else if key == "size" then
			if seen.hasIndex("size") then return fail(where + "second 'size'")
			if f.len != 4 then return fail(where + "'size' needs X Y Z")
			n = []
			for s in f[1:]
				v = parseInt(s)
				if v == null or v < 1 then return fail(where + "bad size '" + s + "'")
				n.push v
			end for
			df.sizeX = n[0]; df.sizeY = n[1]; df.sizeZ = n[2]
			df.layers = [null] * n[2]
		else if key == "unit" then
			if seen.hasIndex("unit") then return fail(where + "second 'unit'")
			if f.len != 2 then return fail(where + "'unit' needs one value")
			df.unit = parsePositive(f[1])
			if df.unit == null then return fail(where + "bad unit '" + f[1] + "'")
		else if key == "terminal" then
			if not seen.hasIndex("size") then return fail(where + "'terminal' before 'size'")
			if f.len != 5 or not isName(f[1]) then return fail(where + "'terminal' needs name x y z")
			c = []
			for s in f[2:]
				c.push parseInt(s)
			end for
			if c[0] == null or c[1] == null or c[2] == null or c[0] >= df.sizeX or c[1] >= df.sizeY or c[2] >= df.sizeZ then
				return fail(where + "terminal " + f[1] + " is outside the design")
			end if
			df.addTerminal f[1], c[0], c[1], c[2]
		else
			return fail(where + "unknown line '" + key + "'")
		end if
		seen[key] = true
	end for

	if df == null then return fail("not a design file (no 'semisim-design' line)")
	if not seen.hasIndex("size") then return fail("no 'size' line")
	for t in df.terminals
		c = df.get(t.x, t.y, t.z)
		if c == null or conductors.indexOf(c) == null then
			return fail("terminal " + t.name + " at " + t.x + " " + t.y + " " + t.z + " is not on metal or polysilicon")
		end if
	end for
	return df
end function

load = function(path)
	lines = file.readLines(path)
	if not lines isa list then return fail("cannot read " + path)
	return parse(lines)
end function

//----------------------------------------------------------------------
// Conductors

// Label the conductors: returns [pieceOf, pieces], where pieceOf maps the
// index c = (z*sizeY + y)*sizeX + x of each conductor cell to its piece
// number, and pieces is a list of cell-index lists, each in scan
// order (z, then y, then x), pieces ordered by their first cell.
DesignFile.conductorPieces = function
	X = self.sizeX; Y = self.sizeY; Z = self.sizeZ
	pieceOf = {}
	pieces = []
	layers = self.layers; conds = conductors
	isCond = function(x, y, z)
		ly = layers[z]
		return ly != null and conds.indexOf(ly.rows[y][x]) != null
	end function
	for z in self.usedSlots
		ly = self.layers[z]
		for y in range(0, Y - 1, 1)
			row = ly.rows[y]
			if row.indexOf("m") == null and row.indexOf("g") == null and row.indexOf("G") == null then continue
			for x in range(0, X - 1, 1)
				if conductors.indexOf(row[x]) == null then continue
				c = (z * Y + y) * X + x
				if pieceOf.hasIndex(c) then continue
				k = pieces.len
				members = [c]; pieceOf[c] = k
				qi = 0
				while qi < members.len
					cc = members[qi]; qi += 1
					cx = cc % X; cy = floor(cc / X) % Y; cz = floor(cc / (X * Y))
					for nb in [[cx-1,cy,cz], [cx+1,cy,cz], [cx,cy-1,cz], [cx,cy+1,cz], [cx,cy,cz-1], [cx,cy,cz+1]]
						if nb[0] < 0 or nb[0] >= X or nb[1] < 0 or nb[1] >= Y or nb[2] < 0 or nb[2] >= Z then continue
						c2 = (nb[2] * Y + nb[1]) * X + nb[0]
						if pieceOf.hasIndex(c2) or not isCond(nb[0], nb[1], nb[2]) then continue
						pieceOf[c2] = k
						members.push c2
					end for
				end while
				members.sort
				pieces.push members
			end for
		end for
	end for
	return [pieceOf, pieces]
end function

// Node name of each conductor piece (null: unnamed), from the terminals; or
// null, with lastError, when a piece gets two names.
DesignFile.pieceNames = function(pieceInfo)
	pieceOf = pieceInfo[0]
	names = [null] * pieceInfo[1].len
	for t in self.terminals
		k = pieceOf[(t.z * self.sizeY + t.y) * self.sizeX + t.x]
		if names[k] != null and names[k] != t.name then
			return fail("one conductor is named both " + names[k] + " and " + t.name)
		end if
		names[k] = t.name
	end for
	return names
end function

//----------------------------------------------------------------------
// Conversion to and from design3d designs

// The engine's value of each code: {code: [mat, C, wf]}.
engineMaterials = function
	import "design3d"
	PLUS = design3d.PLUS
	return {
	  ".": ["vac", 0, 0],
	  "o": ["ox", 0, 0],
	  "p": ["si", -1, 0],
	  "P": ["si", -PLUS, 0],
	  "n": ["si", 1, 0],
	  "N": ["si", PLUS, 0],
	  "g": ["metal", 0, design3d.ln(PLUS / design3d.params.ni)],
	  "G": ["metal", 0, -design3d.ln(PLUS / design3d.params.ni)],
	  "m": ["metal", 0, 0]}
end function

// A design3d.Design3 with the used layers, top first (layer names: as in the
// file, or "L<slot>"); metal and polysilicon carry their conductor's name.
// materials: engineMaterials, or a table like it.  Null on error (lastError).
DesignFile.toDesign3 = function(materials=null)
	import "design3d"
	if materials == null then materials = engineMaterials
	used = self.usedSlots
	if used.len == 0 then return fail("the design has no layers")
	spec = []
	for z in used
		ly = self.layers[z]
		name = ly.name
		if name == null then name = "L" + z
		spec.push [name, ly.thickness]
	end for
	X = self.sizeX; Y = self.sizeY
	d = design3d.Design3.make(X, Y, self.unit, spec)
	pinfo = self.conductorPieces
	names = self.pieceNames(pinfo)
	if names == null then return null
	pieceOf = pinfo[0]
	for i in used.indexes
		z = used[i]
		src = self.layers[z]; dst = d.layers[i]
		for y in range(0, Y - 1, 1)
			row = src.rows[y]
			for x in range(0, X - 1, 1)
				m = materials[row[x]]
				k = x * Y + y
				dst.mat[k] = m[0]; dst.C[k] = m[1]; dst.wf[k] = m[2]
				if m[0] == "metal" then dst.node[k] = names[pieceOf[(z * Y + y) * X + x]]
			end for
		end for
	end for
	if self.title != null then d.title = self.title
	return d
end function

// A DesignFile from a design3d.Design3: its layers in slots 0, 1, ... (or
// in a volume of sizeZ slots, if given).  Engine values with no exact code
// are rounded to the nearest (see warnings): silicon by sign and by doping
// above or below sqrt(PLUS); metal with a positive work-function offset to
// "g" (N+ poly), with a negative one to "G" (P+ poly).  One
// terminal per named conductor, at its first cell.
fromDesign3 = function(d, sizeZ=null, materials=null)
	if materials == null then materials = engineMaterials
	if sizeZ == null then sizeZ = d.layers.len
	X = d.cols; Y = d.rows
	df = make(X, Y, sizeZ, d.unit)
	if d.hasIndex("title") then df.title = d.title
	PLUS = materials.N[1]
	warned = {}
	warn = function(msg)
		if warned.hasIndex(msg) then return
		warned[msg] = true
		df.warnings.push msg
	end function
	for z in d.layers.indexes
		src = d.layers[z]
		counts = {}
		rows = []
		for y in range(0, Y - 1, 1)
			parts = []
			for x in range(0, X - 1, 1)
				k = x * Y + y
				mat = src.mat[k]
				if mat == "vac" then
					c = "."
				else if mat == "ox" then
					c = "o"
				else if mat == "metal" then
					c = "m"
					if src.wf[k] != 0 then
						if src.wf[k] > 0 then c = "g" else c = "G"
						if abs(src.wf[k] - materials[c][2]) > 1e-9 then warn "metal with work-function offset " + src.wf[k] + " written as " + c + " (" + materials[c][2] + ")"
					end if
				else if mat == "si" then
					C = src.C[k]
					if C >= sqrt(PLUS) then
						c = "N"
					else if C > 0 then
						c = "n"
					else if C > -sqrt(PLUS) then
						c = "p"
						if C == 0 then warn "intrinsic silicon written as p"
					else
						c = "P"
					end if
					if materials[c][1] != C and C != 0 then warn "silicon doping " + C + " written as " + c + " (" + materials[c][1] + ")"
				else
					return fail("unknown material " + mat)
				end if
				parts.push c
				if counts.hasIndex(c) then counts[c] += 1 else counts[c] = 1
			end for
			rows.push parts.join("")
		end for
		// fill: the most common code (ties: table order)
		best = null
		for c in codes
			if counts.hasIndex(c) and (best == null or counts[c] > counts[best]) then best = c
		end for
		ly = df.addLayer(z, src.thickness, best, src.name)
		ly.rows = rows
	end for

	// terminals: each named conductor, at its first cell
	pinfo = df.conductorPieces
	for members in pinfo[1]
		c = members[0]
		x = c % X; y = floor(c / X) % Y; z = floor(c / (X * Y))
		name = d.layers[z].node[x * Y + y]
		if name == null then continue
		for cc in members
			x2 = cc % X; y2 = floor(cc / X) % Y; z2 = floor(cc / (X * Y))
			n2 = d.layers[z2].node[x2 * Y + y2]
			if n2 != name then return fail("one conductor is labeled both " + name + " and " + n2)
		end for
		df.addTerminal name, x, y, z
	end for
	return df
end function
