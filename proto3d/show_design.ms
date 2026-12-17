// show_design.ms -- print a design file's layers as raw characters (y = 0 at
// the bottom, as in a plan view), cropped to the design's bounds.
// Run from this folder:  ../raylib-miniscript show_design.ms file [slot ...]
// With no slots, prints every used layer.

import "designfile"

args = shellArgs[1:]
if args.len == 0 then
	print "usage: show_design.ms file [slot ...]"
	exit
end if
path = args[0]
if not file.exists(path) and file.exists(path + ".design") then path += ".design"
if not file.exists(path) then path = file.child(file.child(file.curdir, "designs"), args[0] + ".design")
df = designfile.load(path)
if df == null then
	print designfile.lastError
	exit
end if
b = df.bounds
if b == null then b = [0, df.sizeX, 0, df.sizeY]
slots = df.usedSlots
if args.len > 1 then
	slots = []
	for s in args[1:]
		slots.push s.val
	end for
end if
print df.title + "  (x " + b[0] + "-" + (b[1] - 1) + ", y " + b[2] + "-" + (b[3] - 1) + ")"
for t in df.terminals
	print "  terminal " + t.name + " at " + t.x + " " + t.y + " " + t.z
end for
for z in slots
	ly = df.layers[z]
	if ly == null then continue
	name = ly.name
	if name == null then name = ""
	print
	print "layer " + z + " " + name + " (fill " + ly.fill + ")"
	for y in range(b[3] - 1, b[2])
		print ("   " + y)[-4:] + " " + ly.rows[y][b[0]:b[1]]
	end for
end for
