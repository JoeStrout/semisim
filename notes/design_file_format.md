# Design file format, version 1

A design is a volume of construction cells (voxels), normally 256 x 256 x 32: 256 x 256
cells per layer, and 32 layer slots, some of which may be unused. Each cell holds one of
nine materials. The file is text, one line per row of cells (run-length encoded), so a
change to the design changes only the lines of the rows it touches, and `git diff` shows
where it is.

Reader and writer: `proto3d/designfile.ms`; tests: `proto3d/tests_designfile.ms`.

## Example

```
semisim-design 1
title NMOS design, L = 16, W = 8, unit 1 LD
size 40 12 6
unit 1
terminal gate 11 2 0
terminal source 3 3 0
terminal drain 31 3 0
terminal body 0 0 5

layer 0 name top thickness 1 fill o
  2: 11o 18g 11o
  3-8: 3o 6m 2o 18g 2o 6m 3o
  9: 11o 18g 11o

layer 1 name gox thickness 0.5 fill o
  3-8: 3o 6m 22o 6m 3o

layer 2 name si1 thickness 4 fill p
  2-9: 2p 10N 16p 10N 2p

layer 3 name si2 thickness 10 fill p

layer 4 name si3 thickness 10 fill p

layer 5 name base thickness 1 fill m
```

This is `design3d.designMOSFET("n", 16, 8)`, written by `designfile.fromDesign3` (a
small volume, so the example stays short). In the top layer, the source and drain contacts
(`6m`) sit on either side of the polysilicon gate (`18g`). Below the oxide, the N+ wells
(`10N`) are in the P substrate, and the bottom layer is the body contact.

## Lines

The file is a series of lines. Blank lines, and lines whose first non-blank character is
`#` (comments), are ignored. Fields are separated by spaces or tabs, and leading and
trailing blanks are ignored. Comments are not kept when a program rewrites a file.

The header comes first, in this order:

| Line | Meaning |
|---|---|
| `semisim-design 1` | Required first line: the format and its version. |
| `title <text>` | Optional: the rest of the line is the design's title. |
| `size <X> <Y> <Z>` | Cells across (x), rows (y), and layer slots (z). Normally `256 256 32`. |
| `unit <u>` | Side of a construction cell in Debye lengths (LD). Optional; default 1. |
| `terminal <name> <x> <y> <z>` | Names the conductor that contains cell (x, y, z). Any number. |

Then the layers, each a `layer` line followed by its row lines:

```
layer <z> [name <name>] thickness <t> fill <code>
  <y>: <runs>
  <y0>-<y1>: <runs>
```

- `<z>` is the layer's slot, 0 to Z-1. **Slot 0 is the top** of the stack (z grows
  downward, as in the engine). A slot with no `layer` line is unused: it isn't part of
  the device at all, and takes no thickness. Each slot appears at most once.
- `name` is optional: a label for the layer (such as `gox`), one word.
- `thickness` is the layer's physical thickness in LD. It is independent of the cell
  size, and may differ from layer to layer.
- `fill` is the material of every row of the layer that has no row line.
- A row line gives row `y` (or rows `y0` to `y1`, inclusive, all the same) of the layer.
  `<runs>` are run tokens: a material code, optionally preceded by a count (`120.`, `m`).
  The counts must add up to exactly X. Rows run from y = 0 to Y-1, and cells in a row
  from x = 0 to X-1. Row lines for one layer may not overlap.

Names (terminals and layers) are single words: no spaces or `#`.

## Materials

| Code | Material | Engine (`proto3d`) |
|---|---|---|
| `.` | Empty space | `vac` |
| `o` | Silicon dioxide | `ox` |
| `p` | P-type silicon | `si`, C = -1 |
| `P` | P+ silicon | `si`, C = -PLUS (-10) |
| `n` | N-type silicon | `si`, C = +1 |
| `N` | N+ silicon | `si`, C = +PLUS (+10) |
| `g` | N+ polysilicon | `metal`, work-function offset +ln(PLUS / ni) |
| `G` | P+ polysilicon | `metal`, work-function offset -ln(PLUS / ni) |
| `m` | Metal | `metal`, offset 0 |

Codes are case-sensitive and never digits, so a run's count can't be mistaken for a
material.

The engine has no polysilicon yet: until it does, a `g` or `G` cell is an equipotential
conductor with the work function of N+ or P+ polysilicon, which is how the prototype
designs model NMOS and PMOS gates. Both kinds are needed for CMOS: a PMOS gate of N+
poly has a much higher threshold. The engine's values for each code are a table in `designfile.ms`
(`engineMaterials`), which a caller can change; the file itself records only the codes.

## Conductors and terminals

Metal and polysilicon cells (`m`, `g` and `G`) that touch across a face (6-connected, across
layers too) form one conductor. A `terminal` line names the conductor that contains its
cell, which must be `m`, `g` or `G`. Several terminals may give the same name to separate
conductors: they are then one node, joined by an ideal wire. One conductor may not get
two different names. A conductor with no terminal floats, with a name the engine makes
up.

## Canonical form

Programs write files in one canonical form, so that saving a design that hasn't changed
gives the same bytes, and a change to the design changes only the lines it must:

- Header lines in the order above, separated by single spaces. `title` only when there is
  one; `unit` always. Terminals in the order the design keeps them (`fromDesign3` orders
  them by each conductor's first cell, in slot, row, column order).
- A blank line, then the used layers in slot order, each followed by a blank line except
  the last.
- Row lines indented two spaces. A row identical to the fill row is left out. Consecutive
  identical rows are one line, `y0-y1:` (or `y:` for one row). Runs are as long as
  possible; a run of one is written without its count.
- Numbers as MiniScript's `str` writes them (6 significant digits).
- Each line ends in `\n`, with no trailing blanks.

A program keeps each layer's fill as it finds it, rather than choosing the most common
material again on each save. Otherwise, painting over half of a layer could change its
fill and rewrite every line of the layer. The fill changes only when the user or the
editor decides that it should.

## What the presets can't express

The prototype designs use one engine value with no code. `fromDesign3` rounds such
values to the nearest code and reports them in `warnings`:

- **N-well doping 3.** The inverter's N-well is doped 3, to overcompensate the P substrate
  it replaces. As `n` it becomes 1.

Every other design cell of the NMOS and the inverter array comes back from a file
unchanged (`tests_designfile.ms`).

## Size

A standard design is 256 x 256 x 32 (2 million cells). Written raw, that would be about
2 MB. With fills, row ranges and runs, a typical design takes a few kilobytes. Other sizes
are allowed, which keeps test designs small.
