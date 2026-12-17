// scale3d.ms -- how the 3D engine's cost grows with device size, on arrays of
// CMOS inverters (design3d.designInverterArray).  Run from this folder:
//   ../raylib-miniscript scale3d.ms [rows stages] [--columns] [--coarse]
//       [--tol t] [--ltol t] [--predict 0|1] [--tile T] [--overlap O] [--refactor N]
//       [--dcstep V]
//       [--dump folder] [--linear N]
// --columns meshes with design3d.meshColumns (else the tensor mesh).  --tol
// and --ltol set the Newton and GMRES tolerances (default 1e-3 each: looser
// than the engine's defaults, and the same outputs to 3 digits); --predict 0
// starts each time step from the last solution, not an extrapolation.
// --tile and --overlap set the tiles' size and overlap, in columns;
// --refactor, the extra GMRES iterations that trigger a tile refactorization;
// --dcstep, the DC continuation's first bias step (VT, default 4).
// Builds the array (rows x stages inverters, L = 8, W = 8), solves DC at VDD 40
// with the input at 0, then ramps the input to 40 VT in 10 steps of dt 4, and
// reports the time each part took.  --dump writes the Jacobians of the step
// that takes the input to 20 to <folder>/arrayRxS_K.bin (for bench/).

import "design3d"
semi3d = design3d.semi3d

args = shellArgs[1:]
nums = []
dumpFolder = null
opts = null
columnMesh = false
tol = 1e-3
predict = 1
ltol = 1e-3
tileOpts = {}
dcStep = 4
i = 0
while i < args.len
	a = args[i]
	if a == "--dump" then
		dumpFolder = args[i + 1]; i += 1
	else if a == "--linear" then
		i += 1
	else if a == "--ltol" then
		ltol = args[i + 1].val; i += 1
	else if a == "--tile" then
		tileOpts.tileSize = args[i + 1].val; i += 1
	else if a == "--dcstep" then
		dcStep = args[i + 1].val; i += 1
	else if a == "--refactor" then
		tileOpts.tileRefactorIters = args[i + 1].val; i += 1
	else if a == "--overlap" then
		tileOpts.tileOverlap = args[i + 1].val; i += 1
	else if a == "--predict" then
		predict = args[i + 1].val; i += 1
	else if a == "--columns" then
		columnMesh = true
	else if a == "--tol" then
		tol = args[i + 1].val; i += 1
	else if a == "--coarse" then
		opts = {"hmaxX": 2, "hmaxY": 2, "hEdgeY": 1}
	else if a.val > 0 then
		nums.push a.val
	end if
	i += 1
end while
rows = 1; stages = 1
if nums.len >= 2 then
	rows = nums[0]; stages = nums[1]
end if

t0 = time
note = function(s)
	print "  [" + round(time - t0, 2) + " s] " + s
end function

des = design3d.designInverterArray(stages, rows)
if columnMesh then
	d = des.meshColumns(opts)
	for r in range(0, rows - 1)
		for k in range(1, stages)
			d.setFloating "r" + r + "n" + k
		end for
	end for
	s = d.size
	print des.title + ": " + s.columns + " columns x " + d.Nz + " = " + s.cells + " cells, " + s.unknowns + " unknowns"
else
	d = design3d.meshInverterArray(des, opts)
	s = d.size
	print des.title + ": " + d.hx.len + "x" + d.hy.len + "x" + d.hz.len + " = " + s.cells + " cells, " + s.unknowns + " unknowns"
end if
note "built (equilibrium)"
solverOpts = {"tol": tol, "reuse": 0.5, "linearTol": ltol, "predict": predict} + tileOpts
semisim.setSolver d.handle, solverOpts
d.solveDC {"vdd": 40}, dcStep
st = semisim.status(d.handle)
note "DC: " + st.solver + " (" + st.tiles + " tiles), " + st.iterCount + " Newton iterations, " + st.factorCount + " factorizations"
last = "r0n" + stages
tStep = time
for k in range(1, 10)
	d.setBias "in", 4 * k
	if k == 5 and dumpFolder != null then
		semisim.setSolver d.handle, {"dumpPath": file.child(dumpFolder, "array" + rows + "x" + stages), "dumpCount": 2}
	end if
	d.step 4
end for
st2 = semisim.status(d.handle)
note "10 steps: " + round((time - tStep) / 10, 3) + " s per step, " +
  (st2.iterCount - st.iterCount) + " Newton iterations, " + (st2.factorCount - st.factorCount) + " factorizations, " +
  (st2.gmresTotal - st.gmresTotal) + " GMRES iterations; " +
  last + " = " + round(d.nodes[last].v, 3)
print "  cumulative: assemble " + round(st2.tAssemble, 2) + " s, factor " + round(st2.tFactor, 2) + " s, solve " + round(st2.tSolve, 2) + " s"
