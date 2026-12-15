// semi2d.ms -- 2D drift-diffusion-Poisson prototype: a vertical slice.
//
// Same physics, scaled units and parameters as ../proto1d/semi1d.ms, which
// this imports.  x runs across, z runs down from the top; quantities are per
// unit depth in y.  Cell spacing is uniform in x (per column) and set per row
// in z, so thin layers (gate oxide, surface channel) can be resolved cheaply.
//
// Cells are numbered down each column, c = ix*Nz + iz, and the unknowns of cell
// c are 3c + 0, 1, 2 = phi, n, p.  The Newton Jacobian is then banded with a
// half-bandwidth of about 3*Nz, solved by the semisim plugin's bandSolve.
//
// Materials: "si", "ox", "vac", "metal".  Metal cells are not unknowns.
// Face-connected metal forms one conductor; conductors are joined into nodes
// (electrodes) by name, like net labels on wires that leave the slice, and
// unnamed conductors become nodes of their own.  A face between metal and
// another cell is a boundary condition: an ohmic contact on silicon, or a gate
// on a dielectric (with the metal's work-function offset).  The outer
// boundary of the slice is insulating.
//
// A node is driven (its voltage is prescribed) or floating (its voltage is an
// unknown).  A floating node in DC obeys Kirchhoff's current law if it touches
// silicon, or keeps a fixed charge if it touches only dielectric; in a time
// step its charge changes by the conduction current flowing into it.  Each
// floating node adds one unknown coupled to cells far apart, so the Newton
// system is solved by block elimination around the banded part.

if env.MS_IMPORT_PATH.indexOf("proto1d") == null then
	env.MS_IMPORT_PATH += ":$MS_SCRIPT_DIR/../proto1d"
end if
import "semi1d"

params = semi1d.params
E = semi1d.E
epsOf = semi1d.epsOf
bern = @semi1d.bern
bernD = @semi1d.bernD
neutral = @semi1d.neutral
ln = @semi1d.ln

if not semi1d.useBandSolve then
	print "ERROR: semi2d needs the semisim plugin (run with the engine built in ../build)."
end if

// Which engine builds and solves devices: "native" (the C++ reference engine
// in the semisim plugin) or "script" (this file: the float64 oracle).  Set
// semi2d.engine before building a device; geometry is painted in script
// either way.
engine = "script"
if semi1d.useBandSolve and semisim.hasIndex("create") then engine = "native"

// The native engine does Newton's linear solves in float32 (residuals and
// state stay float64), as notes/gpu_compute.md asks; the script engine's
// precision is params.single (default 0: float64 throughout).
nativeSingle = 1

// Command-line switches, for any script that uses this module:
//   --script   use the script engine
//   --single   float32 linear solves in the script engine too
//   --double   float64 linear solves in the native engine too
if shellArgs.indexOf("--script") != null then engine = "script"
if shellArgs.indexOf("--single") != null then params.single = 1
if shellArgs.indexOf("--double") != null then nativeSingle = 0

// Add v to map[key] (a sparse vector), treating a missing key as 0.
addTo = function(map, key, v)
	if map.hasIndex(key) then map[key] += v else map[key] = v
end function

//----------------------------------------------------------------------
Device = {}

// Start a device on a grid with the given column widths and row heights.
Device.make = function(hx, hz)
	d = new Device
	d.hx = hx; d.hz = hz; d.Nx = hx.len; d.Nz = hz.len
	d.cx = []; pos = 0
	for w in hx
		d.cx.push pos + w/2; pos += w
	end for
	d.width = pos
	d.cz = []; pos = 0
	for h in hz
		d.cz.push pos + h/2; pos += h
	end for
	d.depth = pos
	N = d.Nx * d.Nz
	d.N = N
	d.mat = ["vac"] * N
	d.C = [0] * N
	d.node = [null] * N     // node name painted on metal (may be null)
	d.wf = [0] * N          // work-function offset of metal (VT)
	return d
end function

// Paint the cells whose centers lie in [x0, x1] x [z0, z1].  For metal, node
// names the electrode, and offset is the metal's work-function offset (the
// potential its surface presents to a dielectric, relative to its voltage).
Device.paint = function(x0, x1, z0, z1, material, doping=0, node=null, offset=0)
	for ix in range(0, self.Nx - 1)
		if self.cx[ix] < x0 or self.cx[ix] > x1 then continue
		for iz in range(0, self.Nz - 1)
			if self.cz[iz] < z0 or self.cz[iz] > z1 then continue
			c = ix * self.Nz + iz
			self.mat[c] = material
			if material == "si" then self.C[c] = doping else self.C[c] = 0
			if material == "metal" then
				self.node[c] = node; self.wf[c] = offset
			else
				self.node[c] = null; self.wf[c] = 0
			end if
		end for
	end for
	return self
end function

// Group face-connected metal into conductors, and conductors into nodes by
// name.  Returns false (after printing why) if one conductor has two names.
Device.labelMetal = function
	Nx = self.Nx; Nz = self.Nz; N = self.N
	comp = [-1] * N
	names = []
	self.metalPieces = []     // list of cell lists, one per conductor
	for start in range(0, N - 1)
		if self.mat[start] != "metal" or comp[start] >= 0 then continue
		k = names.len
		name = null
		stack = [start]; comp[start] = k
		members = []
		while stack.len
			c = stack.pop
			members.push c
			if self.node[c] != null then
				if name != null and name != self.node[c] then
					print "ERROR: one piece of metal is labeled both " + name + " and " + self.node[c]
					return false
				end if
				name = self.node[c]
			end if
			ix = floor(c / Nz); iz = c % Nz
			for nb in [[ix-1, iz], [ix+1, iz], [ix, iz-1], [ix, iz+1]]
				if nb[0] < 0 or nb[0] >= Nx or nb[1] < 0 or nb[1] >= Nz then continue
				c2 = nb[0] * Nz + nb[1]
				if self.mat[c2] == "metal" and comp[c2] < 0 then
					comp[c2] = k
					stack.push c2
				end if
			end for
		end while
		if name == null then name = "metal" + (k + 1)
		names.push name
		self.metalPieces.push members
		for c in members
			self.node[c] = name
		end for
	end for
	self.nodes = {}
	for name in names
		if not self.nodes.hasIndex(name) then
			self.nodes[name] = {"name": name, "v": 0, "floating": false, "q0": 0, "ohmic": false}
		end if
	end for
	return true
end function

Device.build = function
	if engine == "native" then return self.buildNative
	if not self.labelMetal then return null
	Nx = self.Nx; Nz = self.Nz; N = self.N
	hx = self.hx; hz = self.hz; mat = self.mat
	self.si = []; self.metal = []; self.eps = []; self.vol = []
	for c in range(0, N - 1)
		ix = floor(c / Nz); iz = c % Nz
		self.si.push mat[c] == "si"
		self.metal.push mat[c] == "metal"
		if mat[c] == "metal" then self.eps.push 0 else self.eps.push epsOf[mat[c]]
		self.vol.push hx[ix] * hz[iz]
	end for
	si = self.si; metal = self.metal; eps = self.eps

	// Faces.  fb = -1 marks a boundary face against metal (node fNode).
	self.fa = []; self.fb = []; self.fT = []; self.fCC = []; self.fAct = []
	self.fNode = []; self.fN0 = []; self.fP0 = []; self.fX = []; self.fOff = []
	for c in range(0, N - 1)
		ix = floor(c / Nz); iz = c % Nz
		for dir in [0, 1]
			if dir == 0 then
				if ix + 1 >= Nx then continue
				c2 = c + Nz; A = hz[iz]; d1 = hx[ix]/2; d2 = hx[ix+1]/2
			else
				if iz + 1 >= Nz then continue
				c2 = c + 1; A = hx[ix]; d1 = hz[iz]/2; d2 = hz[iz+1]/2
			end if
			if metal[c] and metal[c2] then continue
			if metal[c] or metal[c2] then
				if metal[c] then
					a = c2; m = c; da = d2
				else
					a = c; m = c2; da = d1
				end if
				self.fa.push a; self.fb.push -1
				self.fT.push A / (da / eps[a])
				self.fCC.push A / da
				self.fAct.push si[a]
				self.fNode.push self.node[m]
				self.fOff.push self.wf[m]
				if si[a] then
					np = neutral(self.C[a])
					self.fN0.push np[0]; self.fP0.push np[1]
					self.nodes[self.node[m]].ohmic = true
				else
					self.fN0.push 0; self.fP0.push 0
				end if
			else
				self.fa.push c; self.fb.push c2
				self.fT.push A / (d1 / eps[c] + d2 / eps[c2])
				self.fCC.push A / (d1 + d2)
				self.fAct.push si[c] and si[c2]
				self.fNode.push null; self.fN0.push 0; self.fP0.push 0; self.fOff.push 0
			end if
			self.fX.push dir
		end for
	end for
	self.nFaces = self.fa.len

	// Initial state: neutral silicon.
	self.phi = [0] * N; self.n = [0] * N; self.p = [0] * N
	for c in range(0, N - 1)
		if si[c] then
			np = neutral(self.C[c])
			self.n[c] = np[0]; self.p[c] = np[1]
			self.phi[c] = ln(np[0] / params.ni)
		end if
	end for
	self.time = 0
	self.lastDt = null
	self.updateBoundary
	self.solveEquilibrium
	self.saveOld
	return self
end function

// Potential on the metal side of each boundary face: V + ln(n0/ni) for an
// ohmic contact, V + the metal's work-function offset for a gate.
Device.updateBoundary = function
	self.bphi = [0] * self.nFaces
	for f in range(0, self.nFaces - 1)
		if self.fb[f] >= 0 then continue
		v = self.nodes[self.fNode[f]].v
		if self.fAct[f] then
			self.bphi[f] = v + ln(self.fN0[f] / params.ni)
		else
			self.bphi[f] = v + self.fOff[f]
		end if
	end for
	// metal cells show their node's voltage
	for c in range(0, self.N - 1)
		if self.metal[c] then self.phi[c] = self.nodes[self.node[c]].v
	end for
end function

Device.saveOld = function
	self.phiOld = self.phi[:]; self.nOld = self.n[:]; self.pOld = self.p[:]
	self.bphiOld = self.bphi[:]
	self.qOld = {}
	for name in self.nodes.indexes
		self.qOld[name] = self.nodeCharge(name)
	end for
end function

Device.snapshot = function
	volts = {}
	for name in self.nodes.indexes
		volts[name] = self.nodes[name].v
	end for
	return [self.phi[:], self.n[:], self.p[:], volts]
end function

Device.restore = function(snap)
	self.phi = snap[0]; self.n = snap[1]; self.p = snap[2]
	for name in snap[3].indexes
		self.nodes[name].v = snap[3][name]
	end for
	self.updateBoundary
end function

// Make a node driven (at voltage v, or its present voltage).
Device.setDriven = function(name, v=null)
	nd = self.nodes[name]
	nd.floating = false
	if v != null then nd.v = v
	self.updateBoundary
end function

// Make a node floating.  A node touching only dielectric keeps the charge it
// has now (or the given charge, in DC solves).
Device.setFloating = function(name, charge=null)
	nd = self.nodes[name]
	nd.floating = true
	if charge == null then charge = self.nodeCharge(name)
	nd.q0 = charge
end function

Device.floatingNodes = function
	result = []
	for name in self.nodes.indexes
		if self.nodes[name].floating then result.push name
	end for
	return result
end function

// Equilibrium (all nodes at 0 V): nonlinear Poisson with Boltzmann carriers,
// n = ni e^phi, p = ni e^-phi.  One unknown per cell.
Device.solveEquilibrium = function(maxIter=100, tol=1e-11)
	N = self.N; phi = self.phi; si = self.si; metal = self.metal
	vol = self.vol; C = self.C; ni = params.ni
	fa = self.fa; fb = self.fb; fT = self.fT; bphi = self.bphi
	for it in range(1, maxIter)
		rows = []; cols = []; vals = []; R = [0] * N
		for c in range(0, N - 1)
			rows.push c; cols.push c
			if metal[c] then
				vals.push 1
				continue
			end if
			if si[c] then
				nn = ni * E^phi[c]; pp = ni / E^phi[c]
				R[c] = (pp - nn + C[c]) * vol[c]
				vals.push -(pp + nn) * vol[c]
			else
				vals.push 0
			end if
		end for
		for f in range(0, self.nFaces - 1)
			a = fa[f]; b = fb[f]; t = fT[f]
			if b >= 0 then
				u = phi[b] - phi[a]
				R[a] += t*u; R[b] -= t*u
				rows.push a; cols.push a; vals.push -t
				rows.push a; cols.push b; vals.push t
				rows.push b; cols.push b; vals.push -t
				rows.push b; cols.push a; vals.push t
			else
				R[a] += t * (bphi[f] - phi[a])
				rows.push a; cols.push a; vals.push -t
			end if
		end for
		for c in range(0, N - 1)
			R[c] = -R[c]
		end for
		d = semisim.bandSolve(rows, cols, vals, R)
		if d isa error then
			print "ERROR in equilibrium solve: " + d
			return 0
		end if
		maxd = 0
		for c in range(0, N - 1)
			if abs(d[c]) > maxd then maxd = abs(d[c])
		end for
		alpha = 1
		if maxd > 1 then alpha = 1 / maxd
		for c in range(0, N - 1)
			if not metal[c] then phi[c] += alpha * d[c]
		end for
		if maxd < tol then break
	end for
	for c in range(0, N - 1)
		if si[c] then
			self.n[c] = ni * E^phi[c]; self.p[c] = ni / E^phi[c]
		end if
	end for
	return it
end function

// Fully coupled Newton on (phi, n, p) and the floating-node voltages, for one
// backward-Euler step of length dt, or for steady state if dt is null.
// Returns the iteration count, or 0 if it did not converge (the caller must
// then restore the state).
Device.newton = function(dt=null, maxIter=30, tol=1e-8)
	N = self.N; M = 3 * N
	phi = self.phi; n = self.n; p = self.p
	si = self.si; metal = self.metal; vol = self.vol; C = self.C
	nOld = self.nOld; pOld = self.pOld
	fa = self.fa; fb = self.fb; fT = self.fT; fCC = self.fCC; fAct = self.fAct
	fN0 = self.fN0; fP0 = self.fP0; fNode = self.fNode
	ni = params.ni; ni2 = ni*ni; tau = params.tau; mun = params.mun; mup = params.mup
	fl = self.floatingNodes
	K = fl.len
	kOf = {}
	for k in range(0, K - 1, 1)
		kOf[fl[k]] = k
	end for
	for it in range(1, maxIter)
		bphi = self.bphi
		rr = []; cc = []; vv = []; R = [0] * M
		// floating-node coupling: B (columns), C (rows), D, and residuals G
		Bk = []; Ck = []; G = []; Dm = []
		for k in range(0, K - 1, 1)
			Bk.push {}; Ck.push {}
			Dm.push [0] * K
			nd = self.nodes[fl[k]]
			if dt != null then
				G.push -self.qOld[fl[k]]
			else if nd.ohmic then
				G.push 0
			else
				G.push -nd.q0
			end if
		end for
		// cell terms
		for c in range(0, N - 1)
			a = 3*c
			if not si[c] then
				// n and p are not unknowns here (kept at 0); phi too in metal
				rr.push a+1; cc.push a+1; vv.push 1
				rr.push a+2; cc.push a+2; vv.push 1
				if metal[c] then
					rr.push a; cc.push a; vv.push 1
				end if
				continue
			end if
			hv = vol[c]; nc = n[c]; pc = p[c]
			R[a] += (pc - nc + C[c]) * hv
			rr.push a; cc.push a+1; vv.push -hv
			rr.push a; cc.push a+2; vv.push hv
			D = tau * (nc + pc + 2*ni)
			U = (nc*pc - ni2) / D
			dUdn = hv * (pc - tau*U) / D; dUdp = hv * (nc - tau*U) / D
			R[a+1] += hv*U; R[a+2] += hv*U
			if dt != null then
				R[a+1] += hv * (nc - nOld[c]) / dt
				R[a+2] += hv * (pc - pOld[c]) / dt
			end if
			rr.push a+1; cc.push a+1
			if dt != null then vv.push dUdn + hv/dt else vv.push dUdn
			rr.push a+1; cc.push a+2; vv.push dUdp
			rr.push a+2; cc.push a+1; vv.push dUdn
			rr.push a+2; cc.push a+2
			if dt != null then vv.push dUdp + hv/dt else vv.push dUdp
		end for
		// face terms
		for f in range(0, self.nFaces - 1)
			ca = fa[f]; cb = fb[f]; t = fT[f]
			a = 3*ca
			k = null
			if cb >= 0 then
				b = 3*cb
				u = phi[cb] - phi[ca]
				R[a] += t*u; R[b] -= t*u
				rr.push a; cc.push a; vv.push -t
				rr.push a; cc.push b; vv.push t
				rr.push b; cc.push b; vv.push -t
				rr.push b; cc.push a; vv.push t
			else
				u = bphi[f] - phi[ca]
				R[a] += t*u
				rr.push a; cc.push a; vv.push -t
				if kOf.hasIndex(fNode[f]) then
					// a floating node's face: u depends on its voltage
					k = kOf[fNode[f]]
					addTo Bk[k], a, t
					if dt != null or not self.nodes[fl[k]].ohmic then
						// charge on the node: Q = sum of t*u over its faces
						G[k] += t*u
						addTo Ck[k], a, -(t)
						Dm[k][k] += t
					end if
				end if
			end if
			if not fAct[f] then continue
			if cb >= 0 then
				nB = n[cb]; pB = p[cb]
			else
				nB = fN0[f]; pB = fP0[f]
			end if
			cn = mun * fCC[f]; cp = mup * fCC[f]
			Bp = bern(u); Bm = bern(-u); dBp = bernD(u); dBm = bernD(-u)
			Fn = cn * (n[ca]*Bm - nB*Bp)
			Fn_nA = cn*Bm; Fn_nB = -cn*Bp; Fn_u = -cn * (n[ca]*dBm + nB*dBp)
			Fp = cp * (p[ca]*Bp - pB*Bm)
			Fp_pA = cp*Bp; Fp_pB = -cp*Bm; Fp_u = cp * (p[ca]*dBp + pB*dBm)
			// outflow from cell a; d/dphi_a = -d/du, d/dphi_b (or V) = +d/du
			R[a+1] += Fn; R[a+2] += Fp
			rr.push a+1; cc.push a+1; vv.push Fn_nA
			rr.push a+1; cc.push a; vv.push -Fn_u
			rr.push a+2; cc.push a+2; vv.push Fp_pA
			rr.push a+2; cc.push a; vv.push -Fp_u
			if k != null then
				addTo Bk[k], a+1, Fn_u
				addTo Bk[k], a+2, Fp_u
				// conduction current from the node into the device: Fn - Fp.
				// DC: it sums to zero (KCL).  Time step: dt times it is added
				// to the charge balance Q - Qold.
				w = 1
				if dt != null then w = dt
				G[k] += w * (Fn - Fp)
				addTo Ck[k], a+1, w * Fn_nA
				addTo Ck[k], a+2, -(w * Fp_pA)
				addTo Ck[k], a, -(w * (Fn_u - Fp_u))
				Dm[k][k] += w * (Fn_u - Fp_u)
			end if
			if cb < 0 then continue
			rr.push a+1; cc.push b+1; vv.push Fn_nB
			rr.push a+1; cc.push b; vv.push Fn_u
			rr.push a+2; cc.push b+2; vv.push Fp_pB
			rr.push a+2; cc.push b; vv.push Fp_u
			// inflow to cell b
			R[b+1] -= Fn; R[b+2] -= Fp
			rr.push b+1; cc.push b+1; vv.push -Fn_nB
			rr.push b+1; cc.push b; vv.push -Fn_u
			rr.push b+1; cc.push a+1; vv.push -Fn_nA
			rr.push b+1; cc.push a; vv.push Fn_u
			rr.push b+2; cc.push b+2; vv.push -Fp_pB
			rr.push b+2; cc.push b; vv.push -Fp_u
			rr.push b+2; cc.push a+2; vv.push -Fp_pA
			rr.push b+2; cc.push a; vv.push Fp_u
		end for
		for r in range(0, M - 1)
			R[r] = -R[r]
		end for
		// Solve [A B; C D] [dx; dv] = -[R; G] by block elimination:
		// Y = A^-1 [-R, B], then (D - C Y_B) dv = -G - C y_R, dx = y_R - Y_B dv.
		rhsList = [R]
		for k in range(0, K - 1, 1)
			col = [0] * M
			for i in Bk[k].indexes
				col[i] = Bk[k][i]
			end for
			rhsList.push col
		end for
		if K == 0 then
			d = semisim.bandSolve(rr, cc, vv, R, params.single)
			if d isa error then return 0
			dv = []
		else
			Y = semisim.bandSolve(rr, cc, vv, rhsList, params.single)
			if Y isa error then return 0
			d = Y[0]
			S = Matrix.ofSize(K, K)
			s = Matrix.ofSize(K, 1)
			for k in range(0, K - 1)
				acc = -G[k]
				for i in Ck[k].indexes
					acc -= Ck[k][i] * d[i]
				end for
				s.setElem k, 0, acc
				for j in range(0, K - 1)
					acc = Dm[k][j]
					yj = Y[j + 1]
					for i in Ck[k].indexes
						acc -= Ck[k][i] * yj[i]
					end for
					S.setElem k, j, acc
				end for
			end for
			dv = S.solve(s).getColumn(0)
			for j in range(0, K - 1)
				yj = Y[j + 1]; vj = dv[j]
				for i in range(0, M - 1)
					d[i] -= yj[i] * vj
				end for
			end for
		end if
		// damped update: potential steps of at most 1 VT; densities may fall
		// by at most a factor of 10 per iteration
		maxPhi = 0; maxRel = 0
		for c in range(0, N - 1)
			if abs(d[3*c]) > maxPhi then maxPhi = abs(d[3*c])
		end for
		for v in dv
			if abs(v) > maxPhi then maxPhi = abs(v)
		end for
		alpha = 1
		if maxPhi > 1 then alpha = 1 / maxPhi
		for c in range(0, N - 1)
			if metal[c] then continue
			a = 3*c
			phi[c] += alpha * d[a]
			if not si[c] then continue
			rel = abs(d[a+1]) / n[c]
			if rel > maxRel then maxRel = rel
			v = n[c] + alpha * d[a+1]
			if v < n[c] / 10 then v = n[c] / 10
			n[c] = v
			rel = abs(d[a+2]) / p[c]
			if rel > maxRel then maxRel = rel
			v = p[c] + alpha * d[a+2]
			if v < p[c] / 10 then v = p[c] / 10
			p[c] = v
		end for
		if K > 0 then
			for k in range(0, K - 1)
				self.nodes[fl[k]].v += alpha * dv[k]
			end for
			self.updateBoundary
		end if
		self.lastIterations = it
		if maxPhi < tol and maxRel < tol then return it
	end for
	return 0
end function

// DC solve at new driven-node voltages (a map of name: V; others unchanged), by
// continuation from the present solution: the bias moves in steps, halved
// whenever Newton fails.  Floating nodes find their own voltages.  Returns 1
// on success; on failure the device keeps the last bias it solved.
Device.solveDC = function(biases={}, maxStep=4)
	start = {}; target = {}; dmax = 0
	for name in self.nodes.indexes
		if self.nodes[name].floating then continue
		start[name] = self.nodes[name].v
		if biases.hasIndex(name) then target[name] = biases[name] else target[name] = start[name]
		if abs(target[name] - start[name]) > dmax then dmax = abs(target[name] - start[name])
	end for
	frac = 0
	step = 1
	if dmax > maxStep then step = maxStep / dmax
	self.newtonTotal = 0
	while true
		try = frac + step
		if try > 1 then try = 1
		for name in start.indexes
			self.nodes[name].v = start[name] + try * (target[name] - start[name])
		end for
		self.updateBoundary
		snap = self.snapshot
		it = self.newton(null)
		if it then
			frac = try
			self.newtonTotal += it
			if frac >= 1 then break
			if it < 6 then step *= 1.5
		else
			self.restore snap
			step /= 2
			if step * dmax < 1e-3 or dmax == 0 then
				for name in start.indexes
					self.nodes[name].v = start[name] + frac * (target[name] - start[name])
				end for
				self.updateBoundary
				print "WARNING: DC solve failed; stopped at " + round(frac*100) + "% of the bias change"
				return 0
			end if
		end if
	end while
	self.lastDt = null
	self.saveOld
	return 1
end function

// Set a driven node's voltage for the next time step.
Device.setBias = function(name, v)
	self.nodes[name].v = v
	self.updateBoundary
end function

// One backward-Euler time step to the present driven-node voltages, retried
// as two half steps if Newton fails.
Device.step = function(dt, depth=0)
	snap = self.snapshot
	if self.newton(dt) then
		self.stepStartPhi = self.phiOld
		self.stepStartBphi = self.bphiOld
		self.saveOld
		self.time += dt
		self.lastDt = dt
		return 1
	end if
	self.restore snap
	if depth > 12 then
		print "ERROR: time step rejected down to dt = " + dt
		return 0
	end if
	return self.step(dt/2, depth+1) and self.step(dt/2, depth+1)
end function

//----------------------------------------------------------------------
// Observables

// Conventional current flowing from a node into the device (conduction, plus
// displacement current after a time step).  Zero for a floating node.
Device.terminalCurrent = function(name)
	I = 0
	for f in range(0, self.nFaces - 1)
		if self.fNode[f] != name then continue
		a = self.fa[f]
		if self.fAct[f] then
			u = self.phi[a] - self.bphi[f]     // from the metal toward the cell
			cn = params.mun * self.fCC[f]; cp = params.mup * self.fCC[f]
			gn = cn * (self.fN0[f]*bern(-u) - self.n[a]*bern(u))
			gp = cp * (self.fP0[f]*bern(u) - self.p[a]*bern(-u))
			I += gp - gn
		end if
		if self.lastDt != null then
			dNow = -self.fT[f] * (self.phi[a] - self.bphi[f])
			dOld = -self.fT[f] * (self.stepStartPhi[a] - self.stepStartBphi[f])
			I += (dNow - dOld) / self.lastDt
		end if
	end for
	return I
end function

// Conduction current only (from the node into the device).
Device.conductionCurrent = function(name)
	saved = self.lastDt
	self.lastDt = null
	I = self.terminalCurrent(name)
	self.lastDt = saved
	return I
end function

// Charge on a node's metal (Gauss's law over its faces).
Device.nodeCharge = function(name)
	Q = 0
	for f in range(0, self.nFaces - 1)
		if self.fNode[f] == name then Q += self.fT[f] * (self.bphi[f] - self.phi[self.fa[f]])
	end for
	return Q
end function

// Conventional conduction current density components per cell, [Jx, Jz]
// lists, averaged from the cell's faces (for display).  carrier: "n", "p" or
// "both".
Device.currentDensity = function(carrier="both")
	N = self.N
	jx = [0] * N; jz = [0] * N; wx = [0] * N; wz = [0] * N
	for f in range(0, self.nFaces - 1)
		if not self.fAct[f] then continue
		a = self.fa[f]; b = self.fb[f]
		if b >= 0 then
			u = self.phi[b] - self.phi[a]; nB = self.n[b]; pB = self.p[b]
		else
			u = self.bphi[f] - self.phi[a]; nB = self.fN0[f]; pB = self.fP0[f]
		end if
		cn = params.mun * self.fCC[f]; cp = params.mup * self.fCC[f]
		J = 0
		if carrier != "p" then J -= cn * (self.n[a]*bern(-u) - nB*bern(u))
		if carrier != "n" then J += cp * (self.p[a]*bern(u) - pB*bern(-u))
		// per unit area: divide by the cross-section of cell a in that direction
		ix = floor(a / self.Nz); iz = a % self.Nz
		if self.fX[f] == 0 then
			J /= self.hz[iz]
			jx[a] += J; wx[a] += 1
			if b >= 0 then
				jx[b] += J; wx[b] += 1
			end if
		else
			J /= self.hx[ix]
			jz[a] += J; wz[a] += 1
			if b >= 0 then
				jz[b] += J; wz[b] += 1
			end if
		end if
	end for
	for c in range(0, N - 1)
		if wx[c] then jx[c] /= wx[c]
		if wz[c] then jz[c] /= wz[c]
	end for
	return [jx, jz]
end function

// Cell index at a physical position.
Device.cellAt = function(x, z)
	ix = 0
	while ix < self.Nx - 1 and self.cx[ix] + self.hx[ix]/2 < x
		ix += 1
	end while
	iz = 0
	while iz < self.Nz - 1 and self.cz[iz] + self.hz[iz]/2 < z
		iz += 1
	end while
	return ix * self.Nz + iz
end function

//----------------------------------------------------------------------
// The native engine, behind the same interface.  The C++ device lives in
// self.handle; after each call, pull copies its state (fields, node voltages,
// iteration counts) into the same members the script engine keeps.

NativeDevice = new Device

Device.buildNative = function
	p = {}
	for k in params.indexes
		p[k] = params[k]
	end for
	p.single = nativeSingle
	h = semisim.create(self.hx, self.hz, self.mat, self.C, self.node, self.wf, p)
	if h isa error then
		print "ERROR: " + h
		return null
	end if
	self.__isa = NativeDevice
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

// Name every metal cell after its node (the engine names unnamed conductors
// "metalK", in the order it finds them).
NativeDevice.labelCells = function
	k = 0
	for piece in self.metalPieces
		k += 1
		name = null
		for c in piece
			if self.node[c] != null then name = self.node[c]
		end for
		if name == null then name = "metal" + k
		for c in piece
			self.node[c] = name
		end for
	end for
end function

NativeDevice.pull = function
	h = self.handle
	f = semisim.fields(h)
	self.phi = f.phi; self.n = f.n; self.p = f.p
	for nd in semisim.nodes(h)
		m = self.nodes[nd.name]
		m.v = nd.v; m.floating = nd.floating; m.q0 = nd.q0; m.ohmic = nd.ohmic
	end for
	s = semisim.status(h)
	self.time = s.time; self.lastDt = s.lastDt
	self.newtonTotal = s.newtonTotal; self.lastIterations = s.lastIterations
	self.message = s.message
end function

NativeDevice.solveDC = function(biases={}, maxStep=4)
	ok = semisim.solveDC(self.handle, biases, maxStep)
	self.pull
	if not ok then print "WARNING: " + self.message
	return ok
end function

NativeDevice.setBias = function(name, v)
	semisim.setNode self.handle, name, v
	self.pull
end function

NativeDevice.setDriven = function(name, v=null)
	semisim.setNode self.handle, name, v, 0
	self.pull
end function

NativeDevice.setFloating = function(name, charge=null)
	semisim.setNode self.handle, name, null, 1, charge
	self.pull
end function

NativeDevice.step = function(dt)
	ok = semisim.step(self.handle, dt)
	self.pull
	if not ok then print "ERROR: " + self.message
	return ok
end function

NativeDevice.terminalCurrent = function(name)
	return semisim.current(self.handle, name)
end function

NativeDevice.conductionCurrent = function(name)
	return semisim.current(self.handle, name, 1)
end function

NativeDevice.nodeCharge = function(name)
	return semisim.charge(self.handle, name)
end function

NativeDevice.currentDensity = function(carrier="both")
	return semisim.currentDensity(self.handle, carrier)
end function

NativeDevice.newton = function(dt=null)
	print "ERROR: NativeDevice.newton is not available; use solveDC or step"
	return 0
end function

//----------------------------------------------------------------------
// Device builders

PLUS = 10       // heavy (N+ / P+) doping
JUNCTION = 4    // source/drain well depth (LD)

// Rows for segments of the given thicknesses, each split into equal rows of
// about the given height times scale (at least one row per segment, so the
// segment boundaries stay where they are).
gradedRows = function(segments, scale=1)
	hz = []
	for seg in segments
		count = round(seg[0] / (seg[1] * scale))
		if count < 1 then count = 1
		hz += [seg[0] / count] * count
	end for
	return hz
end function

// Row heights: a top layer (gate electrodes, passivation), the gate oxide,
// silicon graded from fine at the surface to coarse below, and a body contact.
// Segment boundaries at depths 4 (source/drain junctions) and 14 (inverter
// N-well); rowScale > 1 makes the silicon rows coarser, or rowScale = [s, d]
// scales the top 6 LD of silicon by s and the rest by d.
mosRows = function(tox=0.5, rowScale=1)
	hz = [1, tox/2, tox/2]
	if rowScale isa list then
		// [surface scale (top 6 LD), deep scale]
		hz += gradedRows([[2, 0.25], [2, 0.5], [2, 0.5]], rowScale[0])
		hz += gradedRows([[6, 1], [2, 2], [10, 2]], rowScale[1])
	else
		hz += gradedRows([[2, 0.25], [2, 0.5], [2, 0.5], [6, 1], [2, 2], [10, 2]], rowScale)
	end if
	hz.push 1
	return hz
end function

// Start a device on MOS rows, with oxide on top, silicon of the given doping
// below, and the body contact (node "body", or bodyName) along the bottom.
mosBase = function(width, bodyDoping, tox=0.5, dx=0.5, bodyName="body", rowScale=1)
	d = Device.make([dx] * round(width / dx), mosRows(tox, rowScale))
	d.zOx = 1; d.zSi = 1 + tox; d.tox = tox
	zBody = d.depth - 1
	d.paint 0, width, 0, d.zSi, "ox"
	d.paint 0, width, d.zSi, zBody, "si", bodyDoping
	d.paint 0, width, zBody, d.depth, "metal", 0, bodyName
	return d
end function

// Paint one MOSFET into a device made by mosBase: heavily doped wells of type
// kind ("n" or "p") at x0 .. x0+well and after a gap L, contacts on them named
// leftName and rightName, and a gate named gateName over the channel with the
// work function of heavily doped polysilicon of the same type (as in CMOS).
paintMOSFET = function(d, x0, kind, L, leftName, gateName, rightName, well=10)
	if kind == "n" then sgn = 1 else sgn = -1
	xr = x0 + well + L
	d.paint x0, x0 + well, d.zSi, d.zSi + JUNCTION, "si", sgn * PLUS
	d.paint xr, xr + well, d.zSi, d.zSi + JUNCTION, "si", sgn * PLUS
	d.paint x0 + 1, x0 + well - 3, 0, d.zSi, "metal", 0, leftName
	d.paint xr + 3, xr + well - 1, 0, d.zSi, "metal", 0, rightName
	d.paint x0 + well - 1, xr + 1, 0, d.zOx, "metal", 0, gateName, sgn * ln(PLUS / params.ni)
end function

// A single MOSFET cross-section: kind "n" (N+ source/drain in a P body) or
// "p".  L: channel length (gap between the source and drain wells), in LD.
makeMOSFET = function(kind="n", L=16, tox=0.5, dx=0.5, rowScale=1)
	margin = 2; well = 10
	if kind == "n" then sgn = 1 else sgn = -1
	d = mosBase(margin + well + L + well + margin, -sgn, tox, dx, "body", rowScale)
	paintMOSFET d, margin, kind, L, "source", "gate", "drain", well
	d.kind = kind; d.L = L
	d.title = kind.upper + "MOS, L = " + L + " LD, tox = " + tox + " LD"
	return d.build
end function

// A CMOS inverter cross-section: an NMOS in the P substrate (source "gnd") and
// a PMOS in an N-well (source "vdd", well tapped to "vdd"), drains joined as
// "out" and gates as "in".  The substrate contact is "gnd".  "out" starts
// floating; the supplies start at 0 (set vdd with solveDC).
//
// The N-well must be deep and doped enough that the well/substrate depletion
// region does not reach the PMOS wells, and gap (between each MOSFET and the
// N-well edge) wide enough for the lateral junctions: otherwise current
// punches through to the substrate.  (A well of doping 1 and depth 10 leaked
// about 1.4 units of current at VDD = 40 VT, through the parasitic vertical
// PNP under the PMOS source.)
makeInverter = function(L=12, gap=10, nwell=3, wellDepth=14, tox=0.5, dx=0.5, rowScale=1)
	margin = 2; well = 8; tap = 4
	xn = margin
	xw = xn + well + L + well + gap        // N-well edge
	xp = xw + gap
	xt = xp + well + L + well + 2          // N+ well tap
	width = xt + tap + margin
	d = mosBase(width, -1, tox, dx, "gnd", rowScale)
	d.paint xw, width, d.zSi, d.zSi + wellDepth, "si", nwell     // N-well
	paintMOSFET d, xn, "n", L, "gnd", "in", "out", well
	paintMOSFET d, xp, "p", L, "out", "in", "vdd", well
	d.paint xt, xt + tap, d.zSi, d.zSi + JUNCTION, "si", PLUS
	d.paint xt + 1, xt + tap - 1, 0, d.zSi, "metal", 0, "vdd"
	d.title = "CMOS inverter, L = " + L + " LD"
	d.L = L
	if d.build == null then return null
	d.setFloating "out"
	return d
end function

// A uniformly doped bar with metal contacts at both ends (a 2D resistor).
makeResistor = function(length=20, thickness=6, doping=1)
	hx = [1] + [0.5] * round(length / 0.5) + [1]
	hz = [0.25] * 4 + [0.5] * 4 + [1] * round(thickness - 3)
	d = Device.make(hx, hz)
	d.paint 0, d.width, 0, d.depth, "si", doping
	d.paint 0, 1, 0, d.depth, "metal", 0, "left"
	d.paint d.width - 1, d.width, 0, d.depth, "metal", 0, "right"
	d.title = "Resistor, " + length + " x " + d.depth + " LD"
	d.length = length
	return d.build
end function

// Three parallel plates separated by oxide gaps g1 (top) and g2 (bottom):
// nodes "top", "mid", "bottom".
makeCapacitorStack = function(g1=4, g2=4, width=4)
	hz = [1] + [0.5] * round(g1 / 0.5) + [1] + [0.5] * round(g2 / 0.5) + [1]
	d = Device.make([1] * width, hz)
	d.paint 0, width, 0, d.depth, "ox"
	d.paint 0, width, 0, 1, "metal", 0, "top"
	d.paint 0, width, 1 + g1, 2 + g1, "metal", 0, "mid"
	d.paint 0, width, d.depth - 1, d.depth, "metal", 0, "bottom"
	d.title = "Capacitor stack"
	return d.build
end function
