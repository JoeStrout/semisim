// semi1d.ms -- 1D drift-diffusion-Poisson prototype.
//
// A prototype of the engine described in notes/semiconductor_simulation_design.md,
// reduced to one dimension.  Cell-centered finite volumes, Scharfetter-Gummel
// carrier fluxes, SRH recombination, Gummel iteration, backward Euler in time.
//
// Scaled units throughout:
//   potential     thermal voltages VT (about 25.9 mV at room temperature)
//   density       the reference doping N0 ("moderate" doping is 1)
//   length        Debye lengths LD = sqrt(eps_si VT / (q N0))
//   permittivity  relative to silicon (silicon = 1, oxide = 3.9/11.7)
//   mobility      relative to a reference mobility mu0; D = mu (Einstein)
//   time          LD^2 / (mu0 VT)
//   current       q N0 mu0 VT / LD (per unit area), conventional, +x direction
// With these, Poisson is  -d/dx(eps dphi/dx) = p - n + C,  C = ND - NA.
//
// Arrays have N+2 entries: cells 1..N are unknowns, while index 0 and N+1 are
// ghost cells holding the left and right contacts (thickness 0).  Face k lies
// between cell k and cell k+1, for k = 0..N.
//
// Numbers in MiniScript are doubles; this prototype is the float64 reference.

E = 2.718281828459045

params = {}
params.ni = 1e-5      // intrinsic density (real silicon: ~1e-7 of moderate doping)
params.mun = 1        // electron mobility
params.mup = 0.35     // hole mobility
params.tau = 1000     // SRH lifetime, both carriers (diffusion length ~30 LD)
params.single = 0     // 1: Newton linear solves in float32 (needs the semisim plugin)

// Use the semisim plugin's banded solver when this engine build has it.
useBandSolve = plugins.hasIndex("semisim") and plugins.semisim.loaded

epsOf = {"si": 1, "ox": 3.9/11.7, "vac": 1/11.7}

ln = function(x)
	return log(x, E)
end function

// Bernoulli function B(x) = x / (e^x - 1), stable near zero.
bern = function(x)
	if abs(x) < 1e-3 then return 1 - x/2 + x*x/12
	return x / (E^x - 1)
end function

// Neutral equilibrium densities [n, p] for net doping C, without cancellation.
neutral = function(C)
	ni2 = params.ni ^ 2
	if C >= 0 then
		n = C/2 + sqrt(C*C/4 + ni2)
		return [n, ni2/n]
	end if
	p = -C/2 + sqrt(C*C/4 + ni2)
	return [ni2/p, p]
end function

// Solve a tridiagonal system with the Matrix class.  (A dense solve: fine at
// prototype sizes, and the one place to swap in a banded solver later.)
solveTri = function(lo, di, up, rhs)
	N = di.len
	A = Matrix.ofSize(N, N)
	for i in range(0, N-1)
		A.setElem i, i, di[i]
		if i > 0 then A.setElem i, i-1, lo[i]
		if i < N-1 then A.setElem i, i+1, up[i]
	end for
	b = Matrix.ofSize(N, 1)
	b.setColumn 0, rhs
	return A.solve(b).getColumn(0)
end function

//----------------------------------------------------------------------
Device = {}

// Start an empty device; add regions left to right with `add`, then `build`.
Device.make = function
	d = new Device
	d.regions = []
	d.vLeft = 0           // applied contact voltages (in VT)
	d.vRight = 0
	d.gateOffset = 0      // work-function-like offset for contacts on dielectric
	return d
end function

// material: "si", "ox" or "vac"; doping is net C = ND - NA (silicon only).
Device.add = function(material, length, doping=0, dx=0.5)
	self.regions.push {"mat": material, "len": length, "dop": doping, "dx": dx}
	return self
end function

Device.build = function
	h = [0]; eps = [0]; C = [0]; si = [0]; x = [0]
	pos = 0
	for r in self.regions
		count = ceil(r.len / r.dx - 1e-9)
		hh = r.len / count
		for k in range(1, count)
			h.push hh
			eps.push epsOf[r.mat]
			si.push r.mat == "si"
			if r.mat == "si" then C.push r.dop else C.push 0
			x.push pos + hh/2
			pos += hh
		end for
	end for
	N = h.len - 1
	h.push 0; eps.push eps[N]; C.push C[N]; si.push si[N]; x.push pos
	eps[0] = eps[1]; C[0] = C[1]; si[0] = si[1]
	self.N = N; self.h = h; self.eps = eps; self.C = C; self.si = si; self.x = x
	self.length = pos

	// faces: electrostatic transmissibility (series dielectric), center
	// spacing, and whether carriers may cross (silicon on both sides)
	self.T = []; self.dist = []; self.act = []
	for k in range(0, N)
		self.T.push 1 / (h[k]/2/eps[k] + h[k+1]/2/eps[k+1])
		self.dist.push h[k]/2 + h[k+1]/2
		self.act.push si[k] and si[k+1]
	end for

	// initial state: neutral silicon (not yet the real equilibrium)
	self.phi = [0]*(N+2); self.n = [0]*(N+2); self.p = [0]*(N+2)
	for i in range(1, N)
		if si[i] then
			np = neutral(C[i])
			self.n[i] = np[0]; self.p[i] = np[1]
			self.phi[i] = ln(np[0] / params.ni)
		end if
	end for
	self.applyContacts
	self.time = 0
	self.lastDt = null
	self.saveOld
	return self
end function

// Set ghost-cell values from contact voltages.  An ohmic contact (on silicon)
// is a carrier reservoir at neutral equilibrium, with phi = V + ln(n0/ni).
// A contact on a dielectric is a gate: phi = V + gateOffset, no carriers.
Device.applyContacts = function
	for g in [0, self.N + 1]
		if g == 0 then v = self.vLeft else v = self.vRight
		if self.si[g] then
			np = neutral(self.C[g])
			self.n[g] = np[0]; self.p[g] = np[1]
			self.phi[g] = v + ln(np[0] / params.ni)
		else
			self.n[g] = 0; self.p[g] = 0
			self.phi[g] = v + self.gateOffset
		end if
	end for
end function

Device.setBias = function(vLeft, vRight=0)
	self.vLeft = vLeft; self.vRight = vRight
	self.applyContacts
end function

Device.saveOld = function
	self.phiOld = self.phi[:]; self.nOld = self.n[:]; self.pOld = self.p[:]
end function

// Nonlinear Poisson with quasi-Fermi levels held fixed (n ~ e^phi, p ~ e^-phi),
// solved by damped Newton.  Returns the largest change in phi.
Device.solvePoisson = function(maxIter=50, tol=1e-11)
	N = self.N; phi = self.phi; n = self.n; p = self.p
	h = self.h; C = self.C; si = self.si; T = self.T
	phiK = phi[:]
	for it in range(1, maxIter)
		lo = [0]*N; di = [0]*N; up = [0]*N; F = [0]*N
		for i in range(1, N)
			if si[i] then
				g = E^(phi[i] - phiK[i])
				nn = n[i]*g; pp = p[i]/g
				F[i-1] = (pp - nn + C[i]) * h[i]
				di[i-1] = -(pp + nn) * h[i]
			end if
		end for
		for k in range(0, N)
			t = T[k]; dphi = phi[k+1] - phi[k]
			if k >= 1 then
				F[k-1] += t*dphi; di[k-1] -= t
				if k < N then up[k-1] = t
			end if
			if k < N then
				F[k] -= t*dphi; di[k] -= t
				if k >= 1 then lo[k] = t
			end if
		end for
		for j in range(0, N-1)
			F[j] = -F[j]
		end for
		d = solveTri(lo, di, up, F)
		maxd = 0
		for i in range(1, N)
			dd = d[i-1]; ad = abs(dd)
			if ad > maxd then maxd = ad
			if ad > 1 then dd = sign(dd) * (1 + ln(ad))   // damp large steps
			phi[i] += dd
		end for
		if maxd < tol then break
	end for
	change = 0
	for i in range(1, N)
		if abs(phi[i] - phiK[i]) > change then change = abs(phi[i] - phiK[i])
		if si[i] then
			g = E^(phi[i] - phiK[i])
			n[i] *= g; p[i] /= g
		end if
	end for
	return change
end function

// Implicit continuity for one carrier with phi fixed: a linear system, since
// SG fluxes are linear in density.  dt null means steady state.
Device.solveCarrier = function(electrons, dt=null)
	N = self.N; phi = self.phi; h = self.h; si = self.si
	ni = params.ni; ni2 = ni*ni; tau = params.tau
	if electrons then
		c = self.n; other = self.p; old = self.nOld; mu = params.mun
	else
		c = self.p; other = self.n; old = self.pOld; mu = params.mup
	end if
	lo = [0]*N; di = [0]*N; up = [0]*N; rhs = [0]*N
	for i in range(1, N)
		j = i - 1
		if not si[i] then
			di[j] = 1
			continue
		end if
		// SRH, linearized in this carrier: U = (c*other - ni^2) / den
		den = tau * (self.n[i] + self.p[i] + 2*ni)
		di[j] = h[i] * other[i] / den
		rhs[j] = h[i] * ni2 / den
		if dt != null then
			di[j] += h[i] / dt
			rhs[j] += h[i] * old[i] / dt
		end if
	end for
	// For electrons the flux from k to k+1 is (mu/d)[c_k B(-u) - c_k+1 B(u)];
	// for holes the same with u negated.
	dist = self.dist; act = self.act
	for k in range(0, N)
		if not act[k] then continue
		u = phi[k+1] - phi[k]
		if not electrons then u = -u
		cc = mu / dist[k]
		bm = cc * bern(-u); bp = cc * bern(u)
		if k >= 1 then
			di[k-1] += bm
			if k < N then up[k-1] -= bp else rhs[k-1] += bp * c[k+1]
		end if
		if k < N then
			di[k] += bp
			if k >= 1 then lo[k] -= bm else rhs[k] += bm * c[k]
		end if
	end for
	x = solveTri(lo, di, up, rhs)
	bad = 0
	for i in range(1, N)
		if not si[i] then continue
		if x[i-1] <= 0 then
			bad += 1
			x[i-1] = 1e-300
		end if
		c[i] = x[i-1]
	end for
	if bad then print "WARNING: " + bad + " non-positive carrier densities"
end function

// Largest relative change in silicon carrier densities since `before`.
Device.carrierChange = function(nBefore, pBefore)
	change = 0
	for i in range(1, self.N)
		if not self.si[i] then continue
		a = abs(self.n[i] - nBefore[i]) / self.n[i]
		b = abs(self.p[i] - pBefore[i]) / self.p[i]
		if a > change then change = a
		if b > change then change = b
	end for
	return change
end function

// Gummel iteration to self-consistency.  Returns the iteration count, or
// 0 if it did not converge (the state is then not a physical result).
// Robust from a poor starting point, and fast for DC; slow for time steps
// much shorter than the dielectric relaxation time (use newton for those).
Device.gummel = function(dt=null, maxIter=500, tol=1e-9, quiet=false)
	for it in range(1, maxIter)
		nBefore = self.n[:]; pBefore = self.p[:]
		change = self.solvePoisson
		self.solveCarrier true, dt
		self.solveCarrier false, dt
		cc = self.carrierChange(nBefore, pBefore)
		if change < tol and cc < tol then return it
	end for
	if quiet then return 0
	print "WARNING: Gummel iteration did not converge (last change " + change + ", carriers " + cc + ")"
	return 0
end function

// Derivative of the Bernoulli function: B'(x) = B(1 - B)/x - B.
bernD = function(x)
	if abs(x) < 1e-3 then return -0.5 + x/6
	b = bern(x)
	return b * (1 - b) / x - b
end function

// Fully coupled Newton on (phi, n, p), for one backward-Euler step of length
// dt (or steady state if dt is null), starting from the current state.
// Unknowns are interleaved per cell: 3(i-1) + 0, 1, 2 = phi, n, p of cell i,
// so the Jacobian is banded (half-bandwidth 5).  Returns the iteration count,
// or 0 if it did not converge; the state is then unusable and should be
// restored by the caller.
Device.newton = function(dt=null, maxIter=25, tol=1e-9)
	N = self.N; M = 3*N
	phi = self.phi; n = self.n; p = self.p; h = self.h; C = self.C; si = self.si
	T = self.T; dist = self.dist; act = self.act
	nOld = self.nOld; pOld = self.pOld
	ni = params.ni; ni2 = ni*ni; tau = params.tau; mun = params.mun; mup = params.mup
	for it in range(1, maxIter)
		R = [0]*M
		band = []
		for r in range(0, M-1)
			band.push [0]*11
		end for
		// cell terms: space charge, recombination, time derivative
		for i in range(1, N)
			a = 3*(i-1)
			if not si[i] then
				R[a+1] = n[i]; band[a+1][5] = 1
				R[a+2] = p[i]; band[a+2][5] = 1
				continue
			end if
			hh = h[i]
			R[a] += (p[i] - n[i] + C[i]) * hh
			band[a][6] -= hh       // d/dn
			band[a][7] += hh       // d/dp
			D = tau * (n[i] + p[i] + 2*ni)
			U = (n[i]*p[i] - ni2) / D
			dUdn = (p[i] - tau*U) / D; dUdp = (n[i] - tau*U) / D
			R[a+1] += hh*U; band[a+1][5] += hh*dUdn; band[a+1][6] += hh*dUdp
			R[a+2] += hh*U; band[a+2][4] += hh*dUdn; band[a+2][5] += hh*dUdp
			if dt != null then
				R[a+1] += hh * (n[i] - nOld[i]) / dt; band[a+1][5] += hh/dt
				R[a+2] += hh * (p[i] - pOld[i]) / dt; band[a+2][5] += hh/dt
			end if
		end for
		// face terms: displacement (Poisson) and SG carrier fluxes
		for k in range(0, N)
			hasA = k >= 1; hasB = k < N
			a = 3*(k-1); b = 3*k
			t = T[k]; u = phi[k+1] - phi[k]
			if hasA then
				R[a] += t*u; band[a][5] -= t
				if hasB then band[a][8] += t
			end if
			if hasB then
				R[b] -= t*u; band[b][5] -= t
				if hasA then band[b][2] += t
			end if
			if not act[k] then continue
			cn = mun / dist[k]; cp = mup / dist[k]
			Bp = bern(u); Bm = bern(-u); dBp = bernD(u); dBm = bernD(-u)
			Fn = cn * (n[k]*Bm - n[k+1]*Bp)
			Fn_nA = cn*Bm; Fn_nB = -cn*Bp; Fn_u = -cn * (n[k]*dBm + n[k+1]*dBp)
			Fp = cp * (p[k]*Bp - p[k+1]*Bm)
			Fp_pA = cp*Bp; Fp_pB = -cp*Bm; Fp_u = cp * (p[k]*dBp + p[k+1]*dBm)
			// outflow from cell k (row a), inflow to cell k+1 (row b);
			// d/dphi_k = -d/du, d/dphi_k+1 = +d/du
			if hasA then
				R[a+1] += Fn; R[a+2] += Fp
				band[a+1][5] += Fn_nA; band[a+1][4] -= Fn_u
				band[a+2][5] += Fp_pA; band[a+2][3] -= Fp_u
				if hasB then
					band[a+1][8] += Fn_nB; band[a+1][7] += Fn_u
					band[a+2][8] += Fp_pB; band[a+2][6] += Fp_u
				end if
			end if
			if hasB then
				R[b+1] -= Fn; R[b+2] -= Fp
				band[b+1][5] -= Fn_nB; band[b+1][4] -= Fn_u
				band[b+2][5] -= Fp_pB; band[b+2][3] -= Fp_u
				if hasA then
					band[b+1][2] -= Fn_nA; band[b+1][1] += Fn_u
					band[b+2][2] -= Fp_pA; band[b+2][0] += Fp_u
				end if
			end if
		end for
		// solve J d = -R
		for r in range(0, M-1)
			R[r] = -R[r]
		end for
		if useBandSolve then
			rows = []; cols = []; vals = []
			for r in range(0, M-1)
				row = band[r]
				for o in range(0, 10)
					if row[o] != 0 then
						rows.push r; cols.push r + o - 5; vals.push row[o]
					end if
				end for
			end for
			d = semisim.bandSolve(rows, cols, vals, R, params.single)
			if d isa error then return 0
		else
			J = Matrix.ofSize(M, M)
			for r in range(0, M-1)
				row = band[r]
				for o in range(0, 10)
					if row[o] != 0 then J.setElem r, r + o - 5, row[o]
				end for
			end for
			rhs = Matrix.ofSize(M, 1)
			rhs.setColumn 0, R
			d = J.solve(rhs).getColumn(0)
		end if
		// damped update: limit potential steps to 1 VT, and never let a
		// density fall by more than a factor of 10 in one iteration
		maxPhi = 0; maxRel = 0
		for i in range(1, N)
			if abs(d[3*(i-1)]) > maxPhi then maxPhi = abs(d[3*(i-1)])
		end for
		alpha = 1
		if maxPhi > 1 then alpha = 1 / maxPhi
		for i in range(1, N)
			a = 3*(i-1)
			phi[i] += alpha * d[a]
			if not si[i] then continue
			rel = abs(d[a+1]) / n[i]
			if rel > maxRel then maxRel = rel
			v = n[i] + alpha * d[a+1]
			if v < n[i] / 10 then v = n[i] / 10
			n[i] = v
			rel = abs(d[a+2]) / p[i]
			if rel > maxRel then maxRel = rel
			v = p[i] + alpha * d[a+2]
			if v < p[i] / 10 then v = p[i] / 10
			p[i] = v
		end for
		if maxPhi < tol and maxRel < tol then return it
	end for
	return 0
end function

// DC solve: Gummel (robust from a poor start), finished by coupled Newton
// if Gummel stalls, as it does in strong inversion and high injection.
// Returns 1 on success, 0 on failure.
Device.solveSteady = function
	ok = self.gummel(null, 60, 1e-9, true)
	if not ok then
		snap = [self.phi[:], self.n[:], self.p[:]]
		ok = self.newton(null, 50)
		if not ok then
			self.phi = snap[0]; self.n = snap[1]; self.p = snap[2]
			print "WARNING: DC solve did not converge"
		end if
	end if
	self.lastDt = null
	self.saveOld
	return ok != 0
end function

// One backward-Euler time step from the last accepted state (nOld, pOld,
// phiOld) to the present contact biases.  If Newton fails, the step is
// rejected and retried as two half steps.  Returns 1 on success.
Device.step = function(dt, depth=0)
	snap = [self.phi[:], self.n[:], self.p[:]]
	if self.newton(dt) then
		self.stepStartPhi = self.phiOld
		self.saveOld
		self.time += dt
		self.lastDt = dt
		return 1
	end if
	self.phi = snap[0]; self.n = snap[1]; self.p = snap[2]
	if depth > 12 then
		print "ERROR: time step rejected down to dt = " + dt
		return 0
	end if
	return self.step(dt/2, depth+1) and self.step(dt/2, depth+1)
end function

//----------------------------------------------------------------------
// Observables

// Conduction current density at face k (conventional, +x direction).
Device.conductionCurrent = function(k)
	if not self.act[k] then return 0
	phi = self.phi; n = self.n; p = self.p
	u = phi[k+1] - phi[k]; d = self.dist[k]
	gn = params.mun / d * (n[k]*bern(-u) - n[k+1]*bern(u))
	gp = params.mup / d * (p[k]*bern(u) - p[k+1]*bern(-u))
	return gp - gn
end function

// Displacement current density dD/dt at face k, over the last time step.
Device.displacementCurrent = function(k)
	if self.lastDt == null then return 0
	dNow = -self.T[k] * (self.phi[k+1] - self.phi[k])
	dOld = -self.T[k] * (self.stepStartPhi[k+1] - self.stepStartPhi[k])
	return (dNow - dOld) / self.lastDt
end function

Device.totalCurrent = function(k)
	return self.conductionCurrent(k) + self.displacementCurrent(k)
end function

// Current flowing into the device through the left contact, and out
// through the right one.  Equal in a consistent solution.
Device.leftCurrent = function
	return self.totalCurrent(0)
end function
Device.rightCurrent = function
	return self.totalCurrent(self.N)
end function

// Surface charge on the left and right contacts (Gauss's law at the face).
Device.leftCharge = function
	return self.T[0] * (self.phi[0] - self.phi[1])
end function
Device.rightCharge = function
	return self.T[self.N] * (self.phi[self.N+1] - self.phi[self.N])
end function

// Net space charge in the cells (holes - electrons + doping, integrated).
Device.spaceCharge = function
	q = 0
	for i in range(1, self.N)
		if self.si[i] then q += (self.p[i] - self.n[i] + self.C[i]) * self.h[i]
	end for
	return q
end function

// Index of the cell containing position x.
Device.cellAt = function(x)
	for i in range(1, self.N)
		if self.x[i] + self.h[i]/2 >= x then return i
	end for
	return self.N
end function
