//
//  plugins/semisim/engine.cpp
//
//  The C++ reference engine (see engine.h).  Each function follows its
//  counterpart in proto2d/semi2d.ms closely, so the two can be compared line
//  by line; the script's comments explain the physics in more detail.
//

#include "engine.h"
#include <algorithm>
#include <cmath>
#include <chrono>

namespace semisim {

static double Now() {
	return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

double Permittivity(Material m) {
	switch (m) {
		case Material::Silicon: return 1.0;
		case Material::Oxide:   return 3.9 / 11.7;
		case Material::Vacuum:  return 1.0 / 11.7;
		default:                return 0.0;
	}
}

double Bern(double x) {
	if (std::fabs(x) < 1e-3) return 1 - x/2 + x*x/12;
	return x / std::expm1(x);
}

double BernD(double x) {
	if (std::fabs(x) < 1e-3) return -0.5 + x/6;
	double b = Bern(x);
	return b * (1 - b) / x - b;
}

void Neutral(double C, double ni, double& n, double& p) {
	double ni2 = ni * ni;
	if (C >= 0) {
		n = C/2 + std::sqrt(C*C/4 + ni2);
		p = ni2 / n;
	} else {
		p = -C/2 + std::sqrt(C*C/4 + ni2);
		n = ni2 / p;
	}
}

//----------------------------------------------------------------------
// Banded LU, as LAPACK's xgbtrf / xgbtrs.  A(i,j) is at ab[kv + i - j + j*ldab];
// the top kl rows of the band hold fill-in from row interchanges.

template <typename T>
void BandLU<T>::Resize(long n_, long kl_, long ku_) {
	n = n_; kl = kl_; ku = ku_;
	kv = kl + ku; ldab = 2*kl + ku + 1;
	ab.assign((size_t)(ldab * n), 0);
	ipiv.assign((size_t)n, 0);
}

template <typename T>
void BandLU<T>::Clear() {
	std::fill(ab.begin(), ab.end(), T(0));
}

template <typename T>
long BandLU<T>::Factor() {
	long ju = 0;
	for (long j = 0; j < n; j++) {
		long km = std::min(kl, n - 1 - j);
		long jp = 0;
		T best = std::fabs(ab[kv + j*ldab]);
		for (long t = 1; t <= km; t++) {
			T v = std::fabs(ab[kv + t + j*ldab]);
			if (v > best) { best = v; jp = t; }
		}
		ipiv[j] = j + jp;
		if (best == 0) return j;
		ju = std::max(ju, std::min(j + ku + jp, n - 1));
		if (jp != 0) {
			for (long t = 0; t <= ju - j; t++) {
				std::swap(ab[kv + jp + j*ldab + t*(ldab - 1)], ab[kv + j*ldab + t*(ldab - 1)]);
			}
		}
		if (km > 0) {
			T piv = ab[kv + j*ldab];
			T inv = T(1) / piv;
			for (long t = 1; t <= km; t++) ab[kv + t + j*ldab] *= inv;
			const T* l = &ab[kv + j*ldab];
			for (long c = 1; c <= ju - j; c++) {
				T* dst = &ab[kv - c + (j + c)*ldab];      // dst[t] = A(j+t, j+c)
				T a = dst[0];
				if (a == 0) continue;
				for (long t = 1; t <= km; t++) dst[t] -= l[t] * a;
			}
		}
	}
	return -1;
}

template <typename T>
void BandLU<T>::Solve(T* b) const {
	for (long j = 0; j < n - 1; j++) {
		long lm = std::min(kl, n - 1 - j);
		long l = ipiv[j];
		if (l != j) std::swap(b[l], b[j]);
		T bj = b[j];
		if (bj == 0) continue;
		const T* col = &ab[kv + j*ldab];
		for (long t = 1; t <= lm; t++) b[j + t] -= col[t] * bj;
	}
	for (long j = n - 1; j >= 0; j--) {
		b[j] /= ab[kv + j*ldab];
		T bj = b[j];
		if (bj == 0) continue;
		long i0 = std::max(0L, j - kv);
		const T* col = &ab[kv + i0 - j + j*ldab];          // col[t] = A(i0 + t, j)
		for (long i = i0; i < j; i++) b[i] -= col[i - i0] * bj;
	}
}

template struct BandLU<double>;
template struct BandLU<float>;

//----------------------------------------------------------------------
// Construction

Device::Device(const std::vector<double>& hx_, const std::vector<double>& hz_, const Params& params_)
	: Nx((int)hx_.size()), Nz((int)hz_.size()), N((int)(hx_.size() * hz_.size())),
	  hx(hx_), hz(hz_), params(params_) {
	mat.assign(N, Material::Vacuum);
	doping.assign(N, 0);
	cellName.assign(N, "");
	workFn.assign(N, 0);
}

int Device::FindNode(const std::string& name) const {
	for (size_t k = 0; k < nodes.size(); k++) if (nodes[k].name == name) return (int)k;
	return -1;
}

// Face-connected metal forms one conductor; conductors are joined into nodes
// by name, in the order they are found (scanning cells in index order).
bool Device::LabelMetal(std::string& error) {
	std::vector<int> comp(N, -1);
	std::vector<std::string> names;
	pieces.clear();
	cellNode.assign(N, -1);
	nodes.clear();
	for (int start = 0; start < N; start++) {
		if (mat[start] != Material::Metal || comp[start] >= 0) continue;
		int k = (int)names.size();
		std::string name;
		std::vector<int> stack{start}, members;
		comp[start] = k;
		while (!stack.empty()) {
			int c = stack.back(); stack.pop_back();
			members.push_back(c);
			if (!cellName[c].empty()) {
				if (!name.empty() && name != cellName[c]) {
					error = "one piece of metal is labeled both " + name + " and " + cellName[c];
					return false;
				}
				name = cellName[c];
			}
			int ix = c / Nz, iz = c % Nz;
			const int nb[4][2] = {{ix-1, iz}, {ix+1, iz}, {ix, iz-1}, {ix, iz+1}};
			for (const auto& q : nb) {
				if (q[0] < 0 || q[0] >= Nx || q[1] < 0 || q[1] >= Nz) continue;
				int c2 = q[0] * Nz + q[1];
				if (mat[c2] == Material::Metal && comp[c2] < 0) {
					comp[c2] = k;
					stack.push_back(c2);
				}
			}
		}
		if (name.empty()) name = "metal" + std::to_string(k + 1);
		names.push_back(name);
		pieces.push_back(members);
		int node = FindNode(name);
		if (node < 0) {
			node = (int)nodes.size();
			Node nd; nd.name = name;
			nodes.push_back(nd);
		}
		for (int c : members) cellNode[c] = node;
	}
	return true;
}

bool Device::Build(std::string& error) {
	if (!LabelMetal(error)) return false;
	eps.assign(N, 0); vol.assign(N, 0); si.assign(N, 0); metal.assign(N, 0);
	for (int c = 0; c < N; c++) {
		int ix = c / Nz, iz = c % Nz;
		si[c] = mat[c] == Material::Silicon;
		metal[c] = mat[c] == Material::Metal;
		eps[c] = Permittivity(mat[c]);
		vol[c] = hx[ix] * hz[iz];
	}

	faces.clear();
	for (int c = 0; c < N; c++) {
		int ix = c / Nz, iz = c % Nz;
		for (int dir = 0; dir < 2; dir++) {
			int c2; double A, d1, d2;
			if (dir == 0) {
				if (ix + 1 >= Nx) continue;
				c2 = c + Nz; A = hz[iz]; d1 = hx[ix]/2; d2 = hx[ix+1]/2;
			} else {
				if (iz + 1 >= Nz) continue;
				c2 = c + 1; A = hx[ix]; d1 = hz[iz]/2; d2 = hz[iz+1]/2;
			}
			if (metal[c] && metal[c2]) continue;
			Face f;
			f.dir = (uint8_t)dir;
			f.n0 = f.p0 = f.off = 0;
			if (metal[c] || metal[c2]) {
				int a, m; double da;
				if (metal[c]) { a = c2; m = c; da = d2; } else { a = c; m = c2; da = d1; }
				f.a = a; f.b = -1;
				f.T = A / (da / eps[a]);
				f.CC = A / da;
				f.act = si[a];
				f.node = cellNode[m];
				f.off = workFn[m];
				if (si[a]) {
					Neutral(doping[a], params.ni, f.n0, f.p0);
					nodes[f.node].ohmic = true;
				}
			} else {
				f.a = c; f.b = c2;
				f.T = A / (d1 / eps[c] + d2 / eps[c2]);
				f.CC = A / (d1 + d2);
				f.act = si[c] && si[c2];
				f.node = -1;
			}
			faces.push_back(f);
		}
	}

	phi.assign(N, 0); n.assign(N, 0); p.assign(N, 0);
	for (int c = 0; c < N; c++) {
		if (!si[c]) continue;
		Neutral(doping[c], params.ni, n[c], p[c]);
		phi[c] = std::log(n[c] / params.ni);
	}
	time = 0;
	lastDt = 0;
	UpdateBoundary();
	SolveEquilibrium();
	SaveOld();
	return true;
}

//----------------------------------------------------------------------
// Boundary values and saved state

void Device::UpdateBoundary() {
	bphi.assign(faces.size(), 0);
	for (size_t f = 0; f < faces.size(); f++) {
		const Face& F = faces[f];
		if (F.b >= 0) continue;
		double v = nodes[F.node].v;
		bphi[f] = F.act ? v + std::log(F.n0 / params.ni) : v + F.off;
	}
	for (int c = 0; c < N; c++) if (metal[c]) phi[c] = nodes[cellNode[c]].v;
}

void Device::SaveOld() {
	phiOld = phi; nOld = n; pOld = p; bphiOld = bphi;
	qOld.assign(nodes.size(), 0);
	for (size_t k = 0; k < nodes.size(); k++) qOld[k] = NodeCharge((int)k);
}

Device::Snapshot Device::Save() const {
	Snapshot s;
	s.phi = phi; s.n = n; s.p = p;
	for (const Node& nd : nodes) s.v.push_back(nd.v);
	return s;
}

void Device::Restore(const Snapshot& s) {
	phi = s.phi; n = s.n; p = s.p;
	for (size_t k = 0; k < nodes.size(); k++) nodes[k].v = s.v[k];
	UpdateBoundary();
}

void Device::SetVoltage(int k, double v) {
	nodes[k].v = v;
	UpdateBoundary();
}

void Device::SetDriven(int k) {
	nodes[k].floating = false;
}

void Device::SetFloating(int k, double charge) {
	nodes[k].floating = true;
	nodes[k].q0 = charge;
}

//----------------------------------------------------------------------
// Equilibrium: nonlinear Poisson with Boltzmann carriers, one unknown per cell.

int Device::SolveEquilibrium(int maxIter, double tol) {
	const double ni = params.ni;
	BandLU<double> A;
	A.Resize(N, Nz, Nz);
	std::vector<double> R(N);
	int it;
	for (it = 1; it <= maxIter; it++) {
		A.Clear();
		std::fill(R.begin(), R.end(), 0.0);
		for (int c = 0; c < N; c++) {
			if (metal[c]) { A.Add(c, c, 1); continue; }
			if (si[c]) {
				double nn = ni * std::exp(phi[c]), pp = ni * std::exp(-phi[c]);
				R[c] = (pp - nn + doping[c]) * vol[c];
				A.Add(c, c, -(pp + nn) * vol[c]);
			}
		}
		for (size_t f = 0; f < faces.size(); f++) {
			const Face& F = faces[f];
			int a = F.a, b = F.b; double t = F.T;
			if (b >= 0) {
				double u = phi[b] - phi[a];
				R[a] += t*u; R[b] -= t*u;
				A.Add(a, a, -t); A.Add(a, b, t); A.Add(b, b, -t); A.Add(b, a, t);
			} else {
				R[a] += t * (bphi[f] - phi[a]);
				A.Add(a, a, -t);
			}
		}
		for (int c = 0; c < N; c++) R[c] = -R[c];
		if (A.Factor() >= 0) { message = "equilibrium solve: singular matrix"; return 0; }
		A.Solve(R.data());
		double maxd = 0;
		for (int c = 0; c < N; c++) maxd = std::max(maxd, std::fabs(R[c]));
		double alpha = maxd > 1 ? 1 / maxd : 1;
		for (int c = 0; c < N; c++) if (!metal[c]) phi[c] += alpha * R[c];
		if (maxd < tol) break;
	}
	for (int c = 0; c < N; c++) {
		if (si[c]) { n[c] = ni * std::exp(phi[c]); p[c] = ni * std::exp(-phi[c]); }
	}
	return it;
}

//----------------------------------------------------------------------
// Fully coupled Newton on (phi, n, p) and the floating-node voltages.

int Device::Newton(double dt, int maxIter, double tol) {
	const bool transient = dt > 0;
	const long M = 3L * N;
	const double ni = params.ni, ni2 = ni*ni, tau = params.tau, mun = params.mun, mup = params.mup;

	std::vector<int> fl, kOf(nodes.size(), -1);
	for (size_t k = 0; k < nodes.size(); k++) {
		if (nodes[k].floating) { kOf[k] = (int)fl.size(); fl.push_back((int)k); }
	}
	const int K = (int)fl.size();

	const long band = 3L * Nz + 2;
	if (lu.n != M || lu.kl != band) lu.Resize(M, band, band);
	if (params.single && (luf.n != M || luf.kl != band)) luf.Resize(M, band, band);

	// rhs[0] = residual (then the Newton step), rhs[1+k] = column B_k
	std::vector<std::vector<double>> rhs(K + 1, std::vector<double>(M));
	std::vector<std::vector<double>> Crow(K, std::vector<double>(M));
	std::vector<double> G(K), D(K * K);

	for (int it = 1; it <= maxIter; it++) {
		double t0 = Now();
		lu.Clear();
		for (auto& v : rhs) std::fill(v.begin(), v.end(), 0.0);
		for (auto& v : Crow) std::fill(v.begin(), v.end(), 0.0);
		std::fill(D.begin(), D.end(), 0.0);
		std::vector<double>& R = rhs[0];
		for (int k = 0; k < K; k++) {
			const Node& nd = nodes[fl[k]];
			if (transient) G[k] = -qOld[fl[k]];
			else G[k] = nd.ohmic ? 0 : -nd.q0;
		}

		// cell terms
		for (int c = 0; c < N; c++) {
			long a = 3L*c;
			if (!si[c]) {
				lu.Add(a+1, a+1, 1);
				lu.Add(a+2, a+2, 1);
				if (metal[c]) lu.Add(a, a, 1);
				continue;
			}
			double hv = vol[c], nc = n[c], pc = p[c];
			R[a] += (pc - nc + doping[c]) * hv;
			lu.Add(a, a+1, -hv);
			lu.Add(a, a+2, hv);
			double Dn = tau * (nc + pc + 2*ni);
			double U = (nc*pc - ni2) / Dn;
			double dUdn = hv * (pc - tau*U) / Dn, dUdp = hv * (nc - tau*U) / Dn;
			R[a+1] += hv*U; R[a+2] += hv*U;
			double tn = 0;
			if (transient) {
				R[a+1] += hv * (nc - nOld[c]) / dt;
				R[a+2] += hv * (pc - pOld[c]) / dt;
				tn = hv / dt;
			}
			lu.Add(a+1, a+1, dUdn + tn);
			lu.Add(a+1, a+2, dUdp);
			lu.Add(a+2, a+1, dUdn);
			lu.Add(a+2, a+2, dUdp + tn);
		}

		// face terms
		for (size_t f = 0; f < faces.size(); f++) {
			const Face& F = faces[f];
			int ca = F.a, cb = F.b; double t = F.T;
			long a = 3L*ca, b = 3L*cb;
			int k = -1;
			double u;
			if (cb >= 0) {
				u = phi[cb] - phi[ca];
				R[a] += t*u; R[b] -= t*u;
				lu.Add(a, a, -t); lu.Add(a, b, t); lu.Add(b, b, -t); lu.Add(b, a, t);
			} else {
				u = bphi[f] - phi[ca];
				R[a] += t*u;
				lu.Add(a, a, -t);
				k = kOf[F.node];
				if (k >= 0) {
					rhs[1+k][a] += t;
					if (transient || !nodes[fl[k]].ohmic) {
						G[k] += t*u;
						Crow[k][a] -= t;
						D[k*K + k] += t;
					}
				}
			}
			if (!F.act) continue;
			double nB, pB;
			if (cb >= 0) { nB = n[cb]; pB = p[cb]; } else { nB = F.n0; pB = F.p0; }
			double cn = mun * F.CC, cp = mup * F.CC;
			double Bp = Bern(u), Bm = Bern(-u), dBp = BernD(u), dBm = BernD(-u);
			double Fn = cn * (n[ca]*Bm - nB*Bp);
			double Fn_nA = cn*Bm, Fn_nB = -cn*Bp, Fn_u = -cn * (n[ca]*dBm + nB*dBp);
			double Fp = cp * (p[ca]*Bp - pB*Bm);
			double Fp_pA = cp*Bp, Fp_pB = -cp*Bm, Fp_u = cp * (p[ca]*dBp + pB*dBm);
			R[a+1] += Fn; R[a+2] += Fp;
			lu.Add(a+1, a+1, Fn_nA);
			lu.Add(a+1, a, -Fn_u);
			lu.Add(a+2, a+2, Fp_pA);
			lu.Add(a+2, a, -Fp_u);
			if (k >= 0) {
				rhs[1+k][a+1] += Fn_u;
				rhs[1+k][a+2] += Fp_u;
				double w = transient ? dt : 1;
				G[k] += w * (Fn - Fp);
				Crow[k][a+1] += w * Fn_nA;
				Crow[k][a+2] -= w * Fp_pA;
				Crow[k][a] -= w * (Fn_u - Fp_u);
				D[k*K + k] += w * (Fn_u - Fp_u);
			}
			if (cb < 0) continue;
			lu.Add(a+1, b+1, Fn_nB);
			lu.Add(a+1, b, Fn_u);
			lu.Add(a+2, b+2, Fp_pB);
			lu.Add(a+2, b, Fp_u);
			R[b+1] -= Fn; R[b+2] -= Fp;
			lu.Add(b+1, b+1, -Fn_nB);
			lu.Add(b+1, b, -Fn_u);
			lu.Add(b+1, a+1, -Fn_nA);
			lu.Add(b+1, a, Fn_u);
			lu.Add(b+2, b+2, -Fp_pB);
			lu.Add(b+2, b, -Fp_u);
			lu.Add(b+2, a+2, -Fp_pA);
			lu.Add(b+2, a, Fp_u);
		}
		for (long r = 0; r < M; r++) R[r] = -R[r];

		// Solve [A B; C D] [dx; dv] = -[R; G] by block elimination.
		double t1 = Now();
		tAssemble += t1 - t0;
		if (params.single) {
			for (size_t i = 0; i < lu.ab.size(); i++) luf.ab[i] = (float)lu.ab[i];
			if (luf.Factor() >= 0) { message = "Newton: singular matrix"; return 0; }
			t0 = Now(); tFactor += t0 - t1;
			rhsf.resize(M);
			for (auto& v : rhs) {
				for (long i = 0; i < M; i++) rhsf[i] = (float)v[i];
				luf.Solve(rhsf.data());
				for (long i = 0; i < M; i++) v[i] = rhsf[i];
			}
		} else {
			if (lu.Factor() >= 0) { message = "Newton: singular matrix"; return 0; }
			t0 = Now(); tFactor += t0 - t1;
			for (auto& v : rhs) lu.Solve(v.data());
		}
		tSolve += Now() - t0;
		std::vector<double>& d = rhs[0];
		std::vector<double> dv(K);
		if (K > 0) {
			// (D - C Y_B) dv = -G - C y_R, by Gaussian elimination with pivoting
			std::vector<double> S(K * K), s(K);
			for (int k = 0; k < K; k++) {
				double acc = -G[k];
				for (long i = 0; i < M; i++) acc -= Crow[k][i] * d[i];
				s[k] = acc;
				for (int j = 0; j < K; j++) {
					double sum = D[k*K + j];
					const std::vector<double>& yj = rhs[1+j];
					for (long i = 0; i < M; i++) sum -= Crow[k][i] * yj[i];
					S[k*K + j] = sum;
				}
			}
			for (int col = 0; col < K; col++) {
				int piv = col;
				for (int r = col + 1; r < K; r++) {
					if (std::fabs(S[r*K + col]) > std::fabs(S[piv*K + col])) piv = r;
				}
				if (S[piv*K + col] == 0) { message = "Newton: singular node system"; return 0; }
				if (piv != col) {
					for (int j = 0; j < K; j++) std::swap(S[col*K + j], S[piv*K + j]);
					std::swap(s[col], s[piv]);
				}
				for (int r = col + 1; r < K; r++) {
					double m = S[r*K + col] / S[col*K + col];
					for (int j = col; j < K; j++) S[r*K + j] -= m * S[col*K + j];
					s[r] -= m * s[col];
				}
			}
			for (int r = K - 1; r >= 0; r--) {
				double acc = s[r];
				for (int j = r + 1; j < K; j++) acc -= S[r*K + j] * dv[j];
				dv[r] = acc / S[r*K + r];
			}
			for (int j = 0; j < K; j++) {
				const std::vector<double>& yj = rhs[1+j];
				for (long i = 0; i < M; i++) d[i] -= yj[i] * dv[j];
			}
		}

		// damped update: potential steps of at most 1 VT; densities may fall by
		// at most a factor of 10 per iteration
		double maxPhi = 0, maxRel = 0;
		for (int c = 0; c < N; c++) maxPhi = std::max(maxPhi, std::fabs(d[3L*c]));
		for (double v : dv) maxPhi = std::max(maxPhi, std::fabs(v));
		double alpha = maxPhi > 1 ? 1 / maxPhi : 1;
		for (int c = 0; c < N; c++) {
			if (metal[c]) continue;
			long a = 3L*c;
			phi[c] += alpha * d[a];
			if (!si[c]) continue;
			maxRel = std::max(maxRel, std::fabs(d[a+1]) / n[c]);
			n[c] = std::max(n[c] + alpha * d[a+1], n[c] / 10);
			maxRel = std::max(maxRel, std::fabs(d[a+2]) / p[c]);
			p[c] = std::max(p[c] + alpha * d[a+2], p[c] / 10);
		}
		if (K > 0) {
			for (int k = 0; k < K; k++) nodes[fl[k]].v += alpha * dv[k];
			UpdateBoundary();
		}
		lastIterations = it;
		if (!(maxPhi == maxPhi) || !(maxRel == maxRel)) { message = "Newton: NaN"; return 0; }
		if (maxPhi < tol && maxRel < tol) return it;
	}
	return 0;
}

//----------------------------------------------------------------------
// DC continuation and time steps

bool Device::SolveDC(const std::vector<int>& which, const std::vector<double>& volts, double maxStep) {
	std::vector<int> drv;
	std::vector<double> start, target;
	double dmax = 0;
	for (size_t k = 0; k < nodes.size(); k++) {
		if (nodes[k].floating) continue;
		drv.push_back((int)k);
		start.push_back(nodes[k].v);
		double t = nodes[k].v;
		for (size_t i = 0; i < which.size(); i++) if (which[i] == (int)k) t = volts[i];
		target.push_back(t);
		dmax = std::max(dmax, std::fabs(t - nodes[k].v));
	}
	double frac = 0, step = 1;
	if (dmax > maxStep) step = maxStep / dmax;
	newtonTotal = 0;
	while (true) {
		double tryF = std::min(frac + step, 1.0);
		for (size_t i = 0; i < drv.size(); i++) nodes[drv[i]].v = start[i] + tryF * (target[i] - start[i]);
		UpdateBoundary();
		Snapshot snap = Save();
		int it = Newton(0);
		if (it) {
			frac = tryF;
			newtonTotal += it;
			if (frac >= 1) break;
			if (it < 6) step *= 1.5;
		} else {
			Restore(snap);
			step /= 2;
			if (step * dmax < 1e-3 || dmax == 0) {
				for (size_t i = 0; i < drv.size(); i++) nodes[drv[i]].v = start[i] + frac * (target[i] - start[i]);
				UpdateBoundary();
				message = "DC solve failed; stopped at " + std::to_string((int)std::lround(frac * 100))
					+ "% of the bias change";
				return false;
			}
		}
	}
	lastDt = 0;
	SaveOld();
	return true;
}

bool Device::Step(double dt, int depth) {
	Snapshot snap = Save();
	if (Newton(dt)) {
		stepStartPhi = phiOld;
		stepStartBphi = bphiOld;
		SaveOld();
		time += dt;
		lastDt = dt;
		return true;
	}
	Restore(snap);
	if (depth > 12) {
		message = "time step rejected down to dt = " + std::to_string(dt);
		return false;
	}
	return Step(dt/2, depth + 1) && Step(dt/2, depth + 1);
}

//----------------------------------------------------------------------
// Observables

double Device::TerminalCurrent(int k, bool conductionOnly) const {
	double I = 0;
	for (size_t f = 0; f < faces.size(); f++) {
		const Face& F = faces[f];
		if (F.node != k) continue;
		int a = F.a;
		if (F.act) {
			double u = phi[a] - bphi[f];
			double cn = params.mun * F.CC, cp = params.mup * F.CC;
			double gn = cn * (F.n0*Bern(-u) - n[a]*Bern(u));
			double gp = cp * (F.p0*Bern(u) - p[a]*Bern(-u));
			I += gp - gn;
		}
		if (lastDt > 0 && !conductionOnly) {
			double dNow = -F.T * (phi[a] - bphi[f]);
			double dOld = -F.T * (stepStartPhi[a] - stepStartBphi[f]);
			I += (dNow - dOld) / lastDt;
		}
	}
	return I;
}

double Device::NodeCharge(int k) const {
	double Q = 0;
	for (size_t f = 0; f < faces.size(); f++) {
		if (faces[f].node == k) Q += faces[f].T * (bphi[f] - phi[faces[f].a]);
	}
	return Q;
}

void Device::CurrentDensity(char carrier, std::vector<double>& jx, std::vector<double>& jz) const {
	jx.assign(N, 0); jz.assign(N, 0);
	std::vector<int> wx(N, 0), wz(N, 0);
	for (size_t f = 0; f < faces.size(); f++) {
		const Face& F = faces[f];
		if (!F.act) continue;
		int a = F.a, b = F.b;
		double u, nB, pB;
		if (b >= 0) { u = phi[b] - phi[a]; nB = n[b]; pB = p[b]; }
		else { u = bphi[f] - phi[a]; nB = F.n0; pB = F.p0; }
		double cn = params.mun * F.CC, cp = params.mup * F.CC;
		double J = 0;
		if (carrier != 'p') J -= cn * (n[a]*Bern(-u) - nB*Bern(u));
		if (carrier != 'n') J += cp * (p[a]*Bern(u) - pB*Bern(-u));
		int ix = a / Nz, iz = a % Nz;
		if (F.dir == 0) {
			J /= hz[iz];
			jx[a] += J; wx[a]++;
			if (b >= 0) { jx[b] += J; wx[b]++; }
		} else {
			J /= hx[ix];
			jz[a] += J; wz[a]++;
			if (b >= 0) { jz[b] += J; wz[b]++; }
		}
	}
	for (int c = 0; c < N; c++) {
		if (wx[c]) jx[c] /= wx[c];
		if (wz[c]) jz[c] /= wz[c];
	}
}

} // namespace semisim
