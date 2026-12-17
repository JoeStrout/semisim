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
#include <cstdio>
#include <cstdlib>
#include <map>
#include <chrono>
#include <thread>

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
// Construction

Device::Device(const std::vector<double>& hx_, const std::vector<double>& hy_,
               const std::vector<double>& hz_, const Params& params_)
	: Nz((int)hz_.size()), N((int)(hx_.size() * hy_.size() * hz_.size())), hz(hz_), params(params_) {
	tensor = true;
	Nx = (int)hx_.size(); Ny = (int)hy_.size(); Nyz = Ny * Nz;
	hx = hx_; hy = hy_;
	// columns k = ix*Ny + iy, and their links (+x, then +y), exactly so
	double x = 0;
	for (int ix = 0; ix < Nx; ix++) {
		double y = 0;
		for (int iy = 0; iy < Ny; iy++) {
			columns.push_back({x, y, hx[ix], hy[iy]});
			y += hy[iy];
		}
		x += hx[ix];
	}
	links.assign(columns.size(), {});
	for (int ix = 0; ix < Nx; ix++) for (int iy = 0; iy < Ny; iy++) {
		int k = ix * Ny + iy;
		if (ix + 1 < Nx) links[k].push_back({k, k + Ny, hy[iy], hx[ix]/2, hx[ix+1]/2, 0});
		if (iy + 1 < Ny) links[k].push_back({k, k + 1, hx[ix], hy[iy]/2, hy[iy+1]/2, 2});
	}
	graph = ColumnGraph::Tensor(Nx, Ny, Nz);
	for (size_t k = 0; k < columns.size(); k++) {
		graph.cx[k] = columns[k].x0 + columns[k].wx / 2;
		graph.cy[k] = columns[k].y0 + columns[k].wy / 2;
	}
	mat.assign(N, Material::Vacuum);
	doping.assign(N, 0);
	cellName.assign(N, "");
	workFn.assign(N, 0);
}

Device::Device(const std::vector<Column>& columns_, const std::vector<double>& hz_, const Params& params_)
	: Nz((int)hz_.size()), N((int)(columns_.size() * hz_.size())), hz(hz_), columns(columns_), params(params_) {
	FindLinks();
	mat.assign(N, Material::Vacuum);
	doping.assign(N, 0);
	cellName.assign(N, "");
	workFn.assign(N, 0);
}

// Columns touch where one's right (top) edge lies on another's left (bottom)
// edge and their extents overlap.  Edge positions are matched exactly after
// rounding to 2^-20 LD (meshers place them on dyadic fractions of the unit).
void Device::FindLinks() {
	int ncol = (int)columns.size();
	links.assign(ncol, {});
	graph = ColumnGraph();
	graph.Nz = Nz;
	graph.adj.assign(ncol, {});
	for (const Column& c : columns) {
		graph.cx.push_back(c.x0 + c.wx / 2);
		graph.cy.push_back(c.y0 + c.wy / 2);
	}
	auto key = [](double v) { return (long long)std::llround(v * 1048576.0); };
	for (int dir : {0, 2}) {
		// edges[k] = (columns ending there, columns starting there)
		std::map<long long, std::pair<std::vector<int>, std::vector<int>>> edges;
		for (int k = 0; k < ncol; k++) {
			const Column& c = columns[k];
			double lo = dir == 0 ? c.x0 : c.y0, w = dir == 0 ? c.wx : c.wy;
			edges[key(lo + w)].first.push_back(k);
			edges[key(lo)].second.push_back(k);
		}
		auto start = [&](int k) { return dir == 0 ? columns[k].y0 : columns[k].x0; };
		auto end = [&](int k) { return dir == 0 ? columns[k].y0 + columns[k].wy : columns[k].x0 + columns[k].wx; };
		auto half = [&](int k) { return (dir == 0 ? columns[k].wx : columns[k].wy) / 2; };
		for (auto& e : edges) {
			std::vector<int>& A = e.second.first;
			std::vector<int>& B = e.second.second;
			if (A.empty() || B.empty()) continue;
			auto byStart = [&](int a, int b) { return start(a) < start(b); };
			std::sort(A.begin(), A.end(), byStart);
			std::sort(B.begin(), B.end(), byStart);
			size_t i = 0, j = 0;
			while (i < A.size() && j < B.size()) {
				int a = A[i], b = B[j];
				double lo = std::max(start(a), start(b)), hi = std::min(end(a), end(b));
				if (hi - lo > 1e-9) {
					links[a].push_back({a, b, hi - lo, half(a), half(b), (uint8_t)dir});
					graph.adj[a].push_back(b);
					graph.adj[b].push_back(a);
				}
				if (end(a) < end(b)) i++; else j++;
			}
		}
	}
	for (auto& l : links) {
		std::stable_sort(l.begin(), l.end(), [](const Link& p, const Link& q) {
			return p.dir != q.dir ? p.dir < q.dir : p.b < q.b;
		});
	}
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
			int col = c / Nz, iz = c % Nz;
			auto visit = [&](int c2) {
				if (mat[c2] == Material::Metal && comp[c2] < 0) {
					comp[c2] = k;
					stack.push_back(c2);
				}
			};
			if (iz > 0) visit(c - 1);
			if (iz + 1 < Nz) visit(c + 1);
			for (int j : graph.adj[col]) visit(j * Nz + iz);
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
		const Column& col = columns[c / Nz];
		si[c] = mat[c] == Material::Silicon;
		metal[c] = mat[c] == Material::Metal;
		eps[c] = Permittivity(mat[c]);
		vol[c] = col.wx * col.wy * hz[c % Nz];
	}

	// Faces, in cell order: +x links, +z, then +y links (on a tensor grid in
	// 2D, with hy = {1}, exactly the 2D engine's faces and arithmetic)
	faces.clear();
	auto addFace = [&](int c, int c2, double A, double d1, double d2, int dir) {
		if (metal[c] && metal[c2]) return;
		Face f;
		f.dir = (uint8_t)dir;
		f.area = A;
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
	};
	for (int c = 0; c < N; c++) {
		int k = c / Nz, iz = c % Nz;
		const Column& col = columns[k];
		for (const Link& l : links[k]) {
			if (l.dir == 0) addFace(c, l.b * Nz + iz, l.len * hz[iz], l.da, l.db, 0);
		}
		if (iz + 1 < Nz) addFace(c, c + 1, col.wx * col.wy, hz[iz]/2, hz[iz+1]/2, 1);
		for (const Link& l : links[k]) {
			if (l.dir == 2) addFace(c, l.b * Nz + iz, l.len * hz[iz], l.da, l.db, 2);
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
	const bool sparse = UseSparse();
	SetupSparse();
	BandLU<double> A;
	if (!sparse) A.Resize(N, Nyz, Nyz);
	auto add = [&](long i, long j, double v) { if (sparse) spEq.Add(i, j, v); else A.Add(i, j, v); };
	std::vector<double> R(N);
	int it;
	for (it = 1; it <= maxIter; it++) {
		if (sparse) spEq.Clear(); else A.Clear();
		std::fill(R.begin(), R.end(), 0.0);
		for (int c = 0; c < N; c++) {
			if (metal[c]) { add(c, c, 1); continue; }
			if (si[c]) {
				double nn = ni * std::exp(phi[c]), pp = ni * std::exp(-phi[c]);
				R[c] = (pp - nn + doping[c]) * vol[c];
				add(c, c, -(pp + nn) * vol[c]);
			} else {
				add(c, c, 0);
			}
		}
		for (size_t f = 0; f < faces.size(); f++) {
			const Face& F = faces[f];
			int a = F.a, b = F.b; double t = F.T;
			if (b >= 0) {
				double u = phi[b] - phi[a];
				R[a] += t*u; R[b] -= t*u;
				add(a, a, -t); add(a, b, t); add(b, b, -t); add(b, a, t);
			} else {
				R[a] += t * (bphi[f] - phi[a]);
				add(a, a, -t);
			}
		}
		for (int c = 0; c < N; c++) R[c] = -R[c];
		if (sparse) {
			if (!spEq.Factor(N, nullptr)) { message = "equilibrium solve: singular matrix"; return 0; }
			spEq.Solve({R.data()});
		} else {
			if (A.Factor() >= 0) { message = "equilibrium solve: singular matrix"; return 0; }
			A.Solve(R.data());
		}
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
// The tile solver's Newton step: GMRES on the whole bordered system
//     [A B] [dx]   [R]        A: cells (scaled by the sparse solver)
//     [C D] [dv] = [-G]       v: floating-node voltages
// preconditioned by the tiles for A and, for the nodes, the Schur complement
// S = D - C Y with Y = M^-1 B (M: the tile preconditioner), both from the last
// refactorization.

namespace {
// A sparse vector: (index, value) pairs.
typedef std::vector<std::pair<long, double>> SparseVec;
SparseVec Sparsify(const std::vector<double>& v) {
	SparseVec out;
	for (long i = 0; i < (long)v.size(); i++) if (v[i] != 0) out.push_back({i, v[i]});
	return out;
}

struct Bordered {
	long n, M; int K;
	const Csr* A;
	const std::vector<SparseVec>* B;   // scaled columns
	const std::vector<SparseVec>* C;   // scaled rows
	const std::vector<double>* D;
	void MatVec(const double* x, double* y) const {
		A->MatVec(x, y);
		const double* v = x + M;
		for (int k = 0; k < K; k++) {
			double vk = v[k];
			if (vk != 0) for (auto& e : (*B)[k]) y[e.first] += e.second * vk;
		}
		for (int k = 0; k < K; k++) {
			double s = 0;
			for (auto& e : (*C)[k]) s += e.second * x[e.first];
			for (int j = 0; j < K; j++) s += (*D)[k*K + j] * v[j];
			y[M + k] = s;
		}
	}
};

// Solve the K x K system S x = b in place (Gaussian elimination, pivoting).
bool DenseSolve(int K, std::vector<double> S, double* b) {
	for (int col = 0; col < K; col++) {
		int piv = col;
		for (int r = col + 1; r < K; r++) if (std::fabs(S[r*K + col]) > std::fabs(S[piv*K + col])) piv = r;
		if (S[piv*K + col] == 0) return false;
		if (piv != col) {
			for (int j = 0; j < K; j++) std::swap(S[col*K + j], S[piv*K + j]);
			std::swap(b[col], b[piv]);
		}
		for (int r = col + 1; r < K; r++) {
			double m = S[r*K + col] / S[col*K + col];
			for (int j = col; j < K; j++) S[r*K + j] -= m * S[col*K + j];
			b[r] -= m * b[col];
		}
	}
	for (int r = K - 1; r >= 0; r--) {
		double acc = b[r];
		for (int j = r + 1; j < K; j++) acc -= S[r*K + j] * b[j];
		b[r] = acc / S[r*K + r];
	}
	return true;
}

struct BorderedPre : Preconditioner {
	long M; int K;
	Preconditioner* tiles;
	const std::vector<SparseVec>* Y;   // M^-1 B (scaled; nonzero near each node)
	const std::vector<SparseVec>* C;   // C rows (scaled) when Y was made
	const std::vector<double>* S;
	bool ok = true;
	void Apply(const double* r, double* z) override {
		tiles->Apply(r, z);
		if (K == 0) return;
		std::vector<double> t(K);
		for (int k = 0; k < K; k++) {
			double s = r[M + k];
			for (auto& e : (*C)[k]) s -= e.second * z[e.first];
			t[k] = s;
		}
		if (!DenseSolve(K, *S, t.data())) ok = false;
		for (int k = 0; k < K; k++) {
			for (auto& e : (*Y)[k]) z[e.first] -= e.second * t[k];
			z[M + k] = t[k];
		}
	}
};
}

bool Device::TileStep(std::vector<std::vector<double>>& rhs, const std::vector<std::vector<double>>& Crow,
                      const std::vector<double>& D, const std::vector<double>& G, std::vector<double>& dv,
                      bool refactor, bool transient) {
	(void)transient;
	const long M = 3L * N;
	const int K = (int)dv.size();
	// unknowns scaled to dphi, dn/n, dp/p
	std::vector<double> colScale(M, 1.0);
	for (int c = 0; c < N; c++) {
		if (si[c]) { colScale[3L*c+1] = n[c]; colScale[3L*c+2] = p[c]; }
	}
	double t0 = Now();
	if (!refactor && (!factorsValid || !sp.Assemble(M, nullptr, true))) refactor = true;
	std::vector<SparseVec> Bs(K), Cs(K);
	for (int attempt = 0; attempt < 2; attempt++) {
		if (refactor) {
			sp.Assemble(M, colScale.data());
			double t1 = Now();
			tAssemble += t1 - t0;
			if (!sp.Refactor()) { message = "Newton: singular tile"; return false; }
			factorCount++; lastFactors++;
			t0 = Now();
			tFactor += t0 - t1;
		}
		const std::vector<double>& rs = sp.RowScale();
		const std::vector<double>& cs = sp.ColScale();
		for (int k = 0; k < K; k++) {
			Bs[k].clear(); Cs[k].clear();
			for (long i = 0; i < M; i++) {
				if (rhs[1+k][i] != 0) Bs[k].push_back({i, rhs[1+k][i] * rs[i]});
				if (Crow[k][i] != 0) Cs[k].push_back({i, Crow[k][i] * cs[i]});
			}
		}
		if (refactor) {
			// Y = M^-1 B and S = D - C Y, kept with the tile factors
			tileY.assign(K, {});
			std::vector<double> bk(M), yk(M);
			for (int k = 0; k < K; k++) {
				std::fill(bk.begin(), bk.end(), 0.0);
				for (auto& e : Bs[k]) bk[e.first] = e.second;
				sp.Pre().Apply(bk.data(), yk.data());
				tileY[k] = Sparsify(yk);
			}
			tileC = Cs;
			tileS = D;
			std::fill(yk.begin(), yk.end(), 0.0);
			for (int j = 0; j < K; j++) {
				for (auto& e : tileY[j]) yk[e.first] = e.second;
				for (int k = 0; k < K; k++) {
					double s = 0;
					for (auto& e : Cs[k]) s += e.second * yk[e.first];
					tileS[k*K + j] -= s;
				}
				for (auto& e : tileY[j]) yk[e.first] = 0;
			}
			factorsValid = true;
			tileExtraIters = 0;
		}
		Bordered op{M + K, M, K, &sp.Matrix(), &Bs, &Cs, &D};
		BorderedPre pre;
		pre.M = M; pre.K = K; pre.tiles = &sp.Pre(); pre.Y = &tileY; pre.C = &tileC; pre.S = &tileS;
		std::vector<double> b(M + K), x(M + K);
		for (long i = 0; i < M; i++) b[i] = rhs[0][i] * rs[i];
		for (int k = 0; k < K; k++) b[M + k] = -G[k];
		int it = Gmres(op, pre, b.data(), x.data(), params.linearTol);
		sp.lastIterations = it;
		if (it > 0) gmresTotal += it;
		if (it < 0 || !pre.ok) {
			if (refactor) { message = "Newton: GMRES did not converge"; tSolve += Now() - t0; return false; }
			refactor = true;       // try again with fresh tile factors
			continue;
		}
		// Refactor (next time) once the iterations the stale factors have
		// cost beyond a fresh set's add up to about what a refactorization
		// costs (counted in iterations, so runs are repeatable).
		if (refactor) tileIters0 = it;
		else if (it > tileIters0) {
			tileExtraIters += it - tileIters0;
			if (tileExtraIters > params.tileRefactorIters) factorsValid = false;
		}
		for (long i = 0; i < M; i++) rhs[0][i] = x[i] * cs[i];
		for (int k = 0; k < K; k++) dv[k] = x[M + k];
		tSolve += Now() - t0;
		return true;
	}
	return false;
}

//----------------------------------------------------------------------
// Fully coupled Newton on (phi, n, p) and the floating-node voltages.

int Device::Newton(double dt, int maxIter, double tol) {
	if (tol <= 0) tol = params.tol;
	const bool transient = dt > 0;
	const long M = 3L * N;
	const double ni = params.ni, ni2 = ni*ni, tau = params.tau, mun = params.mun, mup = params.mup;

	std::vector<int> fl, kOf(nodes.size(), -1);
	for (size_t k = 0; k < nodes.size(); k++) {
		if (nodes[k].floating) { kOf[k] = (int)fl.size(); fl.push_back((int)k); }
	}
	const int K = (int)fl.size();

	const bool sparse = UseSparse();
	const bool single = params.single && !sparse;
	const int P = sparse ? 0 : ThreadsWanted();
	if (sparse) SetupSparse();
	else if (single && sfKey != P) { sf.Setup(Nx, 3*Nyz, P); sfKey = P; factorsValid = false; }
	else if (!single && sdKey != P) { sd.Setup(Nx, 3*Nyz, P); sdKey = P; factorsValid = false; }
	const int key = sparse ? -1 - params.linear : P;
	const bool tiles = sparse && sp.UsesTiles();
	if (factSingle != single || factKey != key || factFl != fl) factorsValid = false;
	std::vector<double> colScale;
	const bool reuse = params.reuse > 0;
	// jac: assemble the Jacobian and factor it this iteration
	bool jac = true;
	bool dumping = false;
	auto add = [&](long i, long j, double v) {
		if (!jac) return;
		if (sparse) sp.Add(i, j, v);
		else if (single) sf.Add(i, j, (float)v); else sd.Add(i, j, v);
		if (dumping) dumpJ.push_back({(int)i, (int)j, v});
	};

	// rhs[0] = residual (then the Newton step), rhs[1+k] = column B_k
	std::vector<std::vector<double>> rhs(K + 1, std::vector<double>(M));
	std::vector<std::vector<double>> Crow(K, std::vector<double>(M));
	std::vector<double> G(K), D(K * K);
	double lastStep = 0;
	lastFactors = 0;

	for (int it = 1; it <= maxIter; it++) {
		double t0 = Now();
		jac = !reuse || !factorsValid;
		// tiles: a fresh Jacobian every iteration (for GMRES), and the kept
		// tile factors as its preconditioner until GMRES slows down
		const bool refactor = jac;
		if (tiles) jac = true;
		dumping = jac && dumpLeft > 0;
		dumpJ.clear();
		if (jac) {
			if (sparse) sp.Clear(); else if (single) sf.Clear(); else sd.Clear();
			for (auto& v : rhs) std::fill(v.begin(), v.end(), 0.0);
			for (auto& v : Crow) std::fill(v.begin(), v.end(), 0.0);
			std::fill(D.begin(), D.end(), 0.0);
		} else {
			std::fill(rhs[0].begin(), rhs[0].end(), 0.0);
		}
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
				add(a+1, a+1, 1);
				add(a+2, a+2, 1);
				if (metal[c]) add(a, a, 1);
				continue;
			}
			double hv = vol[c], nc = n[c], pc = p[c];
			R[a] += (pc - nc + doping[c]) * hv;
			add(a, a+1, -hv);
			add(a, a+2, hv);
			double Dn = tau * (nc + pc + 2*ni);
			double U = (nc*pc - ni2) / Dn;
			R[a+1] += hv*U; R[a+2] += hv*U;
			if (transient) {
				R[a+1] += hv * (nc - nOld[c]) / dt;
				R[a+2] += hv * (pc - pOld[c]) / dt;
			}
			if (!jac) continue;
			double dUdn = hv * (pc - tau*U) / Dn, dUdp = hv * (nc - tau*U) / Dn;
			double tn = transient ? hv / dt : 0;
			add(a+1, a+1, dUdn + tn);
			add(a+1, a+2, dUdp);
			add(a+2, a+1, dUdn);
			add(a+2, a+2, dUdp + tn);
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
				add(a, a, -t); add(a, b, t); add(b, b, -t); add(b, a, t);
			} else {
				u = bphi[f] - phi[ca];
				R[a] += t*u;
				add(a, a, -t);
				k = kOf[F.node];
				if (k >= 0) {
					if (jac) rhs[1+k][a] += t;
					if (transient || !nodes[fl[k]].ohmic) {
						G[k] += t*u;
						if (jac) {
							Crow[k][a] -= t;
							D[k*K + k] += t;
						}
					}
				}
			}
			if (!F.act) continue;
			double nB, pB;
			if (cb >= 0) { nB = n[cb]; pB = p[cb]; } else { nB = F.n0; pB = F.p0; }
			double cn = mun * F.CC, cp = mup * F.CC;
			double Bp = Bern(u), Bm = Bern(-u);
			double Fn = cn * (n[ca]*Bm - nB*Bp);
			double Fp = cp * (p[ca]*Bp - pB*Bm);
			R[a+1] += Fn; R[a+2] += Fp;
			if (cb >= 0) { R[b+1] -= Fn; R[b+2] -= Fp; }
			if (k >= 0) G[k] += (transient ? dt : 1) * (Fn - Fp);
			if (!jac) continue;
			double dBp = BernD(u), dBm = BernD(-u);
			double Fn_nA = cn*Bm, Fn_nB = -cn*Bp, Fn_u = -cn * (n[ca]*dBm + nB*dBp);
			double Fp_pA = cp*Bp, Fp_pB = -cp*Bm, Fp_u = cp * (p[ca]*dBp + pB*dBm);
			add(a+1, a+1, Fn_nA);
			add(a+1, a, -Fn_u);
			add(a+2, a+2, Fp_pA);
			add(a+2, a, -Fp_u);
			if (k >= 0) {
				rhs[1+k][a+1] += Fn_u;
				rhs[1+k][a+2] += Fp_u;
				double w = transient ? dt : 1;
				Crow[k][a+1] += w * Fn_nA;
				Crow[k][a+2] -= w * Fp_pA;
				Crow[k][a] -= w * (Fn_u - Fp_u);
				D[k*K + k] += w * (Fn_u - Fp_u);
			}
			if (cb < 0) continue;
			add(a+1, b+1, Fn_nB);
			add(a+1, b, Fn_u);
			add(a+2, b+2, Fp_pB);
			add(a+2, b, Fp_u);
			add(b+1, b+1, -Fn_nB);
			add(b+1, b, -Fn_u);
			add(b+1, a+1, -Fn_nA);
			add(b+1, a, Fn_u);
			add(b+2, b+2, -Fp_pB);
			add(b+2, b, -Fp_u);
			add(b+2, a+2, -Fp_pA);
			add(b+2, a, Fp_u);
		}
		for (long r = 0; r < M; r++) R[r] = -R[r];
		if (dumping) { DumpJacobian(R); dumpLeft--; dumping = false; }

		// Solve [A B; C D] [dx; dv] = -[R; G] by block elimination.  Without a
		// new Jacobian, only the residual is solved, with the kept factors and
		// the kept A^-1 B, C and D.
		double t1 = Now();
		tAssemble += t1 - t0;
		std::vector<double> dv(K);
		if (tiles) {
			if (!TileStep(rhs, Crow, D, G, dv, refactor, transient)) { factorsValid = false; return 0; }
			factSingle = false; factKey = key; factFl = fl;
			t0 = Now();
		} else {
			if (jac) {
				long bad;
				if (sparse) {
					// unknowns scaled to dphi, dn/n, dp/p
					colScale.assign(M, 1.0);
					for (int c = 0; c < N; c++) {
						if (si[c]) { colScale[3L*c+1] = n[c]; colScale[3L*c+2] = p[c]; }
					}
					bad = sp.Factor(M, colScale.data()) ? -1 : 0;
				} else {
					bad = single ? sf.Factor() : sd.Factor();
				}
				if (bad >= 0) { message = "Newton: singular matrix"; factorsValid = false; return 0; }
				factorCount++; lastFactors++;
			}
			t0 = Now(); tFactor += t0 - t1;
			size_t nr = jac ? rhs.size() : 1;
			if (sparse) {
				std::vector<double*> ptrs;
				for (size_t q = 0; q < nr; q++) ptrs.push_back(rhs[q].data());
				if (!sp.Solve(ptrs)) message = "Newton: GMRES did not converge";
			} else if (single) {
				rhsf.resize(nr);
				std::vector<float*> ptrs;
				for (size_t q = 0; q < nr; q++) {
					rhsf[q].resize(M);
					for (long i = 0; i < M; i++) rhsf[q][i] = (float)rhs[q][i];
					ptrs.push_back(rhsf[q].data());
				}
				sf.Solve(ptrs);
				for (size_t q = 0; q < nr; q++) {
					for (long i = 0; i < M; i++) rhs[q][i] = rhsf[q][i];
				}
			} else {
				std::vector<double*> ptrs;
				for (size_t q = 0; q < nr; q++) ptrs.push_back(rhs[q].data());
				sd.Solve(ptrs);
			}
			tSolve += Now() - t0;
			if (jac && reuse) {
				factorsValid = true; factSingle = single; factKey = key; factFl = fl;
				factY.assign(rhs.begin() + 1, rhs.end());
				factC = Crow;
				factD = D;
			}
			const std::vector<std::vector<double>>& Cr = jac ? Crow : factC;
			const std::vector<double>& DD = jac ? D : factD;
			std::vector<double>& d = rhs[0];
			if (K > 0) {
				// (D - C Y_B) dv = -G - C y_R, by Gaussian elimination with pivoting
				std::vector<double> S(K * K), s(K);
				for (int k = 0; k < K; k++) {
					double acc = -G[k];
					for (long i = 0; i < M; i++) acc -= Cr[k][i] * d[i];
					s[k] = acc;
					for (int j = 0; j < K; j++) {
						double sum = DD[k*K + j];
						const std::vector<double>& yj = jac ? rhs[1+j] : factY[j];
						for (long i = 0; i < M; i++) sum -= Cr[k][i] * yj[i];
						S[k*K + j] = sum;
					}
				}
				for (int col = 0; col < K; col++) {
					int piv = col;
					for (int r = col + 1; r < K; r++) {
						if (std::fabs(S[r*K + col]) > std::fabs(S[piv*K + col])) piv = r;
					}
					if (S[piv*K + col] == 0) { message = "Newton: singular node system"; factorsValid = false; return 0; }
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
					const std::vector<double>& yj = jac ? rhs[1+j] : factY[j];
					for (long i = 0; i < M; i++) d[i] -= yj[i] * dv[j];
				}
			}
		}
		std::vector<double>& d = rhs[0];

		// damped update: potential steps of at most maxDphi; densities may fall
		// by at most a factor of 10 per iteration
		double maxPhi = 0, maxRel = 0;
		for (int c = 0; c < N; c++) maxPhi = std::max(maxPhi, std::fabs(d[3L*c]));
		for (double v : dv) maxPhi = std::max(maxPhi, std::fabs(v));
		const double cap = params.maxDphi > 0 ? params.maxDphi : 1;
		double alpha = maxPhi > cap ? cap / maxPhi : 1;
		// relative density changes count down to a floor (far below any
		// density that matters: depleted regions reach 1e-30 and less)
		const double floorD = 1e-6 * ni2;
		for (int c = 0; c < N; c++) {
			if (metal[c]) continue;
			long a = 3L*c;
			phi[c] += alpha * d[a];
			if (!si[c]) continue;
			maxRel = std::max(maxRel, std::fabs(d[a+1]) / std::max(n[c], floorD));
			n[c] = std::max(n[c] + alpha * d[a+1], n[c] / 10);
			maxRel = std::max(maxRel, std::fabs(d[a+2]) / std::max(p[c], floorD));
			p[c] = std::max(p[c] + alpha * d[a+2], p[c] / 10);
		}
		if (K > 0) {
			for (int k = 0; k < K; k++) nodes[fl[k]].v += alpha * dv[k];
			UpdateBoundary();
		}
		lastIterations = it;
		iterCount++;
		if (!(maxPhi == maxPhi) || !(maxRel == maxRel)) { message = "Newton: NaN"; factorsValid = false; return 0; }
		if (std::getenv("SEMISIM_TRACE")) {
			double mdv = 0; for (double v : dv) mdv = std::max(mdv, std::fabs(v));
			int cmax = 0; double big = 0, cnt = 0;
			for (int c = 0; c < N; c++) { double a = std::fabs(d[3L*c]); if (a > big) { big = a; cmax = c; } if (a > 1) cnt++; }
			std::fprintf(stderr, "newton %d: dphi %.3g rel %.3g alpha %.3g gmres %d%s  [dv %.3g; cell max %.3g at %d (%s), %g cells > 1]\n", it, maxPhi, maxRel, alpha, sp.lastIterations, tiles && refactor ? " (refactor)" : "",
				mdv, big, cmax, si[cmax] ? "si" : metal[cmax] ? "metal" : "ox", cnt);
		}
		if (maxPhi < tol && maxRel < tol) return it;
		// With kept factors, refactor when the step stops shrinking fast enough.
		double step = std::max(maxPhi, maxRel);
		if (reuse && !jac && lastStep > 0 && step > params.reuse * lastStep) factorsValid = false;
		lastStep = step;
	}
	factorsValid = false;
	return 0;
}

// The dump format (native byte order): int32 Nx, Ny, Nz, K (floating nodes),
// int64 M (unknowns), int64 T (triplets, duplicates not merged); then T of
// (int32 i, int32 j, double v); then M doubles of -residual; then N doubles
// each of n and p; then N bytes of the cell flags (1 silicon, 2 metal).
void Device::DumpJacobian(const std::vector<double>& R) {
	std::string path = dumpPath + "_" + std::to_string(dumpIndex++) + ".bin";
	FILE* fp = std::fopen(path.c_str(), "wb");
	if (!fp) return;
	int32_t hdr[4] = {tensor ? Nx : (int)columns.size(), tensor ? Ny : 1, Nz, 0};
	for (const Node& nd : nodes) if (nd.floating) hdr[3]++;
	int64_t sz[2] = {(int64_t)R.size(), (int64_t)dumpJ.size()};
	std::fwrite(hdr, sizeof hdr, 1, fp);
	std::fwrite(sz, sizeof sz, 1, fp);
	for (const Triplet& t : dumpJ) {
		std::fwrite(&t.i, 4, 1, fp); std::fwrite(&t.j, 4, 1, fp); std::fwrite(&t.v, 8, 1, fp);
	}
	std::fwrite(R.data(), 8, R.size(), fp);
	std::fwrite(n.data(), 8, N, fp);
	std::fwrite(p.data(), 8, N, fp);
	std::vector<uint8_t> flags(N);
	for (int c = 0; c < N; c++) flags[c] = si[c] ? 1 : metal[c] ? 2 : 0;
	std::fwrite(flags.data(), 1, N, fp);
	std::fclose(fp);
	dumpJ.clear();
}

//----------------------------------------------------------------------
// Gummel iteration.  Each outer iteration solves, in turn:
//   1. Poisson for phi (and the floating-node voltages), with the quasi-Fermi
//      levels frozen, so n = nRef e^(phi - phiRef) and p = pRef e^(phiRef - phi):
//      gummelInner Newton iterations on one unknown per cell;
//   2. electron continuity for n at the new phi (linear but for recombination,
//      linearized about the present n, p);
//   3. hole continuity for p, likewise, with the new n.
// Each is a scalar banded system with half-bandwidth Ny Nz (Newton's is 3 Ny Nz),
// so a factorization costs about 1/27 of Newton's.  The floating-node charge
// (or, for an ohmic node in DC, current) balance joins the Poisson solve, with
// the contact currents' dependence on phi and v through the frozen
// quasi-Fermi levels; the carriers' response is caught by the outer loop.

// Solve A x = r for the bordered system [A B; C D] [x; v] = [r; g], given A
// factored and Y = A^-1 B.  On entry x holds A^-1 r.
static bool SchurSolve(int K, long M, std::vector<double>& x, std::vector<double>& v,
                       const std::vector<std::vector<double>>& Y, const std::vector<std::vector<double>>& C,
                       const std::vector<double>& D, const std::vector<double>& g) {
	v.assign(K, 0);
	if (K == 0) return true;
	std::vector<double> S(K * K), s(K);
	for (int k = 0; k < K; k++) {
		double acc = g[k];
		for (long i = 0; i < M; i++) acc -= C[k][i] * x[i];
		s[k] = acc;
		for (int j = 0; j < K; j++) {
			double sum = D[k*K + j];
			for (long i = 0; i < M; i++) sum -= C[k][i] * Y[j][i];
			S[k*K + j] = sum;
		}
	}
	for (int col = 0; col < K; col++) {
		int piv = col;
		for (int r = col + 1; r < K; r++) if (std::fabs(S[r*K + col]) > std::fabs(S[piv*K + col])) piv = r;
		if (S[piv*K + col] == 0) return false;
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
		for (int j = r + 1; j < K; j++) acc -= S[r*K + j] * v[j];
		v[r] = acc / S[r*K + r];
	}
	for (int j = 0; j < K; j++) for (long i = 0; i < M; i++) x[i] -= Y[j][i] * v[j];
	return true;
}

int Device::Gummel(double dt, int maxIter, double tol) {
	if (!tensor) { message = "Gummel: needs a tensor-product grid"; return 0; }
	if (tol <= 0) tol = params.tol;
	if (maxIter <= 0) maxIter = params.gummelMax;
	const bool transient = dt > 0;
	const double w = transient ? dt : 1;
	const double ni = params.ni, ni2 = ni*ni, tau = params.tau, mun = params.mun, mup = params.mup;

	std::vector<int> fl, kOf(nodes.size(), -1);
	for (size_t k = 0; k < nodes.size(); k++) {
		if (nodes[k].floating) { kOf[k] = (int)fl.size(); fl.push_back((int)k); }
	}
	const int K = (int)fl.size();
	// relaxation step: dt in a transient, a pseudo time step in DC
	// (in DC, only with a floating node that touches silicon, whose current
	// balance plain Gummel resolves very slowly)
	bool ohmicFloat = false;
	for (int k : fl) if (nodes[k].ohmic) ohmicFloat = true;
	const double rdt = transient ? dt : (ohmicFloat ? params.gummelDtDC : 0);
	const bool relax = params.gummelRelax && rdt > 0;
	double lastStep = 0, rho = 0;
	factorsValid = false;   // Newton's kept factors do not survive a Gummel solve

	BandLU<double> A;
	A.Resize(N, Nyz, Nyz);
	std::vector<double> R(N), phiRef(N), nRef(N), pRef(N), phiStart(N), nStart(N), pStart(N), G(K), D(K*K), dv;
	std::vector<std::vector<double>> Y(K, std::vector<double>(N)), C(K, std::vector<double>(N));
	lastFactors = 0;

	for (int it = 1; it <= maxIter; it++) {
		phiStart = phi; nStart = n; pStart = p;
		std::vector<double> vStart;
		for (int k = 0; k < K; k++) vStart.push_back(nodes[fl[k]].v);

		// 1. Poisson with frozen quasi-Fermi levels; or, with gummelRelax in a
		// transient, the Poisson step with the continuity equations eliminated
		// approximately (dn = -dt/vol (Rn + dRn/dphi dphi), likewise p), so that
		// the carriers' drift response to the potential enters as a conductivity
		// alongside the permittivity: the matrix stays scalar, with the same
		// pattern.  Without it, a step much longer than the dielectric relaxation
		// time converges very slowly.
		phiRef = phi; nRef = n; pRef = p;
		const int inners = relax ? 1 : params.gummelInner;
		for (int inner = 0; inner < inners; inner++) {
			double t0 = Now();
			A.Clear();
			std::fill(R.begin(), R.end(), 0.0);
			std::fill(D.begin(), D.end(), 0.0);
			for (int k = 0; k < K; k++) {
				std::fill(Y[k].begin(), Y[k].end(), 0.0);
				std::fill(C[k].begin(), C[k].end(), 0.0);
				const Node& nd = nodes[fl[k]];
				G[k] = transient ? -qOld[fl[k]] : (nd.ohmic ? 0 : -nd.q0);
			}
			for (int c = 0; c < N; c++) {
				if (!si[c]) { if (metal[c]) A.Add(c, c, 1); continue; }
				double e = std::exp(phi[c] - phiRef[c]);
				double nc = nRef[c] * e, pc = pRef[c] / e;
				R[c] += (pc - nc + doping[c]) * vol[c];
				if (relax && transient) R[c] += vol[c] * ((nc - nOld[c]) - (pc - pOld[c]));
				if (!relax) A.Add(c, c, -(pc + nc) * vol[c]);
			}
			for (size_t f = 0; f < faces.size(); f++) {
				const Face& F = faces[f];
				int a = F.a, b = F.b; double t = F.T;
				int k = -1;
				double u;
				if (b >= 0) {
					u = phi[b] - phi[a];
					R[a] += t*u; R[b] -= t*u;
					A.Add(a, a, -t); A.Add(a, b, t); A.Add(b, b, -t); A.Add(b, a, t);
				} else {
					u = bphi[f] - phi[a];
					R[a] += t*u;
					A.Add(a, a, -t);
					k = kOf[F.node];
					if (k >= 0) {
						Y[k][a] += t;
						if (transient || !nodes[fl[k]].ohmic) {
							G[k] += t*u;
							C[k][a] -= t;
							D[k*K + k] += t;
						}
					}
				}
				if (!F.act || (k < 0 && !relax)) continue;
				double e = std::exp(phi[a] - phiRef[a]);
				double na = nRef[a] * e, pa = pRef[a] / e;
				double nB = b >= 0 ? n[b] : F.n0, pB = b >= 0 ? p[b] : F.p0;
				double cn = mun * F.CC, cp = mup * F.CC;
				double Bp = Bern(u), Bm = Bern(-u), dBp = BernD(u), dBm = BernD(-u);
				double Fn = cn * (na*Bm - nB*Bp), Fp = cp * (pa*Bp - pB*Bm);
				double Fn_u = -cn * (na*dBm + nB*dBp), Fp_u = cp * (pa*dBp + pB*dBm);
				if (relax) {
					double J = rdt * (Fn - Fp), g = rdt * (Fn_u - Fp_u);
					R[a] += J;
					A.Add(a, a, -g);
					if (b >= 0) {
						R[b] -= J;
						A.Add(a, b, g); A.Add(b, b, -g); A.Add(b, a, g);
					} else if (k >= 0) {
						Y[k][a] += g;
					}
				}
				if (k < 0) continue;
				// the node's contact current, with the densities frozen (relax) or
				// their quasi-Fermi levels frozen
				double dna = relax ? 0 : na, dpa = relax ? 0 : -pa;
				G[k] += w * (Fn - Fp);
				C[k][a] += w * ((cn*Bm*dna - Fn_u) - (cp*Bp*dpa - Fp_u));
				D[k*K + k] += w * (Fn_u - Fp_u);
			}
			for (int c = 0; c < N; c++) R[c] = -R[c];
			for (int k = 0; k < K; k++) G[k] = -G[k];
			double t1 = Now(); tAssemble += t1 - t0;
			if (A.Factor() >= 0) { message = "Gummel: singular Poisson matrix"; return 0; }
			factorCount++; lastFactors++;
			double t2 = Now(); tFactor += t2 - t1;
			A.Solve(R.data());
			for (int k = 0; k < K; k++) A.Solve(Y[k].data());
			linearCount += 1 + K;
			if (!SchurSolve(K, N, R, dv, Y, C, D, G)) { message = "Gummel: singular node system"; return 0; }
			tSolve += Now() - t2;
			double maxd = 0;
			for (int c = 0; c < N; c++) maxd = std::max(maxd, std::fabs(R[c]));
			for (double x : dv) maxd = std::max(maxd, std::fabs(x));
			double alpha = maxd > 1 ? 1 / maxd : 1;
			for (int c = 0; c < N; c++) if (!metal[c]) phi[c] += alpha * R[c];
			if (K > 0) {
				for (int k = 0; k < K; k++) nodes[fl[k]].v += alpha * dv[k];
				UpdateBoundary();
			}
			if (maxd < tol) break;
		}
		if (!relax) {
			for (int c = 0; c < N; c++) {
				if (!si[c]) continue;
				double e = std::exp(phi[c] - phiRef[c]);
				n[c] = nRef[c] * e; p[c] = pRef[c] / e;
			}
		}

		// 2, 3. continuity for n, then p (one Newton step each: exact but for
		// the recombination term's dependence on the carrier itself)
		for (int carrier = 0; carrier < 2; carrier++) {
			double t0 = Now();
			std::vector<double>& x = carrier == 0 ? n : p;
			const std::vector<double>& xOld = carrier == 0 ? nOld : pOld;
			const double mu = carrier == 0 ? mun : mup;
			A.Clear();
			std::fill(R.begin(), R.end(), 0.0);
			for (int c = 0; c < N; c++) {
				if (!si[c]) { A.Add(c, c, 1); continue; }
				double hv = vol[c], nc = n[c], pc = p[c];
				double Dn = tau * (nc + pc + 2*ni);
				double U = (nc*pc - ni2) / Dn;
				R[c] += hv*U;
				double dU = hv * ((carrier == 0 ? pc : nc) - tau*U) / Dn;
				if (transient) { R[c] += hv * (x[c] - xOld[c]) / dt; dU += hv / dt; }
				A.Add(c, c, dU);
			}
			for (size_t f = 0; f < faces.size(); f++) {
				const Face& F = faces[f];
				if (!F.act) continue;
				int a = F.a, b = F.b;
				double u = (b >= 0 ? phi[b] : bphi[f]) - phi[a];
				// electrons: F = cn (xA B(-u) - xB B(u)); holes: the same with u -> -u
				double s = carrier == 0 ? u : -u;
				double cc = mu * F.CC, B1 = Bern(-s), B2 = Bern(s);
				double xB = b >= 0 ? x[b] : (carrier == 0 ? F.n0 : F.p0);
				double Fl = cc * (x[a]*B1 - xB*B2);
				R[a] += Fl;
				A.Add(a, a, cc*B1);
				if (b < 0) continue;
				R[b] -= Fl;
				A.Add(a, b, -cc*B2);
				A.Add(b, b, cc*B2);
				A.Add(b, a, -cc*B1);
			}
			for (int c = 0; c < N; c++) R[c] = -R[c];
			double t1 = Now(); tAssemble += t1 - t0;
			if (A.Factor() >= 0) { message = "Gummel: singular continuity matrix"; return 0; }
			factorCount++; lastFactors++;
			double t2 = Now(); tFactor += t2 - t1;
			A.Solve(R.data());
			linearCount++;
			tSolve += Now() - t2;
			for (int c = 0; c < N; c++) if (si[c]) x[c] = std::max(x[c] + R[c], x[c] / 10);
		}

		// convergence: the outer iteration's changes
		double maxPhi = 0, maxRel = 0;
		for (int c = 0; c < N; c++) {
			maxPhi = std::max(maxPhi, std::fabs(phi[c] - phiStart[c]));
			if (!si[c]) continue;
			maxRel = std::max(maxRel, std::fabs(n[c] - nStart[c]) / nStart[c]);
			maxRel = std::max(maxRel, std::fabs(p[c] - pStart[c]) / pStart[c]);
		}
		for (int k = 0; k < K; k++) maxPhi = std::max(maxPhi, std::fabs(nodes[fl[k]].v - vStart[k]));
		lastIterations = it;
		iterCount++;
		if (!(maxPhi == maxPhi) || !(maxRel == maxRel)) { message = "Gummel: NaN"; return 0; }
		// Gummel converges linearly, so a small change can hide a large error:
		// estimate the contraction ratio rho from successive changes, and stop
		// when the remaining error, about step rho / (1 - rho), is below tol.
		double step = std::max(maxPhi, maxRel);
		if (lastStep > 0) rho = std::max(0.5 * rho, std::min(step / lastStep, 0.999));
		lastStep = step;
		if (step < tol && (it > 1 || step < tol / 10) && step * rho / (1 - rho) < tol) return it;
	}
	return 0;
}

// Strips for the Newton solver: params.threads, else 2 (small systems: 1).
// Two strips, each eliminated toward the one separator between them, do no
// more arithmetic than one, and halve the factorization time.  More strips
// add middle strips, which cost about 4x per column, so they only pay with
// several equally fast cores; on an M6 (2 fast cores and 4 slower ones) 3 to 6
// strips are all slower than 2.
int Device::ThreadsWanted() const {
	if (params.threads > 0) return params.threads;
	if (3L * N < 3000) return 1;
	return std::thread::hardware_concurrency() >= 2 ? 2 : 1;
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
	predDt = 0;                  // the predictor extrapolates along the continuation
	while (true) {
		double tryF = std::min(frac + step, 1.0);
		for (size_t i = 0; i < drv.size(); i++) nodes[drv[i]].v = start[i] + tryF * (target[i] - start[i]);
		UpdateBoundary();
		Snapshot snap = Save();
		Predict(tryF - frac);
		int it = Solve(0);
		if (std::getenv("SEMISIM_TRACE")) {
			std::fprintf(stderr, "DC step to %.4f (step %.4f): %s after %d; nodes", tryF, tryF - frac, it ? "ok" : "FAILED", it ? it : lastIterations);
			for (auto& nd : nodes) std::fprintf(stderr, " %s=%.3f%s", nd.name.c_str(), nd.v, nd.floating ? "(f)" : "");
			std::fprintf(stderr, "\n");
		}
		if (it) {
			RecordChange(snap, tryF - frac);
			frac = tryF;
			newtonTotal += it;
			if (frac >= 1) break;
			// grow the step when the solve was easy (Gummel: under 30 outer iterations)
			int effort = params.method == 1 ? it / 5 : lastFactors;
			if (effort < 6) step *= 1.5;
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
	predDt = 0;
	SaveOld();
	return true;
}

// Start a step of dt from the last step's changes, extrapolated.
void Device::Predict(double dt) {
	if (!params.predict || predDt <= 0 || predPhi.size() != (size_t)N) return;
	double r = dt / predDt;
	const double lim = std::log(10.0);
	for (int c = 0; c < N; c++) {
		if (metal[c]) continue;
		phi[c] += r * predPhi[c];
		if (!si[c]) continue;
		n[c] *= std::exp(std::max(-lim, std::min(lim, r * predLn[c])));
		p[c] *= std::exp(std::max(-lim, std::min(lim, r * predLp[c])));
	}
	bool any = false;
	for (size_t k = 0; k < nodes.size(); k++) {
		if (nodes[k].floating) { nodes[k].v += r * predV[k]; any = true; }
	}
	if (any) UpdateBoundary();
}

// Keep the change from state s to now, over a step h, for Predict.
void Device::RecordChange(const Snapshot& s, double h) {
	if (!params.predict) return;
	predPhi.assign(N, 0); predLn.assign(N, 0); predLp.assign(N, 0);
	for (int c = 0; c < N; c++) {
		predPhi[c] = phi[c] - s.phi[c];
		if (si[c]) { predLn[c] = std::log(n[c] / s.n[c]); predLp[c] = std::log(p[c] / s.p[c]); }
	}
	predV.assign(nodes.size(), 0);
	for (size_t k = 0; k < nodes.size(); k++) predV[k] = nodes[k].v - s.v[k];
	predDt = h;
}

bool Device::Step(double dt, int depth) {
	Snapshot snap = Save();
	Predict(dt);
	if (Solve(dt)) {
		RecordChange(snap, dt);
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

void Device::CurrentDensity(char carrier, std::vector<double>& jx, std::vector<double>& jy,
                            std::vector<double>& jz) const {
	jx.assign(N, 0); jy.assign(N, 0); jz.assign(N, 0);
	std::vector<int> wx(N, 0), wy(N, 0), wz(N, 0);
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
		J /= F.area;
		if (F.dir == 0) {
			jx[a] += J; wx[a]++;
			if (b >= 0) { jx[b] += J; wx[b]++; }
		} else if (F.dir == 1) {
			jz[a] += J; wz[a]++;
			if (b >= 0) { jz[b] += J; wz[b]++; }
		} else {
			jy[a] += J; wy[a]++;
			if (b >= 0) { jy[b] += J; wy[b]++; }
		}
	}
	for (int c = 0; c < N; c++) {
		if (wx[c]) jx[c] /= wx[c];
		if (wy[c]) jy[c] /= wy[c];
		if (wz[c]) jz[c] /= wz[c];
	}
}

} // namespace semisim
