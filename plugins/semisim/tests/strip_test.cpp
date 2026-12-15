//
//  plugins/semisim/tests/strip_test.cpp
//
//  Standalone test and benchmark of StripSolver (../strips.h) against plain
//  band LU, on random block-tridiagonal matrices shaped like the Newton
//  systems (m unknowns per grid column, coupling within a column and to the
//  neighboring columns).  Checks the solution error for several strip counts
//  in double and float, then times factorization at device sizes.
//
//  Build and run (from the repo root; not part of the engine build):
//      clang++ -std=c++17 -O3 -I plugins/semisim plugins/semisim/tests/strip_test.cpp -o /tmp/strip_test
//      /tmp/strip_test               full run
//      /tmp/strip_test quick         timing at inverter size only, strips 2-8
//      /tmp/strip_test quick serial  the same with the strips factored one after another
//

#include "strips.h"
#include <chrono>
#include <cstdio>
#include <random>
using namespace semisim;
static double Now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
// entries of a test matrix: within-column offsets up to 5, neighbor columns at offset m +- 2
template <typename F> void Entries(int Nx, int m, unsigned seed, F add) {
	std::mt19937 rng(seed); std::uniform_real_distribution<double> U(-1, 1);
	long M = (long)Nx * m;
	for (long i = 0; i < M; i++) {
		for (long d = -5; d <= 5; d++) { long j = i + d; if (j >= 0 && j < M && j / m == i / m) add(i, j, d == 0 ? 0.5 + U(rng) : U(rng)); }
		for (long d : {-m - 2, -m, -m + 2, m - 2, m, m + 2}) {
			long j = i + d;
			if (j >= 0 && j < M && std::labs(j / m - i / m) == 1) add(i, j, U(rng));
		}
	}
}
bool gSerial = false;
template <typename T> void Run(int Nx, int m, int P, bool time) {
	long M = (long)Nx * m;
	std::vector<double> x(M), b(M, 0), b2(M, 0);
	std::mt19937 rng(7); std::uniform_real_distribution<double> U(-1, 1);
	for (auto& v : x) v = U(rng);
	Entries(Nx, m, 3, [&](long i, long j, double v) { b[i] += v * x[j]; b2[i] += v * x[j] * 2; });
	StripSolver<T> S; S.Setup(Nx, m, P); S.threaded = !gSerial;
	BandLU<T> L; L.Resize(M, m + 2, m + 2);
	double ts = 0, tb = 0;
	for (int rep = 0; rep < (time ? 3 : 1); rep++) {
		S.Clear(); L.Clear();
		Entries(Nx, m, 3, [&](long i, long j, double v) { S.Add(i, j, (T)v); L.Add(i, j, (T)v); });
		double t0 = Now(); long bad = S.Factor(); double t1 = Now(); L.Factor(); double t2 = Now();
		ts = t1 - t0; tb = t2 - t1;
		if (bad >= 0) { printf("singular at %ld\n", bad); return; }
	}
	std::vector<T> y(b.begin(), b.end()), y2(b2.begin(), b2.end()), z(b.begin(), b.end());
	std::vector<T*> ptrs{y.data(), y2.data()};
	S.Solve(ptrs); L.Solve(z.data());
	double es = 0, eb = 0, e2 = 0;
	for (long i = 0; i < M; i++) { es = std::max(es, std::fabs(y[i] - x[i])); eb = std::max(eb, std::fabs(z[i] - x[i])); e2 = std::max(e2, std::fabs(y2[i] - 2*x[i])); }
	printf("%s Nx=%d m=%d P=%d (%d strips): error strips %.2e (2nd rhs %.2e), band %.2e", sizeof(T)==8?"double":"float ", Nx, m, P, S.StripCount(), es, e2, eb);
	if (time) printf("; factor strips %.1f ms, band %.1f ms (%.1fx)", ts*1e3, tb*1e3, tb/ts);
	printf("\n");
	if (time && S.StripCount() > 1) {
		auto w = S.StripWidths();
		printf("    per strip (width: ms):");
		for (size_t k = 0; k < w.size(); k++) printf(" %d: %.1f", w[k], S.stripSeconds[k]*1e3);
		printf("; separators %.1f ms\n", S.separatorSeconds*1e3);
	}
}
int main(int argc, char** argv) {
	if (argc > 2) gSerial = true;
	if (argc > 1) { for (int P : {2, 4, 6, 8}) Run<float>(172, 96, P, true); return 0; }
	for (int P : {1, 2, 3, 4, 6}) Run<double>(30, 12, P, false);
	Run<double>(5, 12, 6, false);
	Run<float>(30, 12, 4, false);
	for (int P : {1, 2, 4, 6, 8}) Run<float>(172, 96, P, true);
	for (int P : {1, 2, 4, 6, 8}) Run<double>(172, 96, P, true);
	for (int P : {1, 6}) Run<float>(516, 96, P, true);
}
