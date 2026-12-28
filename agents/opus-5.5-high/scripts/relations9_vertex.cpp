// Vertices of the pointed vacua (task relations-9): S = independent charges, at most one per U(1).  Integers of the charges only, no coefficient.
// State: a basis of r fields and which of them are on (S).  A vector has a product of S iff its coordinates are integers >= 0, and 0 on the fields that are off.
//   D = 0: coordinates of -T positive on S (every field of S is on) and 0 off.   F: no class-t singlet with a product of two or more vevs ("felt" = 0: with independent charges each product is alone).
//   masses: rank of the pairs class by class.
// Annealing over swaps and switches.  Output, per number u of U(1)s left: least number of missing masses with D = 0 and felt = 0; and least felt with every mass (u = 0 .. 3).
// Input (text): r n nx np nb | n vectors | -T/12 (as integers -T) | nx vectors (-c_X) with multiplicity first | np lines: block row col vector(h) | nb lines: need weightJ
// Run: vertex SECONDS SEED < case
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <vector>
using namespace std;
typedef vector<double> V;
int r, n, nx, np_, nb, N;
vector<V> M;                 // coordinates of every vector: fields 0..n-1, T, X.., pairs..
vector<int> mult, pb, pr, pc, need, wj, degree1;
vector<int> basis; vector<char> on, inb;
const double E = 1e-6;
bool in(const V& v, bool integral) {
  for (int i = 0; i < r; i++) {
    if (on[i]) { if (v[i] < -E) return false; if (integral && fabs(v[i] - round(v[i])) > 1e-5) return false; }
    else if (fabs(v[i]) > E) return false;
  }
  return true;
}
double total(const V& v) { double s = 0; for (int i = 0; i < r; i++) s += v[i]; return s; }
struct Out { int felt, miss, missJ, bad; };
int R[64][64], mr[64], mc[64]; bool seen[64];
bool aug(int i, int m) { for (int j = 0; j < m; j++) if (R[i][j] && !seen[j]) { seen[j] = 1; if (mc[j] < 0 || aug(mc[j], m)) { mc[j] = i; return true; } } return false; }
Out eval() {
  Out o{0, 0, 0, 0};
  const V& t = M[n];
  for (int i = 0; i < r; i++) if (on[i] ? t[i] < E : fabs(t[i]) > E) o.bad++;
  for (int x = 0; x < nx; x++) { const V& v = M[n + 1 + x]; if (in(v, true) && total(v) > 1.5) o.felt += mult[x]; }
  int p = 0;
  for (int b = 0; b < nb; b++) {
    memset(R, 0, sizeof R); int nr = 0, nc = 0;
    for (; p < np_ && pb[p] == b; p++) { nr = max(nr, pr[p] + 1); nc = max(nc, pc[p] + 1); R[pr[p]][pc[p]] = in(M[n + 1 + nx + p], true); }
    memset(mc, -1, sizeof mc); int k = 0;
    for (int i = 0; i < nr && k < need[b]; i++) { memset(seen, 0, sizeof seen); k += aug(i, nc); }
    int m = max(0, need[b] - k); o.miss += m; if (wj[b]) o.missJ += m;
  }
  return o;
}
bool pivot(int j, int k) {  // field k enters in place j
  double p = M[k][j]; if (fabs(p) < 1e-4) return false;
  V e = M[k];
  for (auto& v : M) { double f = v[j] / p; if (f != 0) { for (int i = 0; i < r; i++) v[i] -= f * e[i]; v[j] = f; } }
  inb[basis[j]] = 0; inb[k] = 1; basis[j] = k; return true;
}
int main(int c, char** a) {
  double secs = atof(a[1]); mt19937 g(atoi(a[2]));
  if (scanf("%d %d %d %d %d", &r, &n, &nx, &np_, &nb) != 5) return 1;
  N = n + 1 + nx + np_; vector<V> M0(N, V(r)); mult.resize(nx); pb.resize(np_); pr.resize(np_); pc.resize(np_); need.resize(nb); wj.resize(nb);
  auto rd = [&](V& v) { for (auto& x : v) if (scanf("%lf", &x) != 1) exit(1); };
  for (int i = 0; i < n; i++) rd(M0[i]);
  rd(M0[n]);
  for (int i = 0; i < nx; i++) { if (scanf("%d", &mult[i]) != 1) return 1; rd(M0[n + 1 + i]); }
  for (int i = 0; i < np_; i++) { if (scanf("%d %d %d", &pb[i], &pr[i], &pc[i]) != 3) return 1; rd(M0[n + 1 + nx + i]); }
  int all = 0; for (int i = 0; i < nb; i++) { if (scanf("%d %d", &need[i], &wj[i]) != 2) return 1; all += need[i]; }
  uniform_real_distribution<double> U(0, 1);
  auto t0 = chrono::steady_clock::now();
  auto el = [&] { return chrono::duration<double>(chrono::steady_clock::now() - t0).count(); };
  struct Best { int v = 999, w = 999; vector<int> S; }; Best A[16], AJ[16], B[16]; long it = 0, good = 0;
  while (el() < secs) {
    // start: random basis by elimination on unit vectors
    M = M0; inb.assign(n, 0); on.assign(r, 1); basis.assign(r, -1);
    vector<int> pm(n); for (int i = 0; i < n; i++) pm[i] = i; shuffle(pm.begin(), pm.end(), g);
    int k = 0; vector<char> used(r, 0);
    for (int q : pm) { int j = -1; for (int i = 0; i < r; i++) if (!used[i] && fabs(M[q][i]) > 1e-4 && (j < 0 || fabs(M[q][i]) > fabs(M[q][j]))) j = i;
      if (j < 0) continue; double p = M[q][j]; V e = M[q]; for (auto& v : M) { double f = v[j] / p; for (int i = 0; i < r; i++) v[i] -= f * e[i]; v[j] = f; } used[j] = 1; inb[q] = 1; basis[j] = q; if (++k == r) break; }
    if (k < r) { printf("{\"error\": \"rank\"}\n"); return 0; }
    double lf = 0.3 + 1.5 * U(g), lm = 0.3 + 1.2 * U(g), lu = 0.2 + U(g);
    auto en = [&](const Out& o) { int u = 0; for (int i = 0; i < r; i++) u += !on[i]; return 2.0 * o.bad + lf * o.felt + lm * o.miss + lu * u; };
    Out o = eval(); double e = en(o); int steps = 40000;
    for (int s = 0; s < steps; s++, it++) {
      if (s % 256 == 0 && el() > secs) break;
      double T = 1.5 * pow(0.08, double(s) / steps);
      if (U(g) < 0.12) { int j = g() % r; on[j] ^= 1; Out o2 = eval(); double e2 = en(o2); if (e2 <= e || U(g) < exp((e - e2) / T)) o = o2, e = e2; else { on[j] ^= 1; continue; } }
      else { int k2 = g() % n, j = g() % r; if (inb[k2] || fabs(M[k2][j]) < 1e-4) continue; int old = basis[j];
        pivot(j, k2); Out o2 = eval(); double e2 = en(o2); if (e2 <= e || U(g) < exp((e - e2) / T)) o = o2, e = e2; else { pivot(j, old); continue; } }
      if (!o.bad) { int u = 0; for (int i = 0; i < r; i++) u += !on[i]; if (u > 15) continue;
        auto keep = [&](Best& b, int v, int w) { if (v < b.v || (v == b.v && w < b.w)) { b.v = v; b.w = w; b.S.clear(); for (int i = 0; i < r; i++) if (on[i]) b.S.push_back(basis[i]); } };
        if (!o.felt) good++, keep(A[u], o.miss, o.missJ), keep(AJ[u], o.missJ, o.miss);
        if (!o.miss) keep(B[u], o.felt, 0); }
    }
  }
  auto pr_ = [&](const char* s, Best* b, bool last) { printf("\"%s\": [", s); bool f = true; for (int u = 0; u < 16; u++) if (b[u].v < 999) { printf("%s{\"u\": %d, \"v\": %d, \"w\": %d, \"S\": [", f ? "" : ", ", u, b[u].v, b[u].w); f = false; for (size_t i = 0; i < b[u].S.size(); i++) printf("%s%d", i ? ", " : "", b[u].S[i]); printf("]}"); } printf("]%s", last ? "" : ", "); };
  printf("{\"steps\": %ld, \"hits\": %ld, \"heavy pairs\": %d, ", it, good, all); pr_("F flat, least missing (all, J)", A, false); pr_("F flat, least missing (J, all)", AJ, false); pr_("all masses, least felt", B, true); printf("}\n");
}
