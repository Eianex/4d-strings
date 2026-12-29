// Children of one string by one added left shift d = l / 3 with torsion k = 0, 1, 2: colour and weak kept, net (3,2) = 3, hypercharges with three net families and k_Y <= KMAX (task one-heavy-lowky, step 2).
// Sector (a, b): p in L* + a V' + b d, V' = V + k u (u.d = 1/3), massless p^2 = 2; kept when (p - a V').d is whole and p.V' + right phase - a V'^2 / 2 is whole.  Components in orthonormal coordinates.
// Input: file written by one_heavy_children.py table.   Usage: child TABLE KMAX CAP PART PARTS > out.   Output: l indices | k | k_Y, free directions + 10 cut | chirals | Y | free directions
// Optional sixth argument (m43_shift_signs.py, m46_neg.py): for every component and representative, the representative of -l (-1: leave it out); of d and -d (the same orbifold, k and -k) only one is built.
// Build: g++ -O2 -o child one_heavy_child.cpp
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <vector>
#include "sixth_lattices_charge.h"
using namespace std;
typedef vector<double> VD;
struct R { int a, c; double ph; };
struct Vec { float x[5]; double n, v, d; int f; };                        // f: bits 1: colour (1,0) or (0,1) and weak +1 possible in this component
struct Var { double l2, ld, vd, ur, vu; int id; vector<vector<vector<Vec>>> t; };   // norm of d, V.d, u.d has sign ur (0: no root), V.u ; t[6 b + a][class]
struct Rep { int cls; vector<Var> v; };
static int nc, rk[8], off[9]; static vector<vector<Rep>> C; static double V2, rn; static VD col[2], wk;
static const double EPS = 1e-5;
static bool whole(double x) { return fabs(x - round(x)) < EPS; }
struct Hit { float x[22]; double v, d; };
struct Dfs { const vector<Vec>* L[8]; double low[9]; vector<Hit>* out; int need; Hit h;
  void go(int i, double n, double v, double d) {
    if (i == nc) { if (fabs(n - 2) < EPS) { h.v = v; h.d = d; out->push_back(h); } return; }
    for (auto& z : *L[i]) { if (n + z.n + low[i + 1] > 2 + EPS) break; if (need && !(z.f & 1)) continue; memcpy(h.x + off[i], z.x, rk[i] * sizeof(float)); go(i + 1, n + z.n, v + z.v, d + z.d); } } };
int main(int argc, char** argv) {
  ifstream f(argv[1]); double KMAX = atof(argv[2]); long CAP = atol(argv[3]); long part = atol(argv[4]), parts = atol(argv[5]);
  int nr; f >> rn >> nr; vector<R> r(nr); for (auto& x : r) f >> x.a >> x.c >> x.ph;
  f >> nc >> V2; off[0] = 0; for (int i = 0; i < nc; i++) { f >> rk[i]; off[i + 1] = off[i] + rk[i]; }
  int N = off[nc]; for (VD* p : {&col[0], &col[1], &wk}) { p->resize(N); for (double& x : *p) f >> x; }
  int nroot; f >> nroot; vector<VD> SR(nroot, VD(N)); for (auto& s : SR) for (double& x : s) f >> x;                       // unused roots: simple roots of the parent
  C.resize(nc); vector<int> ng(nc);
  for (int i = 0; i < nc; i++) { int n; f >> n >> ng[i]; C[i].resize(n); for (auto& c : C[i]) { int m; f >> c.cls >> m; c.v.resize(m); for (auto& w : c.v) { f >> w.id >> w.l2 >> w.vd >> w.ur >> w.vu; w.t.assign(18, vector<vector<Vec>>(ng[i])); for (auto& a : w.t) for (auto& g : a) { int k; f >> k; g.resize(k); for (auto& z : g) { for (int x = 0; x < rk[i]; x++) f >> z.x[x]; f >> z.n >> z.v >> z.d >> z.f; } } } } }
  int nw; f >> nw; vector<pair<vector<int>, int>> W(nw); for (auto& w : W) { w.first.resize(nc); for (int& x : w.first) f >> x; f >> w.second; }
  int nl; f >> nl; vector<vector<int>> WL(nl, vector<int>(nc)); for (auto& w : WL) for (int& x : w) f >> x;
  if (!f) { fprintf(stderr, "table\n"); return 1; }
  vector<vector<int>> ng_(nc); if (argc > 6) { ifstream g(argv[6]); for (int i = 0; i < nc; i++) { ng_[i].resize(C[i].size()); for (int& x : ng_[i]) g >> x; } if (!g) { fprintf(stderr, "signs\n"); return 1; } }
  vector<vector<int>> of(6); for (int a = 0; a < 6; a++) { of[a].assign(3, 0); for (auto& x : r) if (x.a == a) of[a][x.c] = 1; }
  long all = 0, done = 0, nou = 0, big = 0, no3 = 0, three = 0, sols = 0, cut = 0; Dfs D; vector<Hit> P; D.out = &P;
  for (auto& wl : WL) {
    vector<vector<int>> I(nc); bool ok = true; for (int i = 0; i < nc; i++) { for (size_t j = 0; j < C[i].size(); j++) if (C[i][j].cls == wl[i] && (argc < 7 || ng_[i][j] >= 0)) I[i].push_back(j); ok &= !I[i].empty(); }
    if (!ok) continue;
    vector<int> it(nc, 0);
    while (true) {
      double l2 = 0, vd = 0; for (int i = 0; i < nc; i++) { auto& v = C[i][I[i][it[i]]].v[0]; l2 += v.l2; vd += v.vd; }
      // l2 = d^2: 3 d^2 even;  6 V.d whole
      bool first = true; if (argc > 6) for (int i = 0; i < nc; i++) { int j = I[i][it[i]], k = ng_[i][j]; if (j != k) { first = j < k; break; } }
      if (first && whole(3 * l2 / 2) && whole(6 * vd) && l2 > 1e-9 && all++ % parts == part) {
        int m = ((int)lround(3 * l2 / 2) % 3 + 3) % 3, var[8] = {0}, iu = -1; bool fine = m == 0;      // d^2 even: m = 0 after the change of one component
        for (int i = 0; i < nc && !fine; i++) for (size_t j = 1; j < C[i][I[i][it[i]]].v.size() && !fine; j++) { double x = l2 - C[i][I[i][it[i]]].v[0].l2 + C[i][I[i][it[i]]].v[j].l2; if (whole(x / 2)) var[i] = j, fine = true; }
        const Var* X[8]; l2 = vd = 0; for (int i = 0; i < nc; i++) { X[i] = &C[i][I[i][it[i]]].v[var[i]]; l2 += X[i]->l2; vd += X[i]->vd; if (iu < 0 && X[i]->ur) iu = i; }
        if (!fine || iu < 0) nou++; else {
        // groups: gauge bosons in the sectors a = 0
        for (int k = 0; k < 3; k++) {
          done++; double vu = X[iu]->vu, W2 = V2 + 2 * k * vu + 2 * k * k - rn;          // V'^2 minus the right part;  u^2 = 2
          auto run = [&](int a, int b, bool gauge, bool need) { P.clear(); D.need = need;
            for (auto& w : W) { if (gauge ? w.second != 0 : !of[a][w.second]) continue;
              D.low[nc] = 0; bool q = true; for (int i = nc - 1; i >= 0; i--) { D.L[i] = &X[i]->t[6 * b + a][w.first[i]]; if (D.L[i]->empty()) { q = false; break; } D.low[i] = D.low[i + 1] + (*D.L[i])[0].n; if (D.low[i] > 2 + EPS) { q = false; break; } }
              if (!q) continue; size_t s = P.size(); D.go(0, 0, 0, 0); size_t e = s;
              for (size_t x = s; x < P.size(); x++) { if (!whole(P[x].d - a * (vd + k / 3.))) continue; double t = P[x].v + k * (a * (vu + 2. * k) + b / 3.) - a * W2 / 2;      // p.V' without the right phase
                if (gauge) { if (whole(t)) P[e++] = P[x]; continue; }
                P[x].v = t; P[x].d = w.second; P[e++] = P[x]; }
              P.resize(e); } };
          auto dot = [&](const VD& s, const Hit& h) { double x = 0; for (int i = 0; i < N; i++) x += s[i] * h.x[i]; return (int)lround(x); };
          vector<Hit> G; bool enl = false; for (int b = 0; b < 3 && !enl; b++) { run(0, b, true, false); for (auto& h : P) { bool in = dot(wk, h) != 0 || dot(col[0], h) != 0 || dot(col[1], h) != 0; if (in) { VD z(N); double n = 0; for (int i = 0; i < N; i++) z[i] = h.x[i]; // a root of colour or weak itself?
                double c0 = dot(col[0], h), c1 = dot(col[1], h), w0 = dot(wk, h); for (int i = 0; i < N; i++) { double y = z[i] - (2 * c0 + c1) / 3 * col[0][i] - (c0 + 2 * c1) / 3 * col[1][i] - w0 / 2 * wk[i]; n += y * y; } if (n > 1e-4) enl = true; } G.push_back(h); } }
          if (enl) { big++; continue; }
          vector<Hit> S; auto chir = [&](bool need) { S.clear(); for (int a = 0; a < 6; a++) for (int b = 0; b < 3; b++) { run(a, b, false, need); for (auto& h : P) for (auto& y : r) if (y.a == a && y.c == (int)lround(h.d) && whole(h.v + y.ph)) S.push_back(h); } };
          chir(true); int q = 0; for (auto& h : S) if (dot(wk, h) == 1) { int c0 = dot(col[0], h), c1 = dot(col[1], h); q += (c0 == 1 && c1 == 0) - (c0 == 0 && c1 == 1); }
          if (abs(q) != 3) { no3++; continue; }
          three++; chir(false);
          vector<VD> B; auto add = [&](VD v) { for (int z = 0; z < 2; z++) for (auto& e : B) { double s = 0; for (int i = 0; i < N; i++) s += e[i] * v[i]; for (int i = 0; i < N; i++) v[i] -= s * e[i]; } double s = 0; for (double y : v) s += y * y; if (s < 1e-6) return; for (double& y : v) y /= sqrt(s); B.push_back(v); };
          for (auto& h : G) { VD v(h.x, h.x + N); add(v); }
          size_t nb = B.size(); mt19937 rng(7); normal_distribution<double> nd; while ((int)B.size() < N) { VD v(N); for (double& y : v) y = nd(rng); add(v); }
          int n = N - nb; Charge Z(n, KMAX); Z.cap = CAP; VD tr(n, 0.);
          for (auto& h : S) { VD y(n, 0.); for (int j = 0; j < n; j++) { for (int i = 0; i < N; i++) y[j] += B[nb + j][i] * h.x[i]; tr[j] += y[j]; }
            VD g = y; for (double& x : g) x = -x; int c0 = dot(col[0], h), c1 = dot(col[1], h), w = dot(wk, h); if (q < 0) swap(c0, c1);
            if (w == 1 && c0 == 1 && !c1) Z.put(0, y, 1); if (w == 1 && !c0 && c1 == 1) Z.put(0, g, -1); if (!w && !c0 && c1 == 1) Z.put(1, y, 1); if (!w && c0 == 1 && !c1) Z.put(1, g, -1);
            if (!c0 && !c1 && w == 1) Z.put(2, y, 1); if (!c0 && !c1 && !w) Z.put(3, y, 1); }
          Z.run(tr); cut += Z.cut;
          for (size_t s = 0; s < Z.out.size(); s++) { sols++; for (int i = 0; i < nc; i++) printf("%d ", X[i]->id); double k2 = 0; for (double x : Z.out[s].first) k2 += 2 * x * x;
            printf("| %d | %.5f %d | %zu %zu |", k, k2, Z.out[s].second + 10 * Z.cut, S.size(), G.size());
            auto show = [&](const VD& y) { for (int i = 0; i < N; i++) { double x = 0; for (int j = 0; j < n; j++) x += y[j] * B[nb + j][i]; printf(" %.7f", x); } };
            show(Z.out[s].first); for (auto& e : Z.dir[s]) { printf(" |"); show(e); } printf("\n"); } }
        if (done % 30000 == 0) { fprintf(stderr, "classes %ld strings %ld enlarged %ld not three %ld three %ld hypercharges %ld cut %ld\n", all, done, big, no3, three, sols, cut); fflush(stdout); } } }
      int i = nc - 1; while (i >= 0 && ++it[i] == (int)I[i].size()) it[i--] = 0;
      if (i < 0) break;
    } }
  fprintf(stderr, "END classes %ld strings %ld (no even form or no root %ld) enlarged %ld net Q not three %ld three %ld hypercharges %ld cut %ld\n", all, done, nou, big, no3, three, sols, cut);
}
