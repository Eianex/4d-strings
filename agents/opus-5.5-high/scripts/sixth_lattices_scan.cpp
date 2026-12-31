// First filters of the task sixth-lattices for a list of shifts V: massless chirals, net (3,2), and exact cubic terms (3,2)(3b,1)(1,2) before any hypercharge.
// Usage: scan TABLES < labels (one V per line) > out.   Output for each choice of colour and weak factor with |net Q| = 3:
// at least one cubic term (3,2)(3b,1)(1,2), one line per isolated hypercharge with three net families, k_Y <= KMAX (second argument, default 11/3), an H_u and a cubic up mass.  Colour is always the factor at position 0 (the lists put it there):
//   labels | colour comp, factor | weak comp, factor | Q  ~Q | k_Y, cut | mirror Q, extra u, d, e pairs, L, H_u, neutral | ranks (generic, one Higgs component) up, down, lepton | fractional states, those without hidden non-abelian charge | chirals, anomalous U(1) | Y on the simple roots
// Optional third argument: cap of the hypercharge search (default 50000); fourth argument (free | no): free = print also solutions with free directions, at their shortest point; second number of the k_Y field = cut + 10 x free directions, and the directions themselves after Y; fifth argument: number of positions where colour may sit (default 1); sixth argument (anything): cubic up mass not asked.  Environment MINQB: least number of mirror (3,2).
// Build: g++ -O2 -o scan sixth_lattices_scan.cpp
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <unordered_map>
#include <vector>
#include "sixth_lattices_charge.h"
using namespace std;
typedef vector<int> VI;
struct Right { int a, c; double ph; int k[6], h[3]; };
struct Vec { short d[24]; double n, q; };
struct Fac { string nm; vector<VI> s; };
struct Lab { double v2; vector<Fac> f; vector<vector<vector<Vec>>> t; };
struct Type { int n, ng; vector<double> g, ch; vector<Lab> l; };
struct Ch { short p[24]; int r; };
// t.ch: rows = simple roots in an orthonormal frame (Cholesky factor of the Gram matrix)
static void frame(Type& t) { int n = t.n; t.ch.assign(n * n, 0); for (int i = 0; i < n; i++) for (int j = 0; j <= i; j++) { double x = t.g[i * n + j]; for (int k = 0; k < j; k++) x -= t.ch[i * n + k] * t.ch[j * n + k]; t.ch[i * n + j] = i == j ? sqrt(x) : x / t.ch[j * n + j]; } }
static vector<Right> R; static vector<Type> T; static vector<int> C, off; static vector<pair<VI, int>> W;
static double rn;
static int N;
static const double EPS = 1e-6;
struct Dfs {
  const vector<Vec>* L[24]; double low[25]; short p[24]; vector<pair<vector<short>, double>>* out; int m;
  void go(int i, double n, double q) {
    if (i == m) { if (fabs(n - 2) < EPS) out->push_back({vector<short>(p, p + N), q}); return; }
    for (auto& v : *L[i]) {
      if (n + v.n + low[i + 1] > 2 + EPS) break;
      for (int j = 0; j < off[i + 1] - off[i]; j++) p[off[i] + j] = v.d[j];
      go(i + 1, n + v.n, q + v.q);
    }
  }
};
static vector<Ch> chirals(const VI& V) {
  int m = C.size(); vector<Ch> out; double V2 = -rn;
  for (int i = 0; i < m; i++) V2 += T[C[i]].l[V[i]].v2;
  Dfs D; D.m = m; vector<pair<vector<short>, double>> P; D.out = &P;
  for (int a = 0; a < 6; a++) {
    bool any = false; for (auto& r : R) any |= r.a == a;
    if (!any) continue;
    for (auto& w : W) {
      bool use = false; for (auto& r : R) use |= r.a == a && r.c == w.second;
      if (!use) continue;
      D.low[m] = 0; bool ok = true;
      for (int i = m - 1; i >= 0; i--) { D.L[i] = &T[C[i]].l[V[i]].t[a][w.first[i]]; if (D.L[i]->empty()) { ok = false; break; } D.low[i] = D.low[i + 1] + (*D.L[i])[0].n; if (D.low[i] > 2 + EPS) { ok = false; break; } }
      if (!ok) continue;
      P.clear(); D.go(0, 0, 0);
      for (auto& x : P) for (size_t k = 0; k < R.size(); k++) if (R[k].a == a && R[k].c == w.second) {
        double f = x.second + R[k].ph - a * V2 / 2;
        if (fabs(f - round(f)) < 1e-5) { Ch c; memcpy(c.p, x.first.data(), N * sizeof(short)); c.r = k; out.push_back(c); }
      }
    }
  }
  return out;
}
static int dot(const VI& s, const short* p) { int x = 0; for (size_t i = 0; i < s.size(); i++) x += s[i] * p[i]; if (x % 6) { fprintf(stderr, "charge\n"); exit(1); } return x / 6; }
static string key(const int* x, int n) { string s; for (int i = 0; i < n; i++) { s.push_back((char)(x[i] & 255)); s.push_back((char)((x[i] >> 8) & 255)); } return s; }
// (generic rank, largest rank with one Higgs component) of sum_h v_h C_ijh, random signs: an upper bound of the true rank, exact when no two terms share an entry pattern
static int elim(vector<vector<double>> m) { int r = 0; if (m.empty()) return 0; int nc = m[0].size(); for (int c = 0; c < nc && r < (int)m.size(); c++) { int p = r; for (size_t i = r; i < m.size(); i++) if (fabs(m[i][c]) > fabs(m[p][c])) p = i; if (fabs(m[p][c]) < 1e-7) continue; swap(m[p], m[r]); for (size_t i = r + 1; i < m.size(); i++) { double z = m[i][c] / m[r][c]; for (int k = c; k < nc; k++) m[i][k] -= z * m[r][k]; } r++; } return r; }
static pair<int, int> ranks(const vector<array<int, 3>>& t) {
  if (t.empty()) return {0, 0};
  map<int, int> a, b, h; for (auto& x : t) { a.insert({x[0], (int)a.size()}); b.insert({x[1], (int)b.size()}); h.insert({x[2], (int)h.size()}); }
  mt19937 rng(3); normal_distribution<double> nd; vector<double> v; for (size_t i = 0; i < h.size(); i++) v.push_back(nd(rng)); vector<int> s; for (size_t i = 0; i < t.size(); i++) s.push_back(rng() % 2 ? 1 : -1);
  auto mat = [&](int one) { vector<vector<double>> m(a.size(), vector<double>(b.size(), 0.)); for (size_t i = 0; i < t.size(); i++) { int l = h[t[i][2]]; if (one < 0 || one == l) m[a[t[i][0]]][b[t[i][1]]] += s[i] * (one < 0 ? v[l] : 1.); } return elim(m); };
  int o = 0; for (size_t l = 0; l < h.size(); l++) o = max(o, mat(l)); return {mat(-1), o};
}
int main(int argc, char** argv) {
  ifstream f(argv[1]); int nr, nt; f >> rn >> nr; R.resize(nr);
  for (auto& r : R) { f >> r.a >> r.c >> r.ph; for (int& x : r.k) f >> x; for (int& x : r.h) f >> x; }
  f >> nt; T.resize(nt);
  for (auto& t : T) { int nl; f >> t.n >> nl >> t.ng; t.l.resize(nl); t.g.resize(t.n * t.n); for (double& x : t.g) f >> x; frame(t);
    for (auto& l : t.l) { int nf; f >> l.v2 >> nf; l.f.resize(nf);
      for (auto& x : l.f) { int k; f >> x.nm >> k; x.s.assign(k, VI(t.n)); for (auto& s : x.s) for (int& y : s) f >> y; }
      l.t.assign(6, vector<vector<Vec>>(t.ng));
      for (auto& a : l.t) for (auto& g : a) { int k; f >> k; g.resize(k); for (auto& v : g) { for (int j = 0; j < t.n; j++) f >> v.d[j]; f >> v.n >> v.q; } } } }
  int nc; f >> nc; C.resize(nc); for (int& x : C) f >> x;
  off.assign(1, 0); for (int c : C) off.push_back(off.back() + T[c].n); N = off.back();
  int nw; f >> nw; W.resize(nw); for (auto& w : W) { w.first.resize(nc); for (int& x : w.first) f >> x; f >> w.second; }
  if (!f) { fprintf(stderr, "tables\n"); return 1; }
  VI V(nc); long c_pure = 0, cnt = 0, hit = 0, c_notop = 0, c_top = 0, c_cut = 0, c_sol = 0, c_all = 0, c_free = 0, c_h = 0; double KMAX = argc > 2 ? atof(argv[2]) : 11. / 3; long CAP = argc > 3 ? atol(argv[3]) : 0; bool FREE = argc > 4 && string(argv[4]) != "no"; int NCOL = argc > 5 ? atoi(argv[5]) : 1; bool NOTOP = argc > 6;
  while (true) {
    for (int& x : V) if (!(cin >> x)) { if (getenv("PURE")) fprintf(stderr, "with a whole block and no matter in it %ld\n", c_pure); fprintf(stderr, "shifts %ld\nchoices (colour at 0, weak) with three net Q: %ld, with a cubic term Q T D %ld, search cut %ld\nwith a hypercharge up to KMAX %ld; hypercharges %ld, with free directions %ld, isolated with H_u %ld, and a cubic up mass %ld\n", cnt, c_notop + c_top, c_top, c_cut, c_sol, c_all, c_free, c_h, hit); return 0; }
    cnt++;
    auto ch = chirals(V);
    static const char* PURE = getenv("PURE");                             // environment: positions (e.g. 1234); keep V only if one of these blocks is felt by no field
    if (PURE) { bool ok = false; for (const char* z = PURE; *z && !ok; z++) { int b = *z - '0'; bool free = !T[C[b]].l[V[b]].f.empty(); size_t rk = 0; for (auto& g : T[C[b]].l[V[b]].f) rk += g.s.size(); free = free && T[C[b]].l[V[b]].f.size() == 1 && (int)rk == T[C[b]].n;
        for (size_t x = 0; x < ch.size() && free; x++) for (int y = off[b]; y < off[b + 1]; y++) free = free && !ch[x].p[y]; ok = free; }
      if (!ok) continue; c_pure++; }
    if (cnt % 20000 == 0) { fprintf(stderr, "%ld top %ld sol %ld out %ld cut %ld\n", cnt, c_top, c_sol, hit, c_cut); fflush(stdout); }
    for (int i = 0; i < NCOL && i < nc; i++) for (size_t u = 0; u < T[C[i]].l[V[i]].f.size(); u++) { auto& c = T[C[i]].l[V[i]].f[u]; if (c.nm != "A2") continue;
      vector<int> c0(ch.size()), c1(ch.size());
      for (size_t x = 0; x < ch.size(); x++) { c0[x] = dot(c.s[0], ch[x].p + off[i]); c1[x] = dot(c.s[1], ch[x].p + off[i]); }
      for (int j = 0; j < nc; j++) for (size_t w = 0; w < T[C[j]].l[V[j]].f.size(); w++) { auto& b = T[C[j]].l[V[j]].f[w]; if (b.nm != "A1") continue;
        int q = 0, qb = 0; vector<int> z(ch.size());
        for (size_t x = 0; x < ch.size(); x++) { z[x] = dot(b.s[0], ch[x].p + off[j]); if (z[x] == 1) { q += c0[x] == 1 && c1[x] == 0; qb += c0[x] == 0 && c1[x] == 1; } }
        if (abs(q - qb) != 3) continue;
        bool sw = q < qb; auto& x0 = sw ? c1 : c0; auto& x1 = sw ? c0 : c1; if (sw) swap(q, qb);
        vector<int> Q, U; unordered_map<string, vector<int>> H; int buf[40];
        for (size_t x = 0; x < ch.size(); x++) {
          if (z[x] == 1 && x0[x] == 1 && x1[x] == 0) Q.push_back(x);
          if (z[x] == 0 && x0[x] == -1 && x1[x] == 0) U.push_back(x);
          if (z[x] == -1 && x0[x] == 0 && x1[x] == 0) { for (int y = 0; y < N; y++) buf[y] = ch[x].p[y]; auto& r = R[ch[x].r]; for (int y = 0; y < 6; y++) buf[N + y] = r.k[y]; for (int y = 0; y < 3; y++) buf[N + 6 + y] = r.h[y]; H[key(buf, N + 9)].push_back(x); } }
        int t = 0; vector<array<int, 3>> trip;
        for (int x : Q) for (int y : U) { auto &r = R[ch[x].r], &s = R[ch[y].r];
          for (int k = 0; k < N; k++) buf[k] = -ch[x].p[k] - ch[y].p[k];
          for (int k = 0; k < 6; k++) buf[N + k] = -r.k[k] - s.k[k];
          for (int k = 0; k < 3; k++) buf[N + 6 + k] = 6 - r.h[k] - s.h[k];
          auto g = H.find(key(buf, N + 9)); if (g != H.end()) for (int l : g->second) { t++; trip.push_back({x, y, l}); } }
        if (!t && !NOTOP) { c_notop++; continue; }
        static const int MINQB = getenv("MINQB") ? atoi(getenv("MINQB")) : 0;    // environment: least number of mirror (3,2), before any hypercharge search
        if (qb < MINQB) continue;
        // hypercharges: U(1) space = complement of all unbroken simple roots; vectors in the frame of the simple roots
        int D = N; vector<vector<double>> B;                               // orthonormal: roots first, then the rest
        auto add = [&](vector<double> v) { for (int z = 0; z < 2; z++) for (auto& e : B) { double s = 0; for (int k = 0; k < D; k++) s += e[k] * v[k]; for (int k = 0; k < D; k++) v[k] -= s * e[k]; } double s = 0; for (double y : v) s += y * y; if (s < 1e-9) return false; for (double& y : v) y /= sqrt(s); B.push_back(v); return true; };
        for (int k = 0; k < nc; k++) { auto& ty = T[C[k]]; for (auto& fa : ty.l[V[k]].f) for (auto& s : fa.s) { vector<double> v(D, 0.); for (int x = 0; x < ty.n; x++) for (int y = 0; y < ty.n; y++) v[off[k] + y] += s[x] * ty.ch[x * ty.n + y]; add(v); } }
        size_t nr = B.size(); mt19937 rng(7); normal_distribution<double> nd;
        while ((int)B.size() < D) { vector<double> v(D); for (double& y : v) y = nd(rng); add(v); }
        vector<vector<double>> U1(B.begin() + nr, B.end()); int n = U1.size();
        // p = sum d_i w_i, w = inverse transpose of the roots: solve ch^T x = d
        vector<vector<double>> qv(ch.size(), vector<double>(n));
        auto weight = [&](const short* d) { vector<double> v(D); for (int k = 0; k < nc; k++) { auto& ty = T[C[k]]; int m = ty.n; for (int x = 0; x < m; x++) { double s = d[off[k] + x] / 6.; for (int y = 0; y < x; y++) s -= ty.ch[x * m + y] * v[off[k] + y]; v[off[k] + x] = s / ty.ch[x * m + x]; } } return v; };
        vector<double> tr(n, 0.);
        for (size_t x = 0; x < ch.size(); x++) { auto v = weight(ch[x].p); for (int k = 0; k < n; k++) { double s = 0; for (int y = 0; y < D; y++) s += U1[k][y] * v[y]; qv[x][k] = s; tr[k] += s; } }
        auto neg = [](vector<double> v) { for (double& y : v) y = -y; return v; };
        Charge S(n, KMAX); if (CAP) S.cap = CAP;
        for (size_t x = 0; x < ch.size(); x++) {
          if (z[x] == 1 && x0[x] == 1 && x1[x] == 0) S.put(0, qv[x], 1); if (z[x] == 1 && x0[x] == 0 && x1[x] == 1) S.put(0, neg(qv[x]), -1);
          if (z[x] == 0 && x0[x] == 0 && x1[x] == 1) S.put(1, qv[x], 1); if (z[x] == 0 && x0[x] == 1 && x1[x] == 0) S.put(1, neg(qv[x]), -1);
          if (x0[x] == 0 && x1[x] == 0 && z[x] == 1) S.put(2, qv[x], 1); if (x0[x] == 0 && x1[x] == 0 && z[x] == 0) S.put(3, qv[x], 1); }
        S.run(tr); c_top++; c_cut += S.cut; c_sol += !S.out.empty();
        double an = 0; for (double x : tr) an += x * x;
        for (size_t is = 0; is < S.out.size(); is++) { auto& so = S.out[is]; auto& y = so.first;
          vector<double> Y(D, 0.); double k2 = 0; for (int k = 0; k < n; k++) { k2 += 2 * y[k] * y[k]; for (int e = 0; e < D; e++) Y[e] += y[k] * U1[k][e]; }
          vector<int> h6(ch.size()); for (size_t x = 0; x < ch.size(); x++) { double s = 0; for (int k = 0; k < n; k++) s += y[k] * qv[x][k]; h6[x] = (int)lround(600 * s); }
          int nHu = 0, nQb = 0, up = 0;
          for (size_t x = 0; x < ch.size(); x++) { nHu += !x0[x] && !x1[x] && z[x] == 1 && h6[x] == 300; nQb += z[x] == 1 && x0[x] == 0 && x1[x] == 1 && h6[x] == -100; }
          for (auto& g : trip) { if (h6[g[0]] != 100) continue; if (h6[g[1]] == -400 && h6[g[2]] == 300) up++; }
          c_all++; c_free += so.second > 0; if (so.second && !FREE) continue;
          if (!nHu) continue;
          c_h++; if (!up && !NOTOP) continue;
          hit++;
          vector<array<int, 3>> tu, td, tl; for (auto& g : trip) { if (h6[g[0]] != 100) continue; if (h6[g[1]] == -400 && h6[g[2]] == 300) tu.push_back(g); if (h6[g[1]] == 200 && h6[g[2]] == -300) td.push_back(g); }
          unordered_map<string, vector<int>> Hp; vector<int> Ee, Le; int nu = 0, nd2 = 0, ne = 0, nL = 0, nf = 0, nn = 0, nN = 0;
          for (size_t x = 0; x < ch.size(); x++) {
            bool c1s = !x0[x] && !x1[x];
            nu += !x0[x] && x1[x] == 1 && !z[x] && h6[x] == -400; nd2 += !x0[x] && x1[x] == 1 && !z[x] && h6[x] == 200; nL += c1s && z[x] == 1 && h6[x] == -300;
            if (c1s && !z[x]) { nN += h6[x] == 0; if (h6[x] == 600) ne++, Ee.push_back(x); }
            if (c1s && z[x] == -1 && h6[x] == -300) Le.push_back(x);
            if (c1s && z[x] == 1 && h6[x] == -300) { for (int y2 = 0; y2 < N; y2++) buf[y2] = ch[x].p[y2]; auto& r = R[ch[x].r]; for (int y2 = 0; y2 < 6; y2++) buf[N + y2] = r.k[y2]; for (int y2 = 0; y2 < 3; y2++) buf[N + 6 + y2] = r.h[y2]; Hp[key(buf, N + 9)].push_back(x); }
            // fractional electric charge once colour is confined: 6Q - 4 tri must vanish mod 6 (3 has charge 2/3 mod 1)
            int tri = ((x0[x] + 2 * x1[x]) % 3 + 3) % 3, f6 = 300 * z[x] + h6[x] - 400 * tri; if (((f6 % 600) + 600) % 600) { nf++;
              bool hid = false; for (int k = 0; k < nc && !hid; k++) for (size_t e = 0; e < T[C[k]].l[V[k]].f.size() && !hid; e++) { if ((k == i && e == u) || (k == j && e == w)) continue; for (auto& s : T[C[k]].l[V[k]].f[e].s) hid |= dot(s, ch[x].p + off[k]) != 0; } nn += !hid; } }
          for (int x : Ee) for (int y2 : Le) { auto &r = R[ch[x].r], &s = R[ch[y2].r]; for (int k = 0; k < N; k++) buf[k] = -ch[x].p[k] - ch[y2].p[k]; for (int k = 0; k < 6; k++) buf[N + k] = -r.k[k] - s.k[k]; for (int k = 0; k < 3; k++) buf[N + 6 + k] = 6 - r.h[k] - s.h[k];
            auto g = Hp.find(key(buf, N + 9)); if (g != Hp.end()) for (int l : g->second) tl.push_back({x, y2, l}); }
          auto ru = ranks(tu), rd = ranks(td), rl = ranks(tl);
          for (int x : V) printf("%d ", x);
          printf("| %d %zu | %d %zu | %d %d | %.5f %d | %d %d %d %d %d %d %d | %d %d %d %d %d %d | %d %d | %zu %d |", i, u, j, w, q, qb, k2, S.cut + 10 * so.second, nQb, nu - 3, nd2 - 3, ne - 3, nL, nHu, nN, ru.first, ru.second, rd.first, rd.second, rl.first, rl.second, nf, nn, ch.size(), an > 1e-8);
          // coefficients on the simple roots: Y = sum c_i alpha_i, so p.Y = c.d
          auto show = [&](const vector<double>& v) { for (int k = 0; k < nc; k++) { auto& ty = T[C[k]]; int m = ty.n; vector<double> c2(m); for (int x = m - 1; x >= 0; x--) { double s = v[off[k] + x]; for (int y2 = x + 1; y2 < m; y2++) s -= ty.ch[y2 * m + x] * c2[y2]; c2[x] = s / ty.ch[x * m + x]; } for (double x : c2) printf(" %.9f", x); } };
          show(Y);
          if (FREE && so.second) for (auto& d : S.dir[is]) { vector<double> v(D, 0.); for (int k = 0; k < n; k++) for (int e = 0; e < D; e++) v[e] += d[k] * U1[k][e]; printf(" |"); show(v); }
          printf("\n"); }
      } }
  }
}
