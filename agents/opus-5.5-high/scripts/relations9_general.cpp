// Pointed vacua with any number of fields (task relations-9).  Lists of products of vevs (supports as bit masks) of the charges only, no coefficient.
// State: a basis B of r fields, all in S, in which -T has coordinates >= 0 (D = 0), and more fields E.  S = B + E.
// Asked: no neutral product in S; every heavy pair, class by class, has a product in S; each class-t singlet has none or more products than fields of its charge; felt equations <= |S| - r.
// Input: r n | n vectors | -T | loops: L then masks | nx: mult, number, masks | np: block row col number masks | nb: need weight
// Run: general SECONDS SEED WANT < case        prints solutions (all conditions met on the lists) and the least number of missing masses with everything else met
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <set>
#include <vector>
using namespace std;
typedef unsigned __int128 B128; typedef vector<double> V;
int r, n, nx, np_, nb;
struct P { int b, i, j; vector<B128> m; }; struct F { int k; vector<B128> m; vector<vector<pair<int, int>>> e; vector<vector<double>> co; };
vector<B128> loops; vector<F> fs; vector<P> ps; vector<int> need, wj;
int R[64][64], mc[64]; bool seen[64];
bool aug(int i, int m) { for (int j = 0; j < m; j++) if (R[i][j] && !seen[j]) { seen[j] = 1; if (mc[j] < 0 || aug(mc[j], m)) { mc[j] = i; return true; } } return false; }
B128 rd() { unsigned long long a, b; if (scanf("%llu %llu", &a, &b) != 2) exit(1); return (B128(a) << 64) | b; }
struct O { int bad = 0, loop = 0, over = 0, felt = 0, miss = 0, missJ = 0; };
// a neutral product with real exponents >= 0 on the columns c (phase 1 of the simplex, r + 1 rows); returns its support or 0
B128 circuit(const vector<V>& C, const vector<int>& c) {
  int m = r + 1, k = c.size(); static double A[40][140]; int b[40];
  for (int i = 0; i < m; i++) { for (int j = 0; j < k; j++) A[i][j] = i < r ? C[c[j]][i] : 1; A[i][k] = i < r ? 1e-7 * (i + 1) : 1; b[i] = -1; }
  // artificial variables implicit: cost row = sum of the rows
  double z[140]; for (int j = 0; j <= k; j++) { z[j] = 0; for (int i = 0; i < m; i++) z[j] += A[i][j]; }
  for (int it = 0; it < 400; it++) {
    int e = -1; double q = 1e-7; for (int j = 0; j < k; j++) if (z[j] > q) q = z[j], e = j;
    if (e < 0) break; int l = -1; double t = 1e300; for (int i = 0; i < m; i++) if (A[i][e] > 1e-9 && A[i][k] / A[i][e] < t) t = A[i][k] / A[i][e], l = i;
    if (l < 0) break; double p = A[l][e]; for (int j = 0; j <= k; j++) A[l][j] /= p;
    for (int i = 0; i < m; i++) if (i != l && A[i][e] != 0) { double f = A[i][e]; for (int j = 0; j <= k; j++) A[i][j] -= f * A[l][j]; }
    double f = z[e]; for (int j = 0; j <= k; j++) z[j] -= f * A[l][j]; b[l] = e; }
  if (z[k] > 1e-4) return 0; B128 s = 0; for (int i = 0; i < m; i++) if (b[i] >= 0 && A[i][k] > 1e-4) s |= B128(1) << c[b[i]]; return s; }
int main(int c, char** a) {
  double secs = atof(a[1]); mt19937 g(atoi(a[2])); size_t want = atoi(a[3]);
  if (scanf("%d %d", &r, &n) != 2) return 1;
  normal_distribution<double> nd; vector<V> M0(n + 1, V(r)); for (auto& v : M0) for (auto& x : v) if (scanf("%lf", &x) != 1) return 1;
  int k; if (scanf("%d", &k) != 1) return 1; loops.resize(k); for (auto& m : loops) m = rd();
  if (scanf("%d", &nx) != 1) return 1; fs.resize(nx); for (auto& f : fs) { if (scanf("%d %d", &f.k, &k) != 2) return 1; f.m.resize(k); for (auto& m : f.m) { m = rd(); int z; if (scanf("%d", &z) != 1) return 1; f.e.emplace_back(z); for (auto& p : f.e.back()) if (scanf("%d %d", &p.first, &p.second) != 2) return 1; f.co.emplace_back(); for (int q = 0; q < f.k; q++) f.co.back().push_back(nd(g)); } }
  if (scanf("%d", &np_) != 1) return 1; ps.resize(np_); for (auto& p : ps) { if (scanf("%d %d %d %d", &p.b, &p.i, &p.j, &k) != 4) return 1; p.m.resize(k); for (auto& m : p.m) m = rd(); }
  if (scanf("%d", &nb) != 1) return 1; need.resize(nb); wj.resize(nb); int all = 0; for (int i = 0; i < nb; i++) { if (scanf("%d %d", &need[i], &wj[i]) != 2) return 1; all += need[i]; }
  uniform_real_distribution<double> U(0, 1); auto t0 = chrono::steady_clock::now(); auto el = [&] { return chrono::duration<double>(chrono::steady_clock::now() - t0).count(); };
  vector<V> M; vector<int> basis; vector<char> inb; B128 S = 0; int size = 0; auto bit = [](int k) { return B128(1) << k; };
  auto eval = [&]() { O o; const V& t = M[n]; for (int i = 0; i < r; i++) { double x = t[i]; for (int k = 0; k < n; k++) if (S & bit(k)) x -= 0.3 * M[k][i]; if (x < -1e-7) o.bad++; }   // |v|^2 of at least 0.3 / 48 pi^2 for every field of S
    B128 no = ~S; for (auto m : loops) if (!(m & no)) o.loop++;
    // Rado: equations with free coefficients are solvable iff one random combination of differences of exponents of each has full rank
    static double G[128][128]; int g0 = 0; static int h[4096];
    for (auto& f : fs) { int q = 0; for (size_t i = 0; i < f.m.size(); i++) if (!(f.m[i] & no) && q < 4096) h[q++] = i; if (!q) continue;
      for (int x = 0; x < f.k && g0 < 127; x++, g0++) { for (int i = 0; i < n; i++) G[g0][i] = 0; for (int y = 1; y < q; y++) { double w = f.co[h[y]][x]; for (auto& p : f.e[h[y]]) G[g0][p.first] += w * p.second; for (auto& p : f.e[h[0]]) G[g0][p.first] -= w * p.second; } } }
    int rk = 0; for (int i = 0; i < g0; i++) { int p = -1; double b = 1e-6; for (int j = 0; j < n; j++) if (fabs(G[i][j]) > b) b = fabs(G[i][j]), p = j; if (p < 0) continue; rk++;
      for (int l = i + 1; l < g0; l++) if (G[l][p] != 0) { double w = G[l][p] / G[i][p]; for (int j = 0; j < n; j++) G[l][j] -= w * G[i][j]; G[l][p] = 0; } }
    o.felt = g0; o.over = g0 - rk;
    int p = 0; for (int b = 0; b < nb; b++) { memset(R, 0, sizeof R); int nr = 0, nc = 0;
      for (; p < np_ && ps[p].b == b; p++) { nr = max(nr, ps[p].i + 1); nc = max(nc, ps[p].j + 1); for (auto m : ps[p].m) if (!(m & no)) { R[ps[p].i][ps[p].j] = 1; break; } }
      memset(mc, -1, sizeof mc); int q = 0; for (int i = 0; i < nr && q < need[b]; i++) { memset(seen, 0, sizeof seen); q += aug(i, nc); }
      o.miss += need[b] - q; if (wj[b]) o.missJ += need[b] - q; }
    return o; };
  auto pivot = [&](int j, int k) { double p = M[k][j]; V e = M[k]; for (auto& v : M) { double f = v[j] / p; if (f != 0) { for (int i = 0; i < r; i++) v[i] -= f * e[i]; v[j] = f; } } inb[basis[j]] = 0; inb[k] = 1; basis[j] = k; };
  set<vector<int>> out; vector<int> bestS; int best = 999, bestJ = 999, least = 999; long it = 0, learnt = 0; vector<int> leastS;
  auto list = [&] { vector<int> v; for (int i = 0; i < n; i++) if (S & bit(i)) v.push_back(i); return v; };
  while (el() < secs && out.size() < want) {
    M = M0; inb.assign(n, 0); basis.assign(r, -1); S = 0; vector<int> pm(n); for (int i = 0; i < n; i++) pm[i] = i; shuffle(pm.begin(), pm.end(), g); vector<char> used(r, 0); int kk = 0;
    for (int q : pm) { int j = -1; for (int i = 0; i < r; i++) if (!used[i] && fabs(M[q][i]) > 1e-4 && (j < 0 || fabs(M[q][i]) > fabs(M[q][j]))) j = i; if (j < 0) continue;
      double p = M[q][j]; V e = M[q]; for (auto& v : M) { double f = v[j] / p; for (int i = 0; i < r; i++) v[i] -= f * e[i]; v[j] = f; } used[j] = 1; inb[q] = 1; basis[j] = q; S |= bit(q); if (++kk == r) break; }
    size = r; double lf = 0.4 + 1.2 * U(g), lm = 0.4 + 1.2 * U(g), lo = 0.5 + U(g);
    auto en = [&](const O& o) { return 2.0 * o.bad + lo * min(o.loop, 12) + lf * o.over + lm * o.miss; };
    O o = eval(); double e = en(o); int steps = (int[]){60000, 200000, 600000}[g() % 3];
    for (int s = 0; s < steps; s++, it++) {
      if (s % 128 == 0 && el() > secs) break;
      double T = 1.5 * pow(0.08, double(s) / steps); double w = U(g); int k = g() % n; B128 S0 = S; int z0 = size, j = -1, old = -1;
      if (w < 0.4) { if (inb[k]) continue; S ^= bit(k); size += (S & bit(k)) ? 1 : -1; }
      else { j = g() % r; if (inb[k] || fabs(M[k][j]) < 1e-4) continue; old = basis[j]; bool had = (S & bit(k)) != 0; pivot(j, k); S |= bit(k); if (w < 0.75 || had) { S &= ~bit(old); if (had && w >= 0.75) S |= bit(old); } size = 0; for (B128 x = S; x; x &= x - 1) size++; }
      O o2 = eval(); double e2 = en(o2);
      if (e2 <= e || U(g) < exp((e - e2) / T)) { o = o2; e = e2; } else { S = S0; size = z0; if (j >= 0) { pivot(j, old); } continue; }
      if (!o.loop) { B128 q = circuit(M0, list()); if (q) { loops.push_back(q); learnt++; o.loop++; e = en(o); } }
      if (!o.bad && !o.loop) { int over = o.over;
        if (!over && (o.miss < best || (o.miss == best && o.missJ < bestJ))) best = o.miss, bestJ = o.missJ, bestS = list();
        if (!o.miss && over < least) least = over, leastS = list();
        if (!over && !o.miss) { out.insert(list()); break; } }
    }
  }
  auto show = [](const vector<int>& v) { printf("["); for (size_t i = 0; i < v.size(); i++) printf("%s%d", i ? ", " : "", v[i]); printf("]"); };
  printf("{\"steps\": %ld, \"loops learnt\": %ld, \"heavy pairs\": %d, \"least missing, F solvable\": [%d, %d], \"S\": ", it, learnt, all, best, bestJ); show(bestS);
  printf(", \"least excess of F, all masses\": %d, \"S all masses\": ", least); show(leastS); printf(", \"solutions\": ["); bool f = true; for (auto& v : out) { if (!f) printf(", "); f = false; show(v); } printf("]}\n");
}
