// Three families and hypercharge for every (h, s) of z4r_shift_scan.py  (task z4r-shift, steps 1 and 2)
// scan: exact index of a2cubed_index.py, orbit by orbit of blocks: all p of the exact norm in 10 sectors, sum of the constants times the phases, net number.
// Then for every pair (SU(3), SU(2)) of simple factors of equal level with net 3 quark doublets: all Y inside the U(1)s with exactly three net families and nothing else charged under
// SU(3) x SU(2) x U(1) of the types (3,2), (3b,1), (1,2), (1,1): the search of nosusy_e6_scan.solve, with every branch stopped when k_Y passes kmax times the level
// (the running solution is the shortest vector of its affine space, so k_Y can only grow along a branch).
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdlib>
#include <map>
#include <set>
#include <vector>
using namespace std;
typedef complex<double> cd;
static const double TP = 2 * M_PI;
static const int D = 20;
struct V { double x[D]; };
struct Sp { vector<V> v; vector<double> m; };
struct Sol { V y; int free; double k; };
static double dot(const V &a, const V &b, int d) { double s = 0; for (int i = 0; i < d; i++) s += a.x[i] * b.x[i]; return s; }
static inline long q4(double x, double u) { return (long)floor(x * u + .5 + 1e-7); }

struct Solve {
  const Sp *sp; int d; double kmax; long cap; long count = 0; set<vector<long>> seen; vector<Sol> out;
  struct Cl { double a; vector<double> b; double x; };
  void classes(int k, const V &y, const vector<V> &F, vector<Cl> &cl) {
    map<vector<long>, int> at; cl.clear(); int f = F.size(); vector<long> key(f + 1);
    for (size_t i = 0; i < sp[k].v.size(); i++) {
      Cl c; c.a = dot(sp[k].v[i], y, d); c.b.resize(f); c.x = sp[k].m[i];
      for (int j = 0; j < f; j++) c.b[j] = dot(sp[k].v[i], F[j], d);
      if (k >= 2) { double z = 0; for (int j = 0; j < f && !z; j++) if (fabs(c.b[j]) > 1e-5) z = c.b[j]; if (!z && fabs(c.a) > 1e-5) z = c.a; if (!z) continue;
        if (z < 0) { c.a = -c.a; c.x = -c.x; for (auto &t : c.b) t = -t; } }
      for (int j = 0; j < f; j++) key[j] = q4(c.b[j], 1e4); key[f] = q4(c.a, 1e4);
      auto r = at.emplace(key, (int)cl.size()); if (r.second) cl.push_back(c); else cl[r.first->second].x += c.x; }
    size_t n = 0; for (auto &c : cl) if (fabs(c.x) > 1e-6) { if (&cl[n] != &c) cl[n] = c; n++; } cl.resize(n);
  }
  void rec(const V &y, const vector<V> &F) {
    if (2 * dot(y, y, d) > kmax) return;
    if (++count > cap) return;
    vector<long> key; for (int i = 0; i < d; i++) key.push_back(q4(y.x[i], 1e3));
    for (int i = 0; i < d; i++) for (int j = i; j < d; j++) { double s = 0; for (auto &f : F) s += f.x[i] * f.x[j]; key.push_back(q4(s, 1e3)); }
    if (!seen.insert(key).second) return;
    static const double GO[4][2] = {{1. / 6, 1e9}, {-2. / 3, 1. / 3}, {-.5, 1e9}, {1., 1e9}};
    struct Op { vector<double> b; double a, val; }; vector<Op> best; bool have = false; vector<Cl> cl;
    for (int k = 0; k < 4; k++) {
      classes(k, y, F, cl); bool le = k >= 2; map<long, pair<double, double>> fix; vector<Cl *> mov; // key -> (net, exact value)
      for (auto &c : cl) { double z = 0; for (double t : c.b) z = max(z, fabs(t));
        if (z < 1e-5) { double a = c.a, x = c.x; if (le && a < 0) { a = -a; x = -x; } auto &e = fix[q4(a, 1e3)]; e.first += x; e.second = a; } else mov.push_back(&c); }
      map<long, pair<double, double>> all = fix;
      for (int g = 0; g < 2; g++) if (GO[k][g] < 1e8) { double a = GO[k][g], x = 3; if (le && a < 0) { a = -a; x = -3; } auto &e = all[q4(a, 1e3)]; e.first -= x; e.second = a; }
      double a0 = 0, x0 = 0; for (auto &e : all) if (fabs(e.second.first) > 1e-6) { a0 = e.second.second; x0 = e.second.first; break; }
      if (mov.empty()) { if (x0) return; continue; }
      vector<Op> opt;
      if (x0) { for (auto c : mov) for (int s = 1; s >= (le ? -1 : 1); s -= 2) if (s * c->x * x0 < 0) opt.push_back({c->b, c->a, s * a0}); }
      else { Cl &m = *mov[0]; for (size_t i = 1; i < mov.size(); i++) for (int s = 1; s >= (le ? -1 : 1); s -= 2) { Op o{m.b, m.a - s * mov[i]->a, 0}; for (size_t j = 0; j < o.b.size(); j++) o.b[j] -= s * mov[i]->b[j]; opt.push_back(o); }
        for (auto &e : all) for (int s = 1; s >= (le ? -1 : 1); s -= 2) opt.push_back({m.b, m.a, s * e.second.second});
        if (le) opt.push_back({m.b, m.a, 0}); }
      if (!have || opt.size() < best.size()) { best = opt; have = true; }
      if (k == 2 || best.empty()) break;
    }
    if (!have) { out.push_back({y, (int)F.size(), 2 * dot(y, y, d)}); return; }
    int f = F.size();
    for (auto &o : best) {
      double g = 0; for (double t : o.b) g += t * t; if (g < 1e-12) continue;
      V y2 = y; for (int j = 0; j < f; j++) for (int i = 0; i < d; i++) y2.x[i] += (o.val - o.a) / g * o.b[j] * F[j].x[i];
      // orthonormal complement of b inside the span of F: Householder reflection that sends b to the axis p
      double nb = sqrt(g); int p = 0; for (int j = 1; j < f; j++) if (fabs(o.b[j]) > fabs(o.b[p])) p = j;
      vector<double> u(o.b); u[p] += (o.b[p] > 0 ? nb : -nb); double uu = 0; for (double t : u) uu += t * t;
      vector<V> G; for (int r = 0; r < f; r++) if (r != p) { V w{}; for (int j = 0; j < f; j++) { double c = (r == j) - 2 * u[r] * u[j] / uu; for (int i = 0; i < d; i++) w.x[i] += c * F[j].x[i]; } G.push_back(w); }
      rec(y2, G);
      if (count > cap) return;
    }
  }
};

struct State { int e[8], sk; double n[3]; };
extern "C" {
// start[o][opt][sec] -> range of items (sorted by norm); u: charges of the item under the U(1)s of its option (nu[opt] of them, stride mu)
// tab: [key][kappa][sector][k: 9][30] complex: 27 constants of the full class (3 for eps = 1), at 27..29 those of the fixed vectors
// res per solution: string, kappa, SU(3) factor, SU(2) factor, free directions, net fields; resy: k_Y, then Y in the U(1) coordinates (D numbers).  stat: models with a pair of net 3 of equal level; cut searches
long scan(int no, const int *nopt, const long *start, const double *nrm, const int *glue, const int *cls, const int *fixd, const double *phw, const double *phs, const double *phn,
          const int8_t *l3, const int8_t *l2, int m3, int m2, const int *n3, const int *n2, long nc, const int *combo, const int *key, const double *tab, const double *target, const int *extra,
          const double *u, const int *nu, int mu, const int *lev3, const int *lev2, double kmax, long scap, long cap, int *res, double *resy, long *stat, int only, const double *qn, const int *name, int same) {
  set<vector<long>> known;
  vector<long> base(no + 1, 0); for (int o = 0; o < no; o++) base[o + 1] = base[o] + nopt[o];
  long hits = 0; const int K = 3;
  for (long c = 0; c < nc; c++) {
    const int *j = combo + c * no; long op[8]; int t3 = 0, t2 = 0, tu = 0, o3[8], o2[8], ou[8];
    for (int o = 0; o < no; o++) { op[o] = base[o] + j[o]; o3[o] = t3; o2[o] = t2; ou[o] = tu; t3 += n3[op[o]]; t2 += n2[op[o]]; tu += nu[op[o]]; }
    if (!t3 || !t2 || !tu) continue;
    if (tu > D) { stat[2]++; continue; }
    vector<double> Q(K * t3 * t2, 0.); vector<State> st;
    for (int sec = 0; sec < 10; sec++) {
      int eps = sec & 1;
      for (int osc = 0; osc < (eps ? 2 : 1); osc++) {
        double want = target[2 * eps + osc], mult = eps ? (osc ? extra[0] : 1) : (sec == 0 ? .5 : 1.);
        if (want < 1e-6) continue;
        long lo[8], hi[8], it[8]; double rest[9], low[9]; int g[9], cl[9], fx[9]; double a[9], b[9], d[9];
        for (int o = 0; o < no; o++) { lo[o] = start[op[o] * 10 + sec]; hi[o] = start[op[o] * 10 + sec + 1]; if (lo[o] == hi[o]) goto next; }
        low[no] = 0; for (int o = no - 1; o >= 0; o--) low[o] = low[o + 1] + nrm[lo[o]];
        { int o = 0; it[0] = lo[0]; rest[0] = want; g[0] = 0; cl[0] = 0; fx[0] = 1; a[0] = b[0] = d[0] = 0;
          while (o >= 0) {
            if (it[o] >= hi[o] || nrm[it[o]] > rest[o] - low[o + 1] + 1e-6) { o--; if (o >= 0) it[o]++; continue; }
            long i = it[o]; double r = rest[o] - nrm[i];
            if (o == no - 1 && r > 1e-6) { it[o] = lower_bound(nrm + i, nrm + hi[o], rest[o] - 1e-6) - nrm; if (it[o] == i) it[o]++; continue; }  // jump to the exact norm
            int gg = 0, x = g[o], y = glue[i], p = 1; for (int k = 0; k < 3; k++) { gg += ((x % 3 + y % 3) % 3) * p; x /= 3; y /= 3; p *= 3; }
            int cc = 0; x = cl[o]; y = cls[i]; p = 1; for (int k = 0; k < 3; k++) { cc += ((x % 3 + y % 3) % 3) * p; x /= 3; y /= 3; p *= 3; }
            int f = fx[o] && fixd[i]; double A = a[o] + phw[i], B = b[o] + phs[i], N0 = d[o] + phn[i];
            if (o < no - 1) { o++; it[o] = lo[o]; rest[o] = r; g[o] = gg; cl[o] = cc; fx[o] = f; a[o] = A; b[o] = B; d[o] = N0; continue; }
            it[o]++;
            if (gg) continue;
            cd W = polar(1., TP * A), S = polar(1., TP * B), N = polar(1., TP * N0), ph[9];
            { cd wk = 1; for (int kw = 0; kw < 3; kw++) { cd z = wk; for (int ks = 0; ks < 3; ks++) { ph[3 * kw + ks] = z; z *= S; } wk *= W; } }
            State t; t.sk = (sec < 4 ? sec : 4 + eps) + 6 * osc; bool any = false; for (int q = 0; q < no; q++) t.e[q] = q == no - 1 ? i : it[q];
            for (int kp = 0; kp < K; kp++) {
              const double *T = tab + 2L * 30 * 9 * (sec + 10L * (kp + (long)K * key[c])); cd s = 0;
              for (int k = 0; k < 9; k++) { const double *w = T + 60 * k; int q = eps ? cc % 3 : cc; s += cd(w[2 * q], w[2 * q + 1]) * ph[k]; if (!eps && f) { q = 27 + cc % 3; s += cd(w[2 * q], w[2 * q + 1]) * ph[k] * N; } }
              double n = s.real() * mult / (eps ? 9 : 18); t.n[kp] = fabs(n) < 1e-7 ? 0 : n; any |= t.n[kp] != 0; }
            if (!any) continue;
            st.push_back(t);
            for (int x3 = 0, q = 0; q < no; q++) for (int k = 0; k < n3[op[q]]; k++, x3++) { int z = l3[(long)t.e[q] * m3 + k]; if (z != 1 && z != -1) continue;
              for (int x2 = 0, q2 = 0; q2 < no; q2++) for (int k2 = 0; k2 < n2[op[q2]]; k2++, x2++) if (l2[(long)t.e[q2] * m2 + k2] == 1) for (int kp = 0; kp < K; kp++) Q[(kp * t3 + x3) * t2 + x2] += t.n[kp] * z; }
          } }
        next:;
      }
    }
    for (int kp = 0; kp < K; kp++) {
      if (only >= 0 && kp != only) continue;
      bool found = false; vector<V> us; V tr{}; double net = 0;
      for (int q3 = 0, x3 = 0; q3 < no; q3++) for (int k3 = 0; k3 < n3[op[q3]]; k3++, x3++) for (int q2 = 0, x2 = 0; q2 < no; q2++) for (int k2 = 0; k2 < n2[op[q2]]; k2++, x2++) {
        double z = Q[(kp * t3 + x3) * t2 + x2]; int L = lev3[op[q3] * m3 + k3];
        if (fabs(fabs(z) - 3) > 1e-4 || L != lev2[op[q2] * m2 + k2]) continue;
        if (!found) { found = true; stat[0]++; us.resize(st.size());
          if (same) { // one string for each signature: gauge algebra of every orbit, net fields by sector and by the length of the charge in every orbit
            double f[4] = {0, 0, 0, 0}; for (auto &s : st) if (s.n[kp] != 0) { double H = .37 * s.sk; for (int q = 0; q < no; q++) H += (1 + .6180339887 * q) * qn[s.e[q]]; for (int z = 0; z < 4; z++) f[z] += fabs(s.n[kp]) * sin((3.1 + 2.7 * z) * H + z); }
            vector<long> id; for (int q = 0; q < no; q++) id.push_back(name[op[q]]); for (double z : f) id.push_back(q4(z, 1e4)); if (!known.insert(id).second) goto done; stat[3]++; }
          for (size_t i = 0; i < st.size(); i++) { V v{}; for (int q = 0; q < no; q++) for (int k = 0; k < nu[op[q]]; k++) v.x[ou[q] + k] = u[(long)st[i].e[q] * mu + k]; us[i] = v; net += fabs(st[i].n[kp]); for (int k = 0; k < tu; k++) tr.x[k] += st[i].n[kp] * v.x[k]; } }
        // Q has the label z > 0 ? (0,1) : (1,0); T the opposite one
        int sg = z > 0 ? 1 : -1; Sp sp[4]; map<vector<long>, int> at[4]; static double rn[3][D]; static bool init = false;
        if (!init) { init = true; uint32_t s = 12345; for (auto &r : rn) for (double &x : r) { s = s * 1664525u + 1013904223u; x = (s >> 8) / 16777216. * 2 - 1; } }
        for (size_t i = 0; i < st.size(); i++) { double n = st[i].n[kp]; if (n == 0) continue; int a = l3[(long)st[i].e[q3] * m3 + k3] * sg, b = l2[(long)st[i].e[q2] * m2 + k2]; int k; bool flip = false;
          if ((a == 1 || a == -1) && b == 1) { k = 0; flip = a == -1; } else if ((a == 1 || a == -1) && b == 0) { k = 1; flip = a == 1; } else if (a == 0 && b == 1) k = 2; else if (a == 0 && b == 0) k = 3; else continue;
          V v = us[i]; if (k >= 2) { double w = 0; for (int x = 0; x < tu; x++) w += rn[2][x] * v.x[x]; if (fabs(w) < 1e-6) continue; flip = w < 0; }
          if (flip) { n = -n; for (int x = 0; x < tu; x++) v.x[x] = -v.x[x]; }
          double w0 = 0, w1 = 0; for (int x = 0; x < tu; x++) { w0 += rn[0][x] * v.x[x]; w1 += rn[1][x] * v.x[x]; }
          auto r = at[k].emplace(vector<long>{q4(w0, 1e5), q4(w1, 1e5)}, (int)sp[k].v.size()); if (r.second) { sp[k].v.push_back(v); sp[k].m.push_back(n); } else sp[k].m[r.first->second] += n; }
        for (auto &s : sp) { size_t m = 0; for (size_t i = 0; i < s.v.size(); i++) if (fabs(s.m[i]) > 1e-5) { s.v[m] = s.v[i]; s.m[m++] = s.m[i]; } s.v.resize(m); s.m.resize(m); }
        Solve so; so.sp = sp; so.d = tu; so.kmax = kmax * L; so.cap = scap;
        vector<V> F; double nt = sqrt(dot(tr, tr, tu)); int p = -1; V w = tr;
        if (nt > 1e-5) { p = 0; for (int x = 1; x < tu; x++) if (fabs(tr.x[x]) > fabs(tr.x[p])) p = x; w.x[p] += tr.x[p] > 0 ? nt : -nt; }
        double ww = dot(w, w, tu); for (int r = 0; r < tu; r++) if (r != p) { V f{}; for (int x = 0; x < tu; x++) f.x[x] = (r == x) - (p < 0 ? 0 : 2 * w.x[r] * w.x[x] / ww); F.push_back(f); }
        so.rec(V{}, F); if (so.count > so.cap) stat[1]++;
        for (auto &s : so.out) { if (hits < cap) { int *R = res + 6 * hits; R[0] = c; R[1] = kp; R[2] = x3; R[3] = x2; R[4] = s.free; R[5] = lround(net); resy[(D + 1) * hits] = s.k; for (int x = 0; x < D; x++) resy[(D + 1) * hits + 1 + x] = s.y.x[x]; } hits++; }
      }
      done:;
    }
  }
  return hits;
}
}
