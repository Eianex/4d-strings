// Every hypercharge with exactly three families and k_Y <= cap, by an exhaustive tree (task order6-hyper).  Same question as wminus_hyper_all.All, with three changes:
// the least |Y|^2 allowed by the equations taken so far must stay below the cap; the field with fewest choices goes first; signs are used (a surplus field takes a family charge, a deficit field must cancel).
// Input, one block per model:  id dim nforms nstart ;  forms: kind(0 Q,1 antitriplet,2 doublet,3 singlet) number c[dim] ;  starts: neq then rows c[dim] const ;  gram: dim*dim doubles.
// Output: id nodes complete(1/0) nsol ; per solution: neq rows (mod the prime, reduced).
// Build: g++ -O2 -o tree order6hyper_tree.cpp      Run: tree CAP STEPS < in > out
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstring>
#include <vector>
#include <unordered_set>
#include <algorithm>
#include <string>
using namespace std;
typedef long long ll; typedef unsigned long long ull;
const ll P = 2147483629LL;
const int M = 14;
static ll mul(ll a, ll b) { return a * b % P; }
static ll inv(ll x) { ll r = 1, e = P - 2; x %= P; if (x < 0) x += P; while (e) { if (e & 1) r = mul(r, x); x = mul(x, x); e >>= 1; } return r; }
struct Form { int kind; int n; ll c[M + 1]; };
int D; double cap; ll steps, nodes; bool cut;
double G[M][M], GI[M][M];
unordered_set<string> seen;
vector<vector<vector<ll>>> sols;
struct Eq { ll c[M + 1]; double r[M + 1]; };
static bool lessf(const Form &a, const Form &b) { if (a.kind != b.kind) return a.kind < b.kind; return memcmp(a.c, b.c, sizeof(ll) * (D + 1)) < 0; }
static bool same(const Form &a, const Form &b) { return a.kind == b.kind && !memcmp(a.c, b.c, sizeof(ll) * (D + 1)); }
static bool freef(const Form &f) { for (int i = 0; i < D; i++) if (f.c[i]) return true; return false; }
static void norm(Form &f) { if (f.kind < 2) return; for (int i = 0; i <= D; i++) if (f.c[i]) { if (f.c[i] > P / 2) { for (int j = 0; j <= D; j++) f.c[j] = f.c[j] ? P - f.c[j] : 0; f.n = -f.n; } return; } }
static void merge(vector<Form> &v) {
  for (auto &f : v) norm(f);
  sort(v.begin(), v.end(), lessf);
  size_t k = 0;
  for (size_t i = 0; i < v.size();) { size_t j = i + 1; int n = v[i].n; while (j < v.size() && same(v[i], v[j])) n += v[j++].n; Form f = v[i]; f.n = n; bool z = f.kind >= 2 && !freef(f) && !f.c[D]; if (n && !z) v[k++] = f; i = j; }
  v.resize(k);
}
static ll val(ll x) { return x > P / 2 ? x - P : x; }
static int want(int k, ll v) { if (k == 0) return v == 1 ? 3 : 0; if (k == 1) return v == -4 || v == 2 ? 3 : 0; if (k == 2) return v == 3 ? -3 : v == -3 ? 3 : 0; return v == 6 ? 3 : v == -6 ? -3 : 0; }
static bool ok(const vector<Form> &v) {
  bool fr[4] = {0, 0, 0, 0}; int have[4] = {0, 0, 0, 0};
  for (auto &f : v) if (freef(f)) fr[f.kind] = true;
  for (auto &f : v) if (!freef(f)) { ll x = val(f.c[D]); int w = want(f.kind, x); if (w == f.n) have[f.kind]++; else if (!fr[f.kind]) return false; }
  int need[4] = {1, 2, 1, 1};
  for (int k = 0; k < 4; k++) if (!fr[k] && have[k] != need[k]) return false;
  return true;
}
static double rat(ll x) {              // small fraction equal to x mod P, as a double
  x %= P; if (x < 0) x += P; if (!x) return 0;
  ll a = P, b = x, u = 0, v = 1; while (b * b * 2 > P) { ll q = a / b, t = a - q * b; a = b; b = t; t = u - q * v; u = v; v = t; }
  return (double)b / (double)v;
}
// reduced equations (row echelon); returns least |Y|^2 or -1 if contradictory
static double least(const vector<vector<ll>> &E) {
  int m = E.size(); if (!m) return 0;
  double A[M][M + 1]; double R[M][M + 1];
  for (int i = 0; i < m; i++) for (int j = 0; j <= D; j++) R[i][j] = rat(E[i][j]);
  // minimise c G c with R c = -r : |Y|^2 = r (R G^-1 R^T)^-1 r
  double RG[M][M]; for (int i = 0; i < m; i++) for (int j = 0; j < D; j++) { double s = 0; for (int l = 0; l < D; l++) s += R[i][l] * GI[l][j]; RG[i][j] = s; }
  for (int i = 0; i < m; i++) { for (int j = 0; j < m; j++) { double s = 0; for (int l = 0; l < D; l++) s += RG[i][l] * R[j][l]; A[i][j] = s; } A[i][m] = R[i][D]; }
  double r0[M]; for (int i = 0; i < m; i++) r0[i] = R[i][D];
  for (int i = 0; i < m; i++) { int p = i; for (int k = i; k < m; k++) if (fabs(A[k][i]) > fabs(A[p][i])) p = k; if (p != i) for (int j = 0; j <= m; j++) swap(A[p][j], A[i][j]);
    for (int k = i + 1; k < m; k++) { double f = A[k][i] / A[i][i]; for (int j = i; j <= m; j++) A[k][j] -= f * A[i][j]; } }
  double x[M]; for (int i = m - 1; i >= 0; i--) { double s = A[i][m]; for (int j = i + 1; j < m; j++) s -= A[i][j] * x[j]; x[i] = s / A[i][i]; }
  double q = 0; for (int i = 0; i < m; i++) q += r0[i] * x[i];
  return q;
}
static bool add(vector<vector<ll>> &E, vector<ll> e) {   // 1 new, 0 nothing new; contradiction -> cut by caller through flag
  for (auto &r : E) { int j = 0; while (!r[j]) j++; if (e[j]) { ll f = e[j]; for (int i = 0; i <= D; i++) e[i] = ((e[i] - mul(f, r[i])) % P + P) % P; } }
  int j = 0; while (j <= D && !e[j]) j++;
  if (j >= D) return false;
  ll iv = inv(e[j]); for (int i = 0; i <= D; i++) e[i] = mul(e[i], iv);
  for (auto &r : E) if (r[j]) { ll f = r[j]; for (int i = 0; i <= D; i++) r[i] = ((r[i] - mul(f, e[i])) % P + P) % P; }
  E.push_back(e); sort(E.begin(), E.end(), [](const vector<ll> &a, const vector<ll> &b) { int i = 0; while (!a[i]) i++; int k = 0; while (!b[k]) k++; return i < k; });
  return true;
}
static void sub(vector<Form> &v, const vector<vector<ll>> &E) {
  for (auto &f : v) for (auto &r : E) { int j = 0; while (!r[j]) j++; if (f.c[j]) { ll x = f.c[j]; for (int i = 0; i <= D; i++) f.c[i] = ((f.c[i] - mul(x, r[i])) % P + P) % P; } }
  merge(v);
}
static void run(const vector<Form> &v, const vector<vector<ll>> &E) {
  if (cut) return;
  string key; for (auto &r : E) key.append((const char *)r.data(), sizeof(ll) * (D + 1));
  if (!seen.insert(key).second) return;
  if (++nodes > steps) { cut = true; return; }
  if (least(E) > cap) return;
  if (!ok(v)) return;
  // the field with fewest choices
  vector<vector<ll>> best; bool any = false;
  for (size_t a = 0; a < v.size(); a++) {
    const Form &f = v[a]; if (!freef(f)) continue;
    vector<vector<ll>> o; auto put = [&](const ll *c, int s, ll con) { vector<ll> e(D + 1); bool z = true; for (int i = 0; i < D; i++) { e[i] = ((f.c[i] - (c ? s * c[i] : 0)) % P + P) % P; if (e[i]) z = false; } e[D] = ((f.c[D] - (c ? s * c[D] : 0) - con) % P + P) % P; if (!z) o.push_back(e); };
    if (f.kind == 0) { if (f.n > 0) put(0, 1, 1); }
    else if (f.kind == 1) { if (f.n > 0) { put(0, 1, -4); put(0, 1, 2); } }
    else if (f.kind == 2) { put(0, 1, 0); put(0, 1, f.n > 0 ? -3 : 3); }
    else { put(0, 1, 0); put(0, 1, f.n > 0 ? 6 : -6); }
    for (size_t b = 0; b < v.size(); b++) if (b != a && v[b].kind == f.kind) { if ((v[b].n > 0) != (f.n > 0)) put(v[b].c, 1, 0); else if (f.kind >= 2) put(v[b].c, -1, 0); if (any && o.size() >= best.size()) break; }
    if (!any || o.size() < best.size()) { best = o; any = true; }
  }
  if (!any) { sols.push_back(E); return; }
  sort(best.begin(), best.end()); best.erase(unique(best.begin(), best.end()), best.end());
  for (auto &e : best) { auto E2 = E; if (!add(E2, e)) continue; auto v2 = v; sub(v2, E2); run(v2, E2); if (cut) return; }
}
int main(int argc, char **argv) {
  cap = atof(argv[1]) / 2 + 1e-7; steps = atoll(argv[2]);
  int id, nf, ns;
  while (scanf("%d %d %d %d", &id, &D, &nf, &ns) == 4) {
    vector<Form> v(nf); for (auto &f : v) { memset(f.c, 0, sizeof f.c); scanf("%d %d", &f.kind, &f.n); for (int i = 0; i < D; i++) { ll x; scanf("%lld", &x); f.c[i] = (x % P + P) % P; } }
    vector<vector<vector<ll>>> st(ns); for (auto &s : st) { int q; scanf("%d", &q); s.assign(q, vector<ll>(D + 1)); for (auto &r : s) for (auto &x : r) { scanf("%lld", &x); x = (x % P + P) % P; } }
    for (int i = 0; i < D; i++) for (int j = 0; j < D; j++) scanf("%lf", &G[i][j]);
    double A[M][2 * M]; for (int i = 0; i < D; i++) for (int j = 0; j < D; j++) { A[i][j] = G[i][j]; A[i][D + j] = i == j; }
    for (int i = 0; i < D; i++) { int p = i; for (int k = i; k < D; k++) if (fabs(A[k][i]) > fabs(A[p][i])) p = k; for (int j = 0; j < 2 * D; j++) swap(A[p][j], A[i][j]); double d = A[i][i]; for (int j = 0; j < 2 * D; j++) A[i][j] /= d; for (int k = 0; k < D; k++) if (k != i) { double f = A[k][i]; for (int j = 0; j < 2 * D; j++) A[k][j] -= f * A[i][j]; } }
    for (int i = 0; i < D; i++) for (int j = 0; j < D; j++) GI[i][j] = A[i][D + j];
    seen.clear(); sols.clear(); nodes = 0; cut = false;
    for (auto &s : st) { vector<vector<ll>> E; bool bad = false; for (auto e : s) { vector<ll> t = e; for (auto &r : E) { int j = 0; while (!r[j]) j++; if (t[j]) { ll f = t[j]; for (int i = 0; i <= D; i++) t[i] = ((t[i] - mul(f, r[i])) % P + P) % P; } } bool z = true; for (int i = 0; i < D; i++) if (t[i]) z = false; if (z) { if (t[D]) bad = true; continue; } add(E, e); }
      if (bad) continue; auto w = v; sub(w, E); run(w, E); if (cut) break; }
    printf("%d %lld %d %zu\n", id, nodes, cut ? 0 : 1, sols.size());
    for (auto &E : sols) { printf("%zu", E.size()); for (auto &r : E) for (auto x : r) printf(" %lld", x); printf("\n"); }
    fflush(stdout);
  }
}
