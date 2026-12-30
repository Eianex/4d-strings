// CORE-49: all shifts V with nothing turned below zero (report core-direct.md).  Input written by core_direct.py list.
// A V is a tuple of labels, one per component.  For every glue word w of L* and m = 1, 2 (m = 3: only words of L) the sum over the components of the least norm of class w_i + m V_i must be >= 2.
// A tuple is built component by component; a branch is cut when some word cannot reach 2 even with the largest least norm left.  The last component is found with bit sets.
// Output: labels in the original order of the components.  Arguments 2 to 4 (default 2 2 2): the least norm asked for V, 2V, 3V; 1.6666667 2 2, 2 1.3333333 2 and 2 2 1 allow one step below zero.   Build: g++ -O2 -march=native -o core_direct core_direct.cpp
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <vector>
using namespace std;
typedef vector<uint64_t> Bits;
struct Comp { int nl, ng; vector<int> cl; vector<double> v2, n; vector<double> top; vector<vector<double>> val; vector<vector<Bits>> bit; double at(int l, int m, int g) const { return n[(l * 3 + m) * ng + g]; } };
int main(int argc, char** argv) {
  ifstream f(argv[1]); int nc; f >> nc; vector<int> ord(nc); for (int& x : ord) f >> x;
  vector<Comp> C(nc);
  for (auto& c : C) { f >> c.nl >> c.ng; c.cl.resize(c.nl); c.v2.resize(c.nl); c.n.resize(c.nl * 3 * c.ng);
    for (int l = 0; l < c.nl; l++) { f >> c.cl[l] >> c.v2[l]; for (int k = 0; k < 3 * c.ng; k++) f >> c.n[l * 3 * c.ng + k]; } }
  int nw; f >> nw; vector<vector<int>> W(nw, vector<int>(nc)); vector<int> J(nw); for (int i = 0; i < nw; i++) { for (int& x : W[i]) f >> x; f >> J[i]; }
  int nr; f >> nr; vector<int> R(nr); for (int& x : R) f >> x;
  if (!f) { fprintf(stderr, "input\n"); return 1; }
  const double E = 1e-7; double lim[3] = {2, 2, 2}; if (argc > 4) for (int m = 0; m < 3; m++) lim[m] = atof(argv[2 + m]);
  struct Con { int m, w; }; vector<Con> K; for (int m = 2; m >= 0; m--) for (int w = 0; w < nw; w++) if (m < 2 || !J[w]) K.push_back({m, w});
  sort(K.begin(), K.end(), [&](const Con& a, const Con& b) { auto z = [&](const Con& k) { int s = 0; for (int x : W[k.w]) s += x != 0; return s; }; return z(a) < z(b); });
  int nk = K.size();
  for (auto& c : C) { c.top.assign(3 * c.ng, 0); for (int l = 0; l < c.nl; l++) for (int k = 0; k < 3 * c.ng; k++) c.top[k] = max(c.top[k], c.n[l * 3 * c.ng + k]); }
  vector<vector<double>> rest(nc + 1, vector<double>(nk, 0.)); for (int i = nc - 1; i >= 0; i--) for (int k = 0; k < nk; k++) rest[i][k] = rest[i + 1][k] + C[i].top[K[k].m * C[i].ng + W[K[k].w][i]];
  for (int k = 0; k < nk; k++) if (rest[0][k] < lim[K[k].m] - E) { fprintf(stderr, "impossible: power %d, word %d reaches only %g\n", K[k].m + 1, K[k].w, rest[0][k]); return 0; }
  Comp& Z = C[nc - 1]; int nb = (Z.nl + 63) / 64; Z.val.resize(3 * Z.ng); Z.bit.resize(3 * Z.ng);
  for (int k = 0; k < 3 * Z.ng; k++) { vector<double> v; for (int l = 0; l < Z.nl; l++) v.push_back(Z.n[l * 3 * Z.ng + k]); sort(v.begin(), v.end()); for (double x : v) if (Z.val[k].empty() || x > Z.val[k].back() + E) Z.val[k].push_back(x);
    for (double x : Z.val[k]) { Bits b(nb, 0); for (int l = 0; l < Z.nl; l++) if (Z.n[l * 3 * Z.ng + k] > x - E) b[l / 64] |= 1ull << (l % 64); Z.bit[k].push_back(b); } }
  vector<Bits> cb(Z.ng, Bits(nb, 0)); for (int l = 0; l < Z.nl; l++) cb[Z.cl[l]][l / 64] |= 1ull << (l % 64);
  long nodes = 0, out = 0; vector<int> V(nc); vector<vector<double>> S(nc + 1, vector<double>(nk, 0.)); vector<double> q(nc + 1, 0.);
  // recursion on the component i with the set of words of L that agree with the classes of 6V so far
  auto go = [&](auto& self, int i, const vector<int>& ws) -> void {
    nodes++;
    if (i == nc - 1) {
      Bits b(nb, 0); for (int w : ws) for (int z = 0; z < nb; z++) b[z] |= cb[W[w][i]][z];
      for (int k = 0; k < nk; k++) { double need = lim[K[k].m] - S[i][k]; int s = K[k].m * Z.ng + W[K[k].w][i]; auto& v = Z.val[s]; if (need <= v[0] + E) continue;
        size_t p = lower_bound(v.begin(), v.end(), need - E) - v.begin(); if (p == v.size()) return; uint64_t any = 0; auto& B = Z.bit[s][p]; for (int z = 0; z < nb; z++) any |= b[z] &= B[z]; if (!any) return; }
      for (int z = 0; z < nb; z++) for (uint64_t x = b[z]; x; x &= x - 1) { int l = 64 * z + __builtin_ctzll(x); double t = 3 * (q[i] + Z.v2[l]); if (fabs(t - round(t)) > 1e-5) continue; V[i] = l; out++; { vector<int> o(nc); for (int j = 0; j < nc; j++) o[ord[j]] = V[j]; for (int j = 0; j < nc; j++) printf("%d%c", o[j], j == nc - 1 ? '\n' : ' '); } }
      return;
    }
    const Comp& c = C[i]; int n = i ? c.nl : nr;
    vector<vector<int>> sub(c.ng); for (int w : ws) sub[W[w][i]].push_back(w);
    for (int y = 0; y < n; y++) { int l = i ? y : R[y]; if (sub[c.cl[l]].empty()) continue; bool ok = true;
      for (int k = 0; k < nk; k++) { double s = S[i][k] + c.at(l, K[k].m, W[K[k].w][i]); S[i + 1][k] = s; if (s + rest[i + 1][k] < lim[K[k].m] - E) { ok = false; break; } }
      if (!ok) continue;
      V[i] = l; q[i + 1] = q[i] + c.v2[l]; self(self, i + 1, sub[c.cl[l]]);
      if (!i && y % 20 == 0) { fprintf(stderr, "%d of %d, nodes %ld, found %ld\n", y, n, nodes, out); fflush(stdout); } }
  };
  vector<int> w0; for (int w = 0; w < nw; w++) if (!J[w]) w0.push_back(w);
  go(go, 0, w0);
  fprintf(stderr, "end: nodes %ld, found %ld\n", nodes, out);
}
