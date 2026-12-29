// CORE-47: lowest left levels of every shift V of a list, and the counts that fix its number of forces (report core-depths.md)
// Usage: core_depths TABLES < labels (one V per line) > out.   TABLES: written by sixth_lattices_engine.dump
// Line: V | roots left | (g^3: class j = 0 only, the others carry right momentum) depth of g, g^2, g^3 in sixths, all states | the same, only levels that enter the balance: g^3 inserted in class 2, g^2 in class 3 (as depths of core_replace.py) | states below zero as m,j,E,f:number
//   m = power, j = 0 or 1 (class of L*/L, 1 stands for both), E = left energy in sixths, f = 6 (p.V - m V^2/2) mod 6 = phase under g
// Build: g++ -O2 -o core_depths core_depths.cpp
#include <cmath>
#include <complex>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <vector>
using namespace std;
struct Vec { double n, q; };
struct Lab { double v2; vector<vector<vector<Vec>>> t; };
struct Type { int n, ng; vector<Lab> l; };
int main(int argc, char** argv) {
  ifstream f(argv[1]); double x; int nr, nt; f >> x >> nr;
  for (int i = 0; i < nr * 12; i++) f >> x;
  f >> nt; vector<Type> T(nt);
  for (auto& t : T) {
    int nl; f >> t.n >> nl >> t.ng; t.l.resize(nl);
    for (int i = 0; i < t.n * t.n; i++) f >> x;
    for (auto& l : t.l) {
      int nf; f >> l.v2 >> nf;
      for (int i = 0; i < nf; i++) { string s; int k; f >> s >> k; for (int j = 0; j < k * t.n; j++) f >> x; }
      l.t.assign(6, vector<vector<Vec>>(t.ng));
      for (auto& a : l.t) for (auto& g : a) {                             // merge vectors of equal norm and phase is not needed: lists are short
        int k; f >> k; g.resize(k);
        for (auto& v : g) { for (int j = 0; j < t.n; j++) f >> x; f >> v.n >> v.q; }
      }
    }
  }
  int nc; f >> nc; vector<int> C(nc); for (int& c : C) f >> c;
  int nw; f >> nw; vector<pair<vector<int>, int>> W(nw);
  for (auto& w : W) { w.first.resize(nc); for (int& c : w.first) f >> c; f >> w.second; }
  if (!f) { fprintf(stderr, "tables\n"); return 1; }
  vector<int> V(nc);
  while (true) {
    for (int& c : V) if (!(cin >> c)) return 0;
    double V2 = 0; for (int i = 0; i < nc; i++) V2 += T[C[i]].l[V[i]].v2;
    long roots = 0; int raw[4] = {0}, sur[4] = {0}; map<vector<int>, long> H;
    for (int m = 0; m < 4; m++) {
      map<int, complex<double>> S;
      for (auto& w : W) {
        if (w.second == 2) continue;                                       // class 2 = minus class 1: same norms with m -> -m
        const vector<Vec>* L[24]; double low[25]; low[nc] = 0; bool ok = true;
        for (int sg = 0; sg < (m && w.second ? 2 : 1); sg++) {             // m = 1, 2, 3 with j = 2: p -> -p gives j = 1 with -m
          int a = sg ? 6 - m : m; ok = true;
          for (int i = nc - 1; i >= 0; i--) { L[i] = &T[C[i]].l[V[i]].t[a][w.first[i]]; if (L[i]->empty()) { ok = false; break; } low[i] = low[i + 1] + (*L[i])[0].n; if (low[i] > 2 + 1e-5) { ok = false; break; } }
          if (!ok) continue;
          size_t it[24]; double n[25], q[25]; int i = 0; n[0] = q[0] = 0; it[0] = 0;
          while (i >= 0) {
            if (it[i] >= L[i]->size() || n[i] + (*L[i])[it[i]].n + low[i + 1] > 2 + 1e-5) { i--; if (i >= 0) it[i]++; continue; }
            n[i + 1] = n[i] + (*L[i])[it[i]].n; q[i + 1] = q[i] + (*L[i])[it[i]].q;
            if (i + 1 < nc) { it[++i] = 0; continue; }
            double e = 6 * (n[nc] / 2 - 1), ph = 6 * (q[nc] - a * V2 / 2); int E = lround(e), F = lround(ph);
            if (fabs(e - E) > 1e-3 || fabs(ph - F) > 1e-3) { fprintf(stderr, "level %d %g %g\n", m, e, ph); return 1; }
            F = ((sg ? -F : F) % 6 + 6) % 6;
            if (E < 0 && !(m == 0 && n[nc] < 1e-9)) { H[{m, w.second, E, F}]++; if (m && (m < 3 || !w.second)) { raw[m] = max(raw[m], -E); S[E] += polar(1., 2 * M_PI * (m == 1 ? 0 : 6 / m) * F / 6); } }
            if (!m && !w.second && E == 0 && F == 0) roots++;
            it[i]++;
          }
        }
      }
      if (m) for (auto& s : S) if (abs(s.second) > 1e-6) sur[m] = max(sur[m], -s.first);
    }
    for (int c : V) printf("%d ", c);
    printf("| %ld | %d %d %d | %d %d %d |", roots, raw[1], raw[2], raw[3], sur[1], sur[2], sur[3]);
    for (auto& h : H) printf(" %d,%d,%d,%d:%ld", h.first[0], h.first[1], h.first[2], h.first[3], h.second);
    puts("");
  }
}
