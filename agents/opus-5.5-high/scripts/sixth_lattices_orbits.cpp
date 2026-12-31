// Shifts V up to a finite group of label maps (task sixth-lattices).  Position 0 carries the colour factor; positions are compared in the order given.
// Input: n; order; for every position: number of labels, then (class, norm V^2, weak flag) per label; colour labels at position 0; words of 6V;
//        group: number, then for each element: source position of each position, and the label map of each position.
// Output: one V per line, the least element of its orbit.   Build: g++ -O2 -o orbits sixth_lattices_orbits.cpp
#include <cmath>
#include <cstdio>
#include <fstream>
#include <vector>
using namespace std;
typedef vector<int> VI;
int main(int argc, char** argv) {
  ifstream f(argv[1]); int n; f >> n; VI ord(n), nl(n); for (int& x : ord) f >> x;
  vector<VI> cl(n), wk(n); vector<vector<double>> q(n);
  for (int i = 0; i < n; i++) { f >> nl[i]; cl[i].resize(nl[i]); wk[i] = cl[i]; q[i].resize(nl[i]); for (int k = 0; k < nl[i]; k++) f >> cl[i][k] >> q[i][k] >> wk[i][k]; }
  int nc; f >> nc; VI col(nc); for (int& x : col) f >> x;
  int nw; f >> nw; vector<VI> W(nw, VI(n)); for (auto& w : W) for (int& x : w) f >> x;
  int ng; f >> ng; vector<VI> P(ng, VI(n)); vector<vector<VI>> M(ng, vector<VI>(n));
  for (int g = 0; g < ng; g++) { for (int& x : P[g]) f >> x; for (int i = 0; i < n; i++) { M[g][i].resize(nl[P[g][i]]); for (int& x : M[g][i]) f >> x; } }
  if (!f) { fprintf(stderr, "input\n"); return 1; }
  // prefix of two positions ord[0], ord[1]
  int a = ord[0], b = ord[1]; long out = 0, seen = 0, level = 0; vector<char> isc(nl[a], 0); for (int x : col) isc[x] = 1;
  for (int x : col) for (int y = 0; y < nl[b]; y++) {
    VI S; bool ok = true;
    for (int g = 0; g < ng && ok; g++) {
      if (P[g][a] != a || P[g][b] != b) { if (P[g][a] != a) { fprintf(stderr, "colour moves\n"); return 1; } S.push_back(g); int u = M[g][a][x]; if (u < x) ok = false; if (u > x) S.pop_back(); continue; }
      int u = M[g][a][x], v = M[g][b][y];
      if (u < x || (u == x && v < y)) ok = false; else if (u == x && v == y) S.push_back(g);
    }
    if (!ok) continue;
    VI V(n); V[a] = x; V[b] = y;
    for (auto& w : W) { if (w[a] != cl[a][x] || w[b] != cl[b][y]) continue;
      vector<VI> C(n); for (int i = 2; i < n; i++) for (int k = 0; k < nl[ord[i]]; k++) if (cl[ord[i]][k] == w[ord[i]]) C[i].push_back(k);
      bool none = false; for (int i = 2; i < n; i++) none |= C[i].empty(); if (none) continue;   // no allowed label in one block
      VI it(n, 0); 
      while (true) {
        double z = q[a][x] + q[b][y]; bool weak = wk[a][x] > 0 || wk[b][y] > 0;
        for (int i = 2; i < n; i++) { int k = C[i][it[i]]; V[ord[i]] = k; z += q[ord[i]][k]; weak |= wk[ord[i]][k] > 0; }
        seen++; z *= 3;
        if (weak && fabs(z - round(z)) < 1e-5) { level++; bool least = true;
          for (int g : S) { for (int i = 0; i < n; i++) { int p = ord[i], u = M[g][p][V[P[g][p]]]; if (u < V[p]) { least = false; break; } if (u > V[p]) break; } if (!least) break; }
          if (least) { out++; for (int i = 0; i < n; i++) printf("%d%c", V[i], i == n - 1 ? '\n' : ' '); } }
        int i = n - 1; while (i >= 2 && ++it[i] == (int)C[i].size()) it[i--] = 0;
        if (i < 2) break;
      } }
  }
  fprintf(stderr, "tuples %ld level-matched with weak %ld inequivalent %ld\n", seen, level, out);
}
