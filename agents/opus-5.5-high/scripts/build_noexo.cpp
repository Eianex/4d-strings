// build-noexo: all V (6V in I, 3V^2 integer) with NO vector of norm 2 in I* + V, that is, an empty turned sector.  Input: tables of build_noexo.py.
// Usage: noexo TABLES SYM [MAXOUT];  SYM = number of leading components that the automorphisms permute freely (their invariants are taken in order)
// Build: g++ -O3 -march=native -o noexo build_noexo.cpp
#include <bitset>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
#include <set>
#include <vector>
using namespace std;
typedef bitset<433> B;
struct Lab { int q, c, id; vector<vector<int>> n; };
int main(int ac, char** av) {
  ifstream f(av[1]); int sym = atoi(av[2]); long most = ac > 3 ? atol(av[3]) : 1000000;
  int nt = 0; if (!(f >> nt)) { fputs("no tables\n", stderr); return 1; } vector<vector<Lab>> T(nt);
  for (auto& t : T) {
    int nl, ng; f >> nl >> ng; t.resize(nl); map<pair<int, multiset<vector<int>>>, int> ids;
    for (auto& l : t) { f >> l.q >> l.c; l.n.resize(ng); for (auto& v : l.n) { int k; f >> k; v.resize(k); for (int& x : v) f >> x; } ids[{l.q, multiset<vector<int>>(l.n.begin(), l.n.end())}]; }
    int k = 0; for (auto& p : ids) p.second = k++;
    for (auto& l : t) l.id = ids[{l.q, multiset<vector<int>>(l.n.begin(), l.n.end())}];
  }
  int n; f >> n; vector<int> ty(n); for (int& x : ty) f >> x;
  int nw; f >> nw; vector<vector<int>> W(nw, vector<int>(n + 1)); for (auto& w : W) for (int& x : w) f >> x;
  set<vector<int>> zero; for (auto& w : W) if (!w[n]) for (int k = 1; k <= n; k++) zero.insert(vector<int>(w.begin(), w.begin() + k));   // prefixes of the words of I
  vector<vector<B>> P(n + 1, vector<B>(nw)); for (auto& b : P[0]) b.set(0);
  vector<int> at(n), pre; long leaves = 0, found = 0;
  auto go = [&](auto&& self, int d, int q) -> void {
    if (d == n) return;
    for (int i = 0; i < (int)T[ty[d]].size(); i++) {
      auto& l = T[ty[d]][i];
      if (d && d < sym && l.id < T[ty[d]][at[d - 1]].id) continue;
      pre.push_back(l.c); at[d] = i;
      if (zero.count(pre)) {
        if (d < n - 1) {
          for (int w = 0; w < nw; w++) { B b; for (int x : l.n[W[w][d]]) b |= P[d][w] << x; P[d + 1][w] = b; }
          self(self, d + 1, q + l.q);
        } else if ((q + l.q) % 72 == 0) {
          leaves++; bool hit = false;
          for (int w = 0; w < nw && !hit; w++) for (int x : l.n[W[w][d]]) if (P[d][w][432 - x]) { hit = true; break; }
          if (!hit) { found++; if (found <= most) { for (int k : at) printf("%d ", k); puts(""); } }
        }
      }
      pre.pop_back();
    }
  };
  go(go, 0, 0);
  fprintf(stderr, "admissible shifts looked at %ld, empty turned sector %ld\n", leaves, found);
}
