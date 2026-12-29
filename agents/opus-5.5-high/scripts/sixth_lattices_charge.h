// Hypercharges with three net families: port of solve() of nosusy_e6_scan.py, with the search pruned at k_Y = 2 y^2 <= kmax (y is the shortest vector of its affine space, so k_Y only grows).
#pragma once
#include <algorithm>
#include <cmath>
#include <map>
#include <random>
#include <set>
#include <string>
#include <vector>
struct Charge {
  typedef std::vector<double> D;
  struct Mov { double a; D b; int x; };
  int n; double kmax; long count = 0, cap = 50000; bool cut = false;
  std::map<std::vector<long>, std::pair<D, int>> raw[4];                    // Q, T, L, E
  std::vector<std::pair<D, int>> sp[4];
  std::vector<std::pair<D, int>> out;                                       // (y, free directions)
  std::vector<std::vector<D>> dir;                                          // the free directions of each solution
  std::set<std::vector<long>> seen;
  Charge(int n_, double k) : n(n_), kmax(k) {}
  static long rd(double x) { return std::lround(x * 1e4); }
  void put(int k, D v, int m) {
    if (k >= 2) { double f = 0; for (int i = 0; i < n; i++) f += v[i] * (1.234567 + std::sin(3.7 * (i + 1))); if (std::fabs(f) < 1e-6) { bool z = true; for (double x : v) z &= std::fabs(x) < 1e-6; if (z) return; } if (f < 0) { for (double& x : v) x = -x; m = -m; } }
    std::vector<long> key(n); for (int i = 0; i < n; i++) key[i] = rd(v[i]);
    auto& e = raw[k][key]; e.first = v; e.second += m;
  }
  static const std::vector<std::pair<double, int>>& goal(int k) { static const std::vector<std::pair<double, int>> G[4] = {{{1. / 6, 3}}, {{-2. / 3, 3}, {1. / 3, 3}}, {{.5, -3}}, {{1., 3}}}; return G[k]; }
  void rec(const D& y, const std::vector<D>& F) {
    double yy = 0; for (double x : y) yy += x * x;
    if (2 * yy > kmax + 1e-4 || cut) return;
    if (++count > cap) { cut = true; return; }
    int f = F.size();
    std::vector<long> key; for (double x : y) key.push_back(rd(x));
    for (int i = 0; i < n; i++) for (int j = i; j < n; j++) { double s = 0; for (auto& r : F) s += r[i] * r[j]; key.push_back(rd(s)); }
    if (!seen.insert(key).second) return;
    bool has = false; std::vector<std::pair<D, std::pair<double, double>>> best;
    for (int k = 0; k < 4; k++) {
      std::map<std::vector<long>, Mov> cl;
      for (auto& c : sp[k]) {
        double a = 0; D b(f, 0.); for (int i = 0; i < n; i++) a += c.first[i] * y[i];
        for (int r = 0; r < f; r++) for (int i = 0; i < n; i++) b[r] += c.first[i] * F[r][i];
        int x = c.second;
        if (k >= 2) { double s = 0; for (double t : b) if (std::fabs(t) > 1e-5) { s = t; break; } if (s == 0 && std::fabs(a) > 1e-5) s = a; if (s == 0) continue; if (s < 0) { a = -a; for (double& t : b) t = -t; x = -x; } }
        std::vector<long> q; for (double t : b) q.push_back(rd(t)); q.push_back(rd(a));
        auto it = cl.find(q); if (it == cl.end()) cl[q] = {a, b, x}; else it->second.x += x;
      }
      std::map<long, std::pair<double, int>> miss; std::vector<Mov> mov;      // value: (exact, fixed - goal)
      for (auto& e : cl) { auto& m = e.second; if (!m.x) continue; double t = 0; for (double z : m.b) t = std::max(t, std::fabs(z)); if (t < 1e-5) { auto& z = miss[std::lround(m.a * 1e3)]; z.first = m.a; z.second += m.x; } else mov.push_back(m); }
      std::set<double> tgt; for (auto& e : miss) tgt.insert(e.second.first);
      for (auto& g : goal(k)) { auto& z = miss[std::lround(g.first * 1e3)]; z.first = g.first; z.second -= g.second; tgt.insert(g.first); }
      for (auto it = miss.begin(); it != miss.end();) if (!it->second.second) it = miss.erase(it); else ++it;
      if (mov.empty()) { if (!miss.empty()) return; continue; }
      std::vector<std::pair<D, std::pair<double, double>>> opt;
      int ns = k >= 2 ? 2 : 1;
      if (!miss.empty()) { double a0 = miss.begin()->second.first; int x0 = miss.begin()->second.second;
        for (auto& m : mov) for (int s = 1; s >= 3 - 2 * ns; s -= 2) if (s * m.x * x0 < 0) opt.push_back({m.b, {m.a, s * a0}});
      } else { auto& m1 = mov[0];
        for (size_t i = 1; i < mov.size(); i++) for (int s = 1; s >= 3 - 2 * ns; s -= 2) { D b = m1.b; for (int r = 0; r < f; r++) b[r] -= s * mov[i].b[r]; opt.push_back({b, {m1.a - s * mov[i].a, 0.}}); }
        for (double t : tgt) for (int s = 1; s >= 3 - 2 * ns; s -= 2) opt.push_back({m1.b, {m1.a, s * t}});
        if (k >= 2) opt.push_back({m1.b, {m1.a, 0.}});
      }
      if (!has || opt.size() < best.size()) best = opt, has = true;
      if (k == 2 || best.empty()) break;
    }
    if (!has) { out.push_back({y, f}); dir.push_back(F); return; }
    for (auto& o : best) { auto& b = o.first; double g = 0; for (double t : b) g += t * t; if (g < 1e-12) continue;
      D y2 = y; double c = (o.second.second - o.second.first) / g; for (int r = 0; r < f; r++) for (int i = 0; i < n; i++) y2[i] += c * b[r] * F[r][i];
      double t2 = 0; for (double t : y2) t2 += t * t; if (2 * t2 > kmax + 1e-4) continue;
      // orthonormal complement of b in R^f, by Householder: rows 1.. of the reflection that sends b to an axis
      int p = 0; for (int r = 1; r < f; r++) if (std::fabs(b[r]) > std::fabs(b[p])) p = r;
      D h = b; double nb = std::sqrt(g); h[p] += h[p] > 0 ? nb : -nb; double hh = 0; for (double t : h) hh += t * t;
      std::vector<D> F2; D hf(n, 0.); for (int r = 0; r < f; r++) for (int i = 0; i < n; i++) hf[i] += h[r] * F[r][i];
      for (int r = 0; r < f; r++) if (r != p) { D v = F[r]; for (int i = 0; i < n; i++) v[i] -= 2 * h[r] / hh * hf[i]; F2.push_back(v); }
      rec(y2, F2); }
  }
  void run(const D& t) {
    for (int k = 0; k < 4; k++) for (auto& e : raw[k]) if (e.second.second) sp[k].push_back(e.second);
    std::vector<D> F(n, D(n, 0.)); for (int i = 0; i < n; i++) F[i][i] = 1;
    double g = 0; for (double x : t) g += x * x;
    if (g > 1e-8) { int p = 0; for (int r = 1; r < n; r++) if (std::fabs(t[r]) > std::fabs(t[p])) p = r; D h = t; h[p] += h[p] > 0 ? std::sqrt(g) : -std::sqrt(g); double hh = 0; for (double x : h) hh += x * x;
      std::vector<D> F2; for (int r = 0; r < n; r++) if (r != p) { D v(n, 0.); v[r] = 1; for (int i = 0; i < n; i++) v[i] -= 2 * h[r] * h[i] / hh; F2.push_back(v); } F = F2; }
    rec(D(n, 0.), F);
  }
};
