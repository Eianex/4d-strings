// build-twosizes: which neutral fields may have LARGE values, so that the forces meet  (report build-twosizes.md)
// The large fields make a lattice G of charges.  A pair weighs M if the sum of its charges is in G; if not, a U(1) or a rule of any order keeps it, and it weighs M x^b with the small size x = (m/M)^(1/(n-2)): the fraction b/(n-2) of the way to m, at least FRAC.
// Complete search, branch and bound: every kind of neutral field is either in G or off.  Bound of a node: loose pairs between those of G and those of G with all the fields still free; the miss of the forces from below for that box, by duality on fixed directions (a true lower bound).
// D = 0: every large field must be on: minus its charge in the cone of the large ones (non-negative least squares).
// Build: g++ -O2 -o build_twosizes build_twosizes.cpp ; run: ./build_twosizes PROBLEM FRAC SECONDS [START: search only below this miss; with LIST in the environment every set below it is written]
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>
typedef long long I;
const int R = 22;
typedef std::array<I, R> V;
const int Q = 12;                                                           // most kinds of pairs
int r, nk, full[Q], own[Q];                                                 // own: the kind is its own mirror
std::vector<V> C[Q], D[Q], N;
std::vector<std::vector<double>> P;                                         // plain charges; one more row: the anomaly, if any
double frac, secs, best = 1e9;
long nodes = 0;
bool stopped = false;
auto t0 = std::chrono::steady_clock::now();
struct Rows { V a[R]; int n = 0; size_t size() const { return n; } V &operator[](int i) { return a[i]; } const V &operator[](int i) const { return a[i]; } const V *begin() const { return a; } const V *end() const { return a + n; } V *begin() { return a; } V *end() { return a + n; } };
struct Lat { Rows b; int p[R]; };                       // rows with pivots
static I fl(I a, I b) { I q = a / b; return q - ((a % b) && ((a < 0) != (b < 0))); }
V red(const Lat &G, V v) {
    for (size_t i = 0; i < G.b.size(); i++) { I q = fl(v[G.p[i]], G.b[i][G.p[i]]); if (q) for (int k = 0; k < r; k++) v[k] -= q * G.b[i][k]; }
    return v;
}
void add(Lat &G, V v) {
    v = red(G, v);
    int i = 0; bool ch = false;
    for (int c = 0; c < r; c++) {
        while (i < G.b.n && G.p[i] < c) i++;
        if (!v[c]) continue;
        ch = true;
        if (i == G.b.n || G.p[i] > c) {
            if (v[c] < 0) for (I &x : v) x = -x;
            for (int k = G.b.n; k > i; k--) { G.b.a[k] = G.b.a[k - 1]; G.p[k] = G.p[k - 1]; }
            G.b.a[i] = v; G.p[i] = c; G.b.n++;
            break;
        }
        V &b = G.b[i];
        while (v[c]) { I q = fl(b[c], v[c]); for (int k = c; k < r; k++) b[k] -= q * v[k]; std::swap(b, v); }
        if (b[c] < 0) for (I &x : b) x = -x;
    }
    if (ch) for (int j = G.b.n - 1; j >= 0; j--) for (int l = 0; l < j; l++) { I q = fl(G.b[l][G.p[j]], G.b[j][G.p[j]]); if (q) for (int k = 0; k < r; k++) G.b[l][k] -= q * G.b[j][k]; }
}
V neg(V v) { for (I &x : v) x = -x; return v; }
typedef unsigned long long H64;
H64 hash(const V &v) { H64 h = 1469598103934665603ULL; for (int k = 0; k < r; k++) { h ^= (H64)v[k]; h *= 0x9E3779B97F4A7C15ULL; h ^= h >> 29; } return h; }
int loose(const Lat &G, int q) {                                            // classes by a 64-bit number of the reduced charge
    static std::vector<H64> a, b; a.clear(); b.clear();
    H64 last = 0;
    for (size_t i = 0; i < C[q].size(); i++) a.push_back(last = i && C[q][i] == C[q][i - 1] ? last : hash(red(G, C[q][i])));
    for (size_t i = 0; i < D[q].size(); i++) b.push_back(last = i && D[q][i] == D[q][i - 1] ? last : hash(red(G, neg(D[q][i]))));
    std::sort(a.begin(), a.end()); std::sort(b.begin(), b.end());
    int h = 0; size_t i = 0, j = 0;
    while (i < a.size() && j < b.size()) { if (a[i] < b[j]) i++; else if (b[j] < a[i]) j++; else { h++; i++; j++; } }
    return std::max(0, full[q] - (own[q] ? h / 2 : h));
}
typedef std::vector<int> U;
std::string code(const Lat &G) { std::string s; for (auto &b : G.b) { H64 h = hash(b); s.append((const char *)&h, 8); } return s; }
std::unordered_map<std::string, U> memo;
U all(const Lat &G) {
    auto s = code(G); auto f = memo.find(s);
    if (f != memo.end()) return f->second;
    U u(nk); for (int q = 0; q < nk; q++) u[q] = loose(G, q);
    if (memo.size() < 3000000) memo[s] = u;
    return u;
}
struct Force { double m, a[3], d[Q][3]; size_t last = 0; };
std::vector<Force> W;
std::vector<std::vector<double>> dirs;
double miss(const U &lo, const U &hi, double *at = 0) {                     // least miss from below, light amounts between frac * lo and hi
    static std::unordered_map<std::string, std::pair<double, double>> done;
    std::string key; for (int q = 0; q < nk; q++) { key.push_back(char(lo[q])); key.push_back(char(hi[q])); }
    auto f = done.find(key); if (f != done.end()) { if (at) *at = f->second.second; return f->second.first; }
    double e = 1e9, em = 0;
    for (auto &w : W) {
        double g = 0; bool first = true; size_t ld = 0;
        for (size_t s = w.last;; s = ld++) {
            if (first) first = false; else if (s >= dirs.size()) break;
            auto &l = dirs[s];
            double z = l[0] * w.a[0] + l[1] * w.a[1] + l[2] * w.a[2];
            for (int q = 0; q < nk; q++) { double t = l[0] * w.d[q][0] + l[1] * w.d[q][1] + l[2] * w.d[q][2]; z -= t > 0 ? t * hi[q] : t * frac * lo[q]; }
            if (z > g) { g = z; w.last = s; if (g >= e) break; }
        }
        if (g < e) { e = g; em = w.m; }
    }
    if (at) *at = em;
    done[key] = {e, em};
    return e;
}
bool cone(const std::vector<int> &S, const std::vector<double> &goal) {     // is minus the goal in the cone of S?  Lawson and Hanson
    int k = P[0].size(), n = S.size();
    std::vector<double> x(n, 0), res(k); std::vector<char> on(n, 0);
    for (int i = 0; i < k; i++) res[i] = -goal[i];
    for (int it = 0; it < 300; it++) {
        double rr = 0; for (double z : res) rr += z * z;
        if (rr < 1e-14) return true;
        int j = -1; double w = 1e-9;
        for (int s = 0; s < n; s++) if (!on[s]) { double z = 0; for (int i = 0; i < k; i++) z += P[S[s]][i] * res[i]; if (z > w) { w = z; j = s; } }
        if (j < 0) return false;
        on[j] = 1;
        while (true) {
            std::vector<int> a; for (int s = 0; s < n; s++) if (on[s]) a.push_back(s);
            int p = a.size(); std::vector<std::vector<double>> A(p, std::vector<double>(p + 1, 0));
            for (int u = 0; u < p; u++) { for (int v = 0; v < p; v++) for (int i = 0; i < k; i++) A[u][v] += P[S[a[u]]][i] * P[S[a[v]]][i]; for (int i = 0; i < k; i++) A[u][p] -= P[S[a[u]]][i] * goal[i]; A[u][u] += 1e-13; }
            for (int u = 0; u < p; u++) { int b = u; for (int v = u; v < p; v++) if (fabs(A[v][u]) > fabs(A[b][u])) b = v; std::swap(A[u], A[b]); for (int v = 0; v < p; v++) if (v != u && A[v][u] != 0) { double f = A[v][u] / A[u][u]; for (int z = u; z <= p; z++) A[v][z] -= f * A[u][z]; } }
            double al = 1; int bad = -1;
            for (int u = 0; u < p; u++) { double z = A[u][p] / A[u][u]; if (z <= 1e-12) { double q = x[a[u]] / (x[a[u]] - z + 1e-300); if (q < al || bad < 0) { al = q; bad = u; } } }
            if (bad < 0) { for (int u = 0; u < p; u++) x[a[u]] = A[u][p] / A[u][u]; break; }
            for (int u = 0; u < p; u++) x[a[u]] += al * (A[u][p] / A[u][u] - x[a[u]]);
            on[a[bad]] = 0; x[a[bad]] = 0;
        }
        for (int i = 0; i < k; i++) { res[i] = -goal[i]; for (int s = 0; s < n; s++) res[i] -= x[s] * P[S[s]][i]; }
    }
    return false;
}
std::unordered_map<std::string, std::vector<char>> cmemo;
std::vector<char> on(std::vector<char> s) {                                 // the fields of s that can be on together with D = 0
    std::string k(s.begin(), s.end()); auto f = cmemo.find(k);
    if (f != cmemo.end()) return f->second;
    while (true) {
        std::vector<int> S; for (size_t i = 0; i < s.size(); i++) if (s[i]) S.push_back(i);
        if (P.size() > s.size()) S.push_back(s.size());                      // sum X p = - (positive) A: A takes part and must be paid
        std::vector<double> sum(P[0].size(), 0); for (int t : S) for (size_t i = 0; i < sum.size(); i++) sum[i] += P[t][i];
        if (cone(S, sum)) break;                                            // all of them at once
        std::vector<int> off; for (int t : S) if (!cone(S, P[t])) off.push_back(t);
        if (P.size() > s.size() && !off.empty() && off.back() == (int)s.size()) { std::fill(s.begin(), s.end(), 0); if (cmemo.size() < 2000000) cmemo[k] = {}; return {}; }
        if (off.empty()) break;
        for (int t : off) s[t] = 0;
    }
    if (cmemo.size() < 2000000) cmemo[k] = s;
    return s;
}
bool zero(const V &v) { for (I x : v) if (x) return false; return true; }
std::unordered_set<std::string> seen, shown;
std::vector<std::vector<int>> turn;                                         // hidden rotations: permutations of the fields
std::string canon(const std::string &a) {
    std::string b = a, z = a;
    for (auto &t : turn) { for (size_t i = 0; i < z.size(); i++) z[i] = a[t[i]]; if (z < b) b = z; }
    return b;
}
void show(const char *t, const Lat &G, const std::vector<char> &s, double e, double m) {
    U u = all(G); int n = 0; for (char z : s) n += z;
    printf("%s miss %.3f log10 m %.1f loose", t, e, m);
    for (int x : u) printf(" %d", x);
    printf(" | rank %zu kinds on %d | fields", G.b.size(), n);
    for (size_t i = 0; i < s.size(); i++) if (s[i]) printf(" %zu", i);
    printf("\n"); fflush(stdout);
}
double part = 0;                                                            // share of the tree that is closed, by halves
void go(const Lat &G, std::vector<char> free_, double w) {                  // free_: 1 may still enter, 0 off or already in G
    if (stopped) return;
    struct End { double w; bool own = true; ~End() { if (own && !stopped) part += w; } } end{w};
    if (nodes % 200000 == 199999) { printf("  nodes %ld share closed %.4f\n", nodes, part); fflush(stdout); }
    if (++nodes % 64 == 0 && std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() > secs) { stopped = true; return; }
    int n = N.size();
    std::vector<char> in(n, 0);
    for (int i = 0; i < n; i++) if (zero(red(G, N[i]))) { if (!free_[i]) return; in[i] = 1; }              // a field that was put off came back in G: that G belongs to the other branch
    U hi = all(G);
    Lat T; std::vector<char> any;
    while (true) {
        any = in; for (int i = 0; i < n; i++) any[i] |= free_[i];
        std::vector<char> o = on(any);
        if (o.empty()) return;                                              // the anomaly can not be paid
        for (int i = 0; i < n; i++) if (in[i] && !o[i]) return;             // a field of G can never be on
        T = G; bool cut = o != any;
        for (int i = 0; i < n; i++) { free_[i] = o[i]; if (free_[i] && !in[i]) add(T, N[i]); }
        if (!cut) break;
    }
    U lo = all(T);
    if (miss(lo, hi) >= best) return;
    double m, e = miss(hi, hi, &m);
    if (e < best && shown.insert(code(G)).second && on(in) == in) { if (!getenv("LIST")) best = e; show("FOUND", G, in, e, m); }
    std::string key(n, 'a'); for (int i = 0; i < n; i++) key[i] = in[i] ? 'c' : free_[i] ? 'b' : 'a';
    key = canon(key);                                                       // the lattice is that of the fields inside it
    if (!seen.insert(key).second) return;
    int pick = -1; double worst = -1; std::vector<Lat> H(n);
    std::vector<int> fr;
    for (int i = 0; i < n; i++) if (free_[i] && !in[i]) {
        H[i] = G; add(H[i], N[i]);
        double z = miss(lo, all(H[i]));
        if (z >= best) { free_[i] = 0; continue; }                          // it can not enter
        fr.push_back(i);
    }
    int p = fr.size();
    std::vector<Lat> suf(p + 1); suf[p] = G;                                // lattice of all the free fields but one
    for (int j = p - 1; j >= 0; j--) { suf[j] = suf[j + 1]; add(suf[j], N[fr[j]]); }
    Lat pre = G;
    for (int j = 0; j < p; j++) {
        Lat O = suf[j + 1]; for (auto &x : pre.b) add(O, x);
        double z = miss(all(O), hi);
        if (z >= best) { end.own = false; go(H[fr[j]], free_, w); return; }                     // it must enter
        double q = std::min(z, miss(lo, all(H[fr[j]]))) + .01 * z;
        if (q > worst) { worst = q; pick = fr[j]; }
        add(pre, N[fr[j]]);
    }
    if (pick < 0) return;
    Lat K = H[pick];
    end.own = false;
    go(K, free_, w / 2);
    free_[pick] = 0;
    go(G, free_, w / 2);
}
int main(int c, char **v) {
    FILE *f = fopen(v[1], "r"); frac = atof(v[2]); secs = atof(v[3]); if (c > 4) best = atof(v[4]);
    if (fscanf(f, "%d", &r) != 1 || r > R) return 1;
    if (fscanf(f, "%d", &nk) != 1 || nk > Q) return 1;
    for (int q = 0; q < nk; q++) if (fscanf(f, "%d %d", &full[q], &own[q]) != 2) return 1;
    int n, k;
    auto rd = [&](std::vector<V> &A) { if (fscanf(f, "%d", &n) != 1) exit(1); A.assign(n, V{}); for (auto &a : A) for (int k = 0; k < r; k++) if (fscanf(f, "%lld", &a[k]) != 1) exit(1); std::sort(A.begin(), A.end()); };
    for (int q = 0; q < nk; q++) { rd(C[q]); rd(D[q]); }
    if (fscanf(f, "%d %d", &n, &k) != 2) return 1;
    N.assign(n, V{}); P.assign(n, std::vector<double>(k));
    for (int i = 0; i < n; i++) { for (int z = 0; z < r; z++) if (fscanf(f, "%lld", &N[i][z]) != 1) return 1; for (double &x : P[i]) if (fscanf(f, "%lf", &x) != 1) return 1; }
    if (fscanf(f, "%d", &n) != 1) return 1;                                  // 1: the anomaly follows
    if (n) { P.push_back(std::vector<double>(k)); for (double &x : P.back()) if (fscanf(f, "%lf", &x) != 1) return 1; }
    if (fscanf(f, "%d", &n) != 1) return 1;
    W.resize(n);
    for (auto &w : W) { if (fscanf(f, "%lf", &w.m) != 1) return 1; for (double &x : w.a) if (fscanf(f, "%lf", &x) != 1) return 1; for (int q = 0; q < nk; q++) for (double &x : w.d[q]) if (fscanf(f, "%lf", &x) != 1) return 1; }
    if (fscanf(f, "%d", &n) != 1) return 1;
    turn.assign(n, std::vector<int>(N.size())); for (auto &t : turn) for (int &x : t) if (fscanf(f, "%d", &x) != 1) return 1;
    int g = 6;
    for (int a = -g; a <= g; a++) for (int b = -g; b <= g; b++) { int z = g - abs(a) - abs(b); if (z >= 0) { dirs.push_back({a / (double)g, b / (double)g, z / (double)g}); if (z) dirs.push_back({a / (double)g, b / (double)g, -z / (double)g}); } }
    Lat G; U u = all(G);
    double m, e = miss(U(nk, 0), u, &m);
    printf("best possible if every pair could be chosen: miss %.3f at log10 m %.1f; no field on: loose", e, m);
    for (int x : u) printf(" %d", x);
    printf("\n"); fflush(stdout);
    go(G, std::vector<char>(N.size(), 1), 1);
    printf("%s: least miss %.3f, nodes %ld, share closed %.4f, %.0f s\n", stopped ? "STOPPED (not complete)" : "COMPLETE", best, nodes, part, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
}
