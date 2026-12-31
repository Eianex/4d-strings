// build-twosizes: which neutral fields may have LARGE values, so that the forces meet  (report build-twosizes.md)
// The large fields make a lattice G of charges.  A pair weighs M if the sum of its charges is in G; if not, a U(1) or a rule of any order keeps it, and it weighs M x^b with the small size x = (m/M)^(1/(n-2)): the fraction b/(n-2) of the way to m, at least FRAC.
// Complete search, branch and bound: every kind of neutral field is either in G or off.  Bound of a node: loose pairs between those of G and those of G with all the fields still free; the miss of the forces from below for that box, by duality on fixed directions (a true lower bound).
// D = 0: every large field must be on: minus its charge in the cone of the large ones (non-negative least squares).
// Build: g++ -O2 -o build_twosizes build_twosizes.cpp ; run: ./build_twosizes PROBLEM FRAC SECONDS [START: search only below this miss]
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
int r, full[5];
std::vector<V> C[5], D[5], N;
std::vector<std::vector<double>> P;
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
    return std::max(0, full[q] - (q == 2 ? h / 2 : h));
}
typedef std::vector<int> U;
std::string code(const Lat &G) { std::string s; for (auto &b : G.b) { H64 h = hash(b); s.append((const char *)&h, 8); } return s; }
std::unordered_map<std::string, U> memo;
U all(const Lat &G) {
    auto s = code(G); auto f = memo.find(s);
    if (f != memo.end()) return f->second;
    U u(5); for (int q = 0; q < 5; q++) u[q] = loose(G, q);
    if (memo.size() < 3000000) memo[s] = u;
    return u;
}
struct Force { double m, a[3], d[5][3]; size_t last = 0; };
std::vector<Force> W;
std::vector<std::vector<double>> dirs;
double miss(const U &lo, const U &hi, double *at = 0) {                     // least miss from below, light amounts between frac * lo and hi
    static std::unordered_map<unsigned long long, std::pair<double, double>> done;
    unsigned long long key = 0; for (int q = 0; q < 5; q++) key = key * 64 + lo[q]; for (int q = 0; q < 5; q++) key = key * 64 + hi[q];
    auto f = done.find(key); if (f != done.end()) { if (at) *at = f->second.second; return f->second.first; }
    double e = 1e9, em = 0;
    for (auto &w : W) {
        double g = 0; bool first = true; size_t ld = 0;
        for (size_t s = w.last;; s = ld++) {
            if (first) first = false; else if (s >= dirs.size()) break;
            auto &l = dirs[s];
            double z = l[0] * w.a[0] + l[1] * w.a[1] + l[2] * w.a[2];
            for (int q = 0; q < 5; q++) { double t = l[0] * w.d[q][0] + l[1] * w.d[q][1] + l[2] * w.d[q][2]; z -= t > 0 ? t * hi[q] : t * frac * lo[q]; }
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
        std::vector<double> sum(P[0].size(), 0); for (int t : S) for (size_t i = 0; i < sum.size(); i++) sum[i] += P[t][i];
        if (cone(S, sum)) break;                                            // all of them at once
        std::vector<int> off; for (int t : S) if (!cone(S, P[t])) off.push_back(t);
        if (off.empty()) break;
        for (int t : off) s[t] = 0;
    }
    if (cmemo.size() < 2000000) cmemo[k] = s;
    return s;
}
bool zero(const V &v) { for (I x : v) if (x) return false; return true; }
std::unordered_set<std::string> seen;
void show(const char *t, const Lat &G, const std::vector<char> &s, double e, double m) {
    U u = all(G); int n = 0; for (char z : s) n += z;
    printf("%s miss %.3f log10 m %.1f loose d %d t %d w %d h %d s %d | rank %zu kinds on %d | fields", t, e, m, u[0], u[1], u[2], u[3], u[4], G.b.size(), n);
    for (size_t i = 0; i < s.size(); i++) if (s[i]) printf(" %zu", i);
    printf("\n"); fflush(stdout);
}
void go(const Lat &G, std::vector<char> free_) {                            // free_: 1 may still enter, 0 off or already in G
    if (stopped) return;
    if (++nodes % 64 == 0 && std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() > secs) { stopped = true; return; }
    int n = N.size();
    std::vector<char> in(n, 0);
    for (int i = 0; i < n; i++) if (zero(red(G, N[i]))) in[i] = 1;
    // a field of G that was put off: the same G is met in the other branch, nothing is lost by letting it in
    U hi = all(G), none(5, 0);
    Lat T; std::vector<char> any;
    while (true) {
        any = in; for (int i = 0; i < n; i++) any[i] |= free_[i];
        std::vector<char> o = on(any);
        for (int i = 0; i < n; i++) if (in[i] && !o[i]) return;             // a field of G can never be on
        T = G; bool cut = o != any;
        for (int i = 0; i < n; i++) { free_[i] = o[i] && !in[i]; if (free_[i]) add(T, N[i]); }
        if (!cut) break;
    }
    U lo = all(T);
    if (miss(lo, hi) >= best) return;
    double m, e = miss(hi, hi, &m);
    if (e < best && on(in) == in) { best = e; show("FOUND", G, in, e, m); }
    std::string key = code(G); key.append(free_.begin(), free_.end());
    if (!seen.insert(key).second) return;
    int pick = -1; double worst = -1; std::vector<Lat> H(n);
    std::vector<int> fr;
    for (int i = 0; i < n; i++) if (free_[i]) {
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
        if (z >= best) { go(H[fr[j]], free_); return; }                     // it must enter
        double q = std::min(z, miss(lo, all(H[fr[j]]))) + .01 * z;
        if (q > worst) { worst = q; pick = fr[j]; }
        add(pre, N[fr[j]]);
    }
    if (pick < 0) return;
    Lat K = H[pick];
    go(K, free_);
    free_[pick] = 0;
    go(G, free_);
}
int main(int c, char **v) {
    FILE *f = fopen(v[1], "r"); frac = atof(v[2]); secs = atof(v[3]); if (c > 4) best = atof(v[4]);
    if (fscanf(f, "%d", &r) != 1 || r > R) return 1;
    for (int &x : full) if (fscanf(f, "%d", &x) != 1) return 1;
    int n, k;
    auto rd = [&](std::vector<V> &A) { if (fscanf(f, "%d", &n) != 1) exit(1); A.assign(n, V{}); for (auto &a : A) for (int k = 0; k < r; k++) if (fscanf(f, "%lld", &a[k]) != 1) exit(1); std::sort(A.begin(), A.end()); };
    for (int q = 0; q < 5; q++) { rd(C[q]); rd(D[q]); }
    if (fscanf(f, "%d %d", &n, &k) != 2) return 1;
    N.assign(n, V{}); P.assign(n, std::vector<double>(k));
    for (int i = 0; i < n; i++) { for (int z = 0; z < r; z++) if (fscanf(f, "%lld", &N[i][z]) != 1) return 1; for (double &x : P[i]) if (fscanf(f, "%lf", &x) != 1) return 1; }
    if (fscanf(f, "%d", &n) != 1) return 1;
    W.resize(n);
    for (auto &w : W) { if (fscanf(f, "%lf", &w.m) != 1) return 1; for (double &x : w.a) if (fscanf(f, "%lf", &x) != 1) return 1; for (auto &d : w.d) for (double &x : d) if (fscanf(f, "%lf", &x) != 1) return 1; }
    int g = 6;
    for (int a = -g; a <= g; a++) for (int b = -g; b <= g; b++) { int z = g - abs(a) - abs(b); if (z >= 0) { dirs.push_back({a / (double)g, b / (double)g, z / (double)g}); if (z) dirs.push_back({a / (double)g, b / (double)g, -z / (double)g}); } }
    Lat G; U u = all(G);
    double m, e = miss(U(5, 0), u, &m);
    printf("best possible if every pair could be chosen: miss %.3f at log10 m %.1f; no field on: loose %d %d %d %d %d\n", e, m, u[0], u[1], u[2], u[3], u[4]);
    go(G, std::vector<char>(N.size(), 1));
    printf("%s: least miss %.3f, nodes %ld, %.0f s\n", stopped ? "STOPPED (not complete)" : "COMPLETE", best, nodes, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
}
