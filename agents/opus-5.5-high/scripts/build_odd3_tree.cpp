// build-odd3: complete search over sets of neutral values, all conditions at once  (report build-odd3.md)
// A product e is ALLOWED by the set S when minus its charge is in the cone of S (positive numbers) AND in the lattice of S with the sector (whole numbers).  This contains every sign, every U(1) and every finite rule of any order.
// Conditions that need values (they only get worse when values go off): D = 0 with a breaker, matchings of heavy pairs, terms of the hidden force.  Conditions that need values off: forbidden entries, light Higgs.
// Node: S is cut to the values that D = 0 can keep.  Then a needed condition that fails kills the node; a forbidden product still allowed gives a smallest set of values that allows it, and one of them must be off: one branch each, the earlier ones kept on.
// Needed products count as values that are on (their charge is paid by any set that works): with them and the kept values, other values are forced off.
// Input: numbers in the order read below.  Output: the largest sets that meet everything, nodes, and which condition killed.
// Build: g++ -O3 -march=native -o build_odd3_tree build_odd3_tree.cpp ; run: ./build_odd3_tree SECONDS MOST < PROBLEM
#include <algorithm>
#include <bitset>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <string>
#include <vector>
typedef std::bitset<160> B;
typedef long long I;
typedef std::vector<double> D;
typedef std::vector<I> V;
int m, f, r, mm;                                                                // values, plain dimension, whole dimension (sector last, modulo 6)
std::vector<D> P, Ef;
std::vector<V> Z, Ez;
B breaker;
int nE;
// ---- cone: non-negative least squares (Lawson and Hanson) with QR by normal equations on the small passive set
bool cone(const std::vector<const D *> &A, const D &b, std::vector<double> &x) {
    int n = A.size(); x.assign(n, 0);
    std::vector<int> p; std::vector<char> in(n, 0);
    D res = b; double nb = 0; for (double v : b) nb += v * v;
    if (nb < 1e-14) return true;
    for (int it = 0; it < 400; it++) {
        double rr = 0; for (double v : res) rr += v * v;
        if (rr < 1e-13) return true;
        int k = -1; double w = 1e-9;
        for (int j = 0; j < n; j++) if (!in[j]) { double g = 0; for (int c = 0; c < f; c++) g += (*A[j])[c] * res[c]; if (g > w) { w = g; k = j; } }
        if (k < 0) return false;
        in[k] = 1; p.push_back(k);
        while (true) {
            int q = p.size(); std::vector<double> G(q * (q + 1));
            for (int a = 0; a < q; a++) { for (int c = 0; c < q; c++) { double g = 0; for (int d = 0; d < f; d++) g += (*A[p[a]])[d] * (*A[p[c]])[d]; G[a * (q + 1) + c] = g; } double g = 0; for (int d = 0; d < f; d++) g += (*A[p[a]])[d] * b[d]; G[a * (q + 1) + q] = g; }
            bool sing = false;
            for (int a = 0; a < q && !sing; a++) {
                int t = a; for (int c = a + 1; c < q; c++) if (fabs(G[c * (q + 1) + a]) > fabs(G[t * (q + 1) + a])) t = c;
                if (fabs(G[t * (q + 1) + a]) < 1e-11) { sing = true; break; }
                if (t != a) for (int c = 0; c <= q; c++) std::swap(G[a * (q + 1) + c], G[t * (q + 1) + c]);
                for (int c = 0; c < q; c++) if (c != a) { double u = G[c * (q + 1) + a] / G[a * (q + 1) + a]; if (u) for (int e = a; e <= q; e++) G[c * (q + 1) + e] -= u * G[a * (q + 1) + e]; }
            }
            if (sing) { in[p.back()] = 0; p.pop_back(); return false; }
            bool pos = true; double al = 1;
            for (int a = 0; a < q; a++) { double s = G[a * (q + 1) + q] / G[a * (q + 1) + a]; if (s <= 1e-11) { pos = false; double o = x[p[a]]; al = std::min(al, o / (o - s + 1e-300)); } }
            if (pos) { for (int a = 0; a < q; a++) x[p[a]] = G[a * (q + 1) + q] / G[a * (q + 1) + a]; break; }
            for (int a = 0; a < q; a++) { double s = G[a * (q + 1) + q] / G[a * (q + 1) + a]; x[p[a]] += al * (s - x[p[a]]); }
            for (int a = q - 1; a >= 0; a--) if (x[p[a]] <= 1e-11) { x[p[a]] = 0; in[p[a]] = 0; p.erase(p.begin() + a); }
            if (p.empty()) break;
        }
        res = b; for (int a : p) for (int c = 0; c < f; c++) res[c] -= x[a] * (*A[a])[c];
    }
    return false;
}
// ---- lattice
struct Lat { std::vector<V> b; std::vector<int> p; };
static I fl(I a, I b) { I q = a / b; return q - ((a % b) && ((a < 0) != (b < 0))); }
bool inside(const Lat &G, V v) {
    size_t i = 0;
    for (int c = 0; c < r; c++) {
        while (i < G.b.size() && G.p[i] < c) i++;
        if (!v[c]) continue;
        if (i == G.b.size() || G.p[i] > c || v[c] % G.b[i][c]) return false;
        I q = v[c] / G.b[i][c]; for (int k = c; k < r; k++) v[k] -= q * G.b[i][k];
    }
    return true;
}
void put(Lat &G, V v) {
    size_t i = 0;
    for (int c = 0; c < r; c++) {
        while (i < G.b.size() && G.p[i] < c) i++;
        if (!v[c]) continue;
        if (i == G.b.size() || G.p[i] > c) { if (v[c] < 0) for (I &x : v) x = -x; G.b.insert(G.b.begin() + i, v); G.p.insert(G.p.begin() + i, c); break; }
        V &w = G.b[i];
        while (v[c]) { I q = fl(w[c], v[c]); for (int k = c; k < r; k++) w[k] -= q * v[k]; std::swap(w, v); }
        if (w[c] < 0) for (I &x : w) x = -x;
        for (int k = c + 1; k < r; k++) if (std::llabs(w[k]) > (1LL << 40)) { fprintf(stderr, "big numbers\n"); exit(2); }
    }
    for (size_t j = 0; j < G.b.size(); j++) for (size_t l = 0; l < j; l++) { I q = fl(G.b[l][G.p[j]], G.b[j][G.p[j]]); if (q) for (int k = 0; k < r; k++) G.b[l][k] -= q * G.b[j][k]; }
}
Lat lattice(const B &S) { Lat G; V v(r, 0); v[r - 1] = 6; put(G, v); for (int i = 0; i < mm; i++) if (S[i] && !inside(G, Z[i])) put(G, Z[i]); return G; }
// ---- allowed products, with memory of sets that allow and sets that do not
struct Mem { std::vector<B> yes, no; };
std::vector<Mem> memo;
bool sub(const B &a, const B &b) { return (a & ~b).none(); }
B conesup(const B &S, const D &b, bool &ok, const D *extra = 0) {
    std::vector<const D *> A; std::vector<int> id;
    for (int i = 0; i < mm; i++) if (S[i]) { A.push_back(&P[i]); id.push_back(i); }
    if (extra) A.push_back(extra);
    std::vector<double> x; ok = cone(A, b, x);
    B s; if (ok) for (size_t i = 0; i < id.size(); i++) if (x[i] > 1e-9) s[id[i]] = 1;
    return s;
}
bool raw(int e, const B &S, const Lat &G) { if (!inside(G, Ez[e])) return false; bool ok; conesup(S, Ef[e], ok); return ok; }   // the input is minus the charge
bool allowed(int e, const B &S, const Lat &G) {
    auto &M = memo[e];
    for (auto &c : M.yes) if (sub(c, S)) return true;
    for (auto &c : M.no) if (sub(S, c)) return false;
    bool a = raw(e, S, G);
    if (a) {
        bool ok; B c = conesup(S, Ef[e], ok);                               // then values are added until the lattice holds it
        for (int i = 0; i < mm && !inside(lattice(c), Ez[e]); i++) if (S[i]) c[i] = 1;
        for (int i = 0; i < mm; i++) if (c[i]) { B d = c; d[i] = 0; if (raw(e, d, lattice(d))) c = d; }
        M.yes.push_back(c);
    } else { if (M.no.size() > 200) M.no.erase(M.no.begin()); M.no.push_back(S); }
    return a;
}
struct Match { int nx, ny, need; std::vector<int> e; std::string name; };   // need < 0: at most -need - 1 pairs may be matched
std::vector<Match> W;
std::vector<int> ban;
struct Any { std::vector<std::vector<int>> v; std::string name; };          // one of the lists, whole
std::vector<Any> any;
int match(const Match &w, const B &S, const Lat &G, std::vector<int> *used = 0) {
    std::vector<int> mate(w.ny, -1); int n = 0;
    for (int i = 0; i < w.nx; i++) {
        std::vector<char> seen(w.ny, 0);
        std::vector<std::pair<int, int>> st;
        auto go = [&](auto &&self, int a) -> bool { for (int b = 0; b < w.ny; b++) if (!seen[b] && allowed(w.e[a * w.ny + b], S, G)) { seen[b] = 1; if (mate[b] < 0 || self(self, mate[b])) { mate[b] = a; return true; } } return false; };
        n += go(go, i);
    }
    if (used) { used->clear(); for (int b = 0; b < w.ny; b++) if (mate[b] >= 0) used->push_back(w.e[mate[b] * w.ny + b]); }
    return n;
}
D anom; std::vector<B> flats;
bool flat(B &S) {                                                           // values that a solution of D = 0 can have on, and the breaker
    B u; bool have = false;
    for (auto &c : flats) if (sub(c, S)) { u |= c; have = true; }
    bool ok; D b(f); 
    if (!have) { B c = conesup(S, anom, ok); if (!ok) return false; u |= c; flats.push_back(c); }
    B base = u; D t(f); for (int c = 0; c < f; c++) t[c] = -anom[c];
    for (int i = 0; i < m; i++) if (S[i] && !u[i]) {
        for (int c = 0; c < f; c++) b[c] = -P[i][c];
        B c = conesup(S, b, ok, &t);
        if (ok) { c[i] = 1; c |= base; u |= c; if (flats.size() < 4000) flats.push_back(c); }
    }
    S = u;
    return (S & breaker).any();
}
long nodes = 0, leaves = 0, most; double secs; bool stopped = false;
std::map<std::string, long> dead;
std::vector<B> found;
auto t0 = std::chrono::steady_clock::now();
const char *needs(const B &S, const Lat &G) {                               // first needed condition that fails
    for (auto &a : any) { bool ok = false; for (auto &l : a.v) { bool g = true; for (int e : l) g = g && allowed(e, S, G); if (g) { ok = true; break; } } if (!ok) return a.name.c_str(); }
    for (auto &w : W) if (w.need > 0 && match(w, S, G) < w.need) return w.name.c_str();
    return 0;
}
B need;                                                                     // the needed products themselves: minus their charge is paid by any set that works, so they count as values that are on
const char *lives(B &S, const B &keep) {
    B k = keep | need; Lat Gk = lattice(k);
    for (int e : ban) if (allowed(e, k, Gk)) return "kept values and needed masses allow a forbidden mass";
    for (int i = 0; i < m; i++) if (S[i] && !keep[i]) {                     // a value that would do the same must be off
        B c = k; c[i] = 1; Lat Gc = lattice(c);
        for (int e : ban) if (allowed(e, c, Gc)) { S[i] = 0; break; }
    }
    if (!flat(S)) return "D = 0 with a breaker";
    if (!sub(keep, S)) return "a kept value has no D = 0";
    return needs(S, lattice(S));
}
void go(const B &S, B keep) {                                               // S has passed lives()
    if (stopped) return;
    if (++nodes % 16 == 0 && std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() > secs) { stopped = true; return; }
    Lat G = lattice(S);
    std::map<int, B> child;                                                 // S without value i, already cut; those that die force i on
    auto alive = [&](int i) { if (keep[i]) return false; if (child.count(i)) return true; B s = S; s[i] = 0; if (const char *c = lives(s, keep)) { dead[c]++; keep[i] = 1; return false; } child[i] = s; return true; };
    B best; size_t size = 1000;
    auto offer = [&](const B &c) { size_t n = 0; for (int i = 0; i < m; i++) if (c[i] && alive(i)) n++; if (n < size) { size = n; best = c; } };
    for (int e : ban) if (size && allowed(e, S, G)) { auto y = memo[e].yes; int k = 0; for (auto &c : y) if (size && sub(c, S) && k++ < 4) offer(c); }
    if (size == 1000) for (auto &w : W) if (w.need < 0) {
        std::vector<int> u; int n = match(w, S, G, &u);
        if (n < -w.need) continue;
        B c; for (int e : u) for (auto &y : memo[e].yes) if (sub(y, S)) { c |= y; break; }
        for (int i = 0; i < m; i++) if (c[i]) { B d = c; d[i] = 0; if (match(w, d, lattice(d)) >= -w.need) c = d; }
        offer(c);
    }
    if (size == 1000) { leaves++; if ((long)found.size() < most) found.push_back(S); else stopped = true; return; }
    if (!size) { dead["values that cannot go allow a forbidden mass"]++; return; }
    for (int i = 0; i < m; i++) if (best[i] && !keep[i]) {
        B s = S; s[i] = 0;
        if (const char *c = lives(s, keep)) dead[c]++; else go(s, keep);
        keep[i] = 1;
    }
}
int main(int, char **av) {
    secs = atof(av[1]); most = atol(av[2]);
    int nb, nw, na;
    auto I_ = [] { int x; if (scanf("%d", &x) != 1) exit(3); return x; };
    auto F_ = [] { double x; if (scanf("%lf", &x) != 1) exit(3); return x; };
    m = I_(); f = I_(); r = I_(); nE = I_();
    auto readD = [&] { D v(f); for (double &x : v) x = F_(); return v; };
    auto readV = [&] { V v(r); for (I &x : v) x = I_(); return v; };
    for (int i = 0; i < m; i++) { P.push_back(readD()); Z.push_back(readV()); if (I_()) breaker[i] = 1; }
    for (int i = 0; i < nE; i++) { Ef.push_back(readD()); Ez.push_back(readV()); }
    memo.resize(nE); anom = readD(); mm = m;
    for (int n = I_(); n--;) { P.push_back(readD()); Z.push_back(readV()); need[mm++] = 1; }
    auto name = [] { char c[64]; if (scanf("%63s", c) != 1) exit(3); return std::string(c); };
    nb = I_(); for (int i = 0; i < nb; i++) ban.push_back(I_());
    nw = I_(); for (int i = 0; i < nw; i++) { Match w; w.name = name(); w.nx = I_(); w.ny = I_(); w.need = I_(); for (int k = 0; k < w.nx * w.ny; k++) w.e.push_back(I_()); W.push_back(w); }
    na = I_(); for (int i = 0; i < na; i++) { Any a; a.name = name(); int n = I_(); while (n--) { int k = I_(); std::vector<int> l; while (k--) l.push_back(I_()); a.v.push_back(l); } any.push_back(a); }
    B S; for (int i = 0; i < m; i++) S[i] = 1;
    if (const char *c = lives(S, B())) { dead[std::string("with every value on: ") + c]++; nodes = 1; } else go(S, B());
    printf("%s nodes %ld leaves %ld\n", stopped ? "STOPPED" : "complete", nodes, leaves);
    for (auto &[k, n] : dead) printf("dead %s : %ld\n", k.c_str(), n);
    for (auto &s : found) { printf("set"); for (int i = 0; i < m; i++) if (s[i]) printf(" %d", i); puts(""); }
}
