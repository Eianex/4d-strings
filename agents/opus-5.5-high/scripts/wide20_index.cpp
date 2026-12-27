// Net index of the A2^3 class for random models of one lattice case (task wide-20): the parts of a2cubed_wide_index.cs and of the quark filter of
// wide2_index.cs that a random sample needs, written again in C++ for a machine without a C# compiler. Same formulas, same input file (a2cubed_wide_blocks.py).
// Build: g++ -O3 -march=native -std=c++17 -o OUT FILE
// Run:   OUT test CASE.txt MODELS.txt OUT.txt        net charges of given (h, s) times 432, one model a line
//        OUT draw CASE.txt OUT.jsonl SEED COUNT SECONDS [S [full]]   random tuples with a frame, uniform; every three-family reading with S helper units is written;
//                                                    full: without the quark filter (control)
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <map>
#include <memory>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>
using namespace std;
typedef vector<double> V;
typedef vector<V> M2;
typedef long long ll;
static void die(const string& s) { fprintf(stderr, "ERROR %s\n", s.c_str()); exit(1); }
static const double EPS = 1e-6;
static const int U = 1296;
struct Cx {
    double r = 0, i = 0;
    Cx() {}
    Cx(double a, double b) : r(a), i(b) {}
    static Cx E(double x) { x *= 2 * M_PI; return Cx(cos(x), sin(x)); }
};
static inline Cx operator*(Cx a, Cx b) { return Cx(a.r * b.r - a.i * b.i, a.r * b.i + a.i * b.r); }
static inline Cx operator*(Cx a, double b) { return Cx(a.r * b, a.i * b); }
static inline Cx operator+(Cx a, Cx b) { return Cx(a.r + b.r, a.i + b.i); }
typedef vector<Cx> CV;

struct Row {
    int n = 0;
    vector<int> norm, chk, glue, least;
    vector<ll> syn;
    V x, w, s, v;
};
struct Part {
    V h, s;
    Row e0[2][5], e1[5];
    map<string, Row> cut;
};
struct Frame { V a, b, w, ag, bg, wg; int f; vector<array<int, 4>> lab; };

// ------------------------------------------------------------------ lattice
static map<string, M2> D;
static int n, B, kinds[12], off[13], nuIdx[22];
static double detI, K, G[22][22], chi[22];
static M2 R, code, fixd, roots, F, FG;
static vector<char> rootFix;
static vector<vector<int>> orbits;
static vector<char> type;
static M2 pts[3];
static vector<int> ptc[3];
static V ptn[3], outN[12];
static M2 outPts[12];
static const double BOUND[3] = {8, 12, 12};
static const int HALF[5][2] = {{0, 0}, {1, 0}, {0, 1}, {1, 1}, {2, 1}};
static int KindId(int k) { return k == 8 ? 0 : k == 6 ? 1 : 2; }
static V Low(const V& x) { V y(22, 0.0); for (int j = 0; j < 22; j++) if (x[j] != 0) for (int i = 0; i < 22; i++) y[i] += G[i][j] * x[j]; return y; }
static inline double Dot(const V& a, const V& b) { double t = 0; for (int i = 0; i < 22; i++) t += a[i] * b[i]; return t; }
static double Norm(const double* x, int d, int at) { double t = 0; for (int i = 0; i < d; i++) { double u = 0; for (int j = 0; j < d; j++) u += G[at + i][at + j] * x[j]; t += u * x[i]; } return t; }
static bool IsFix(const V& x) { for (int i = 0; i < 22; i++) if (fabs(x[i] - x[nuIdx[i]]) > 1e-6) return false; return true; }
static bool Int(double x) { return fabs(x - round(x)) < 1e-5; }
static int Mod3(double x) { double y = round(x); if (fabs(x - y) > 1e-4) die("class"); int k = (int)((ll)y % 3); return k < 0 ? k + 3 : k; }

static void Read(const char* file) {
    ifstream f(file);
    string name;
    int r, c;
    while (f >> name >> r >> c) { M2 m(r, V(c)); for (auto& row : m) for (auto& x : row) f >> x; if (!f) die("input"); D[name] = move(m); }
    n = (int)D["n_det"][0][0]; detI = D["n_det"][0][1]; K = pow(2, n / 2.0) / sqrt(detI);
    B = D["kinds"][0].size(); off[0] = 0;
    for (int i = 0; i < B; i++) { kinds[i] = (int)D["kinds"][0][i]; off[i + 1] = off[i] + kinds[i]; }
    for (int i = 0; i < 22; i++) for (int j = 0; j < 22; j++) { G[i][j] = D["gram"][i][j]; if (D["nu"][i][j] == 1) nuIdx[i] = j; }
    for (int i = 0; i < 22; i++) chi[i] = D["chi"][0][i];
    R = D["R"]; code = D["code"]; fixd = D["fixed"]; roots = D["roots"]; F = D["F"];
    for (auto& x : F) FG.push_back(Low(x));
    for (auto& x : roots) rootFix.push_back(IsFix(x));
    for (int k : {8, 6, 2}) {
        int id = KindId(k), at = -1;
        for (int i = B - 1; i >= 0; i--) if (kinds[i] == k) at = i;
        if (at < 0) continue;
        M2& m = D["points" + to_string(k)];
        vector<pair<double, int>> o;
        for (size_t i = 0; i < m.size(); i++) o.push_back({Norm(m[i].data(), k, off[at]), (int)i});
        stable_sort(o.begin(), o.end(), [](auto& a, auto& b) { return a.first < b.first; });
        for (auto& p : o) { pts[id].push_back(V(m[p.second].begin(), m[p.second].begin() + k)); ptc[id].push_back((int)m[p.second][k]); ptn[id].push_back(p.first); }
    }
    for (int i = 0; D.count("orbit" + to_string(i)); i++) { vector<int> o; for (double x : D["orbit" + to_string(i)][0]) o.push_back((int)x); orbits.push_back(o); }
    for (size_t o = 0; o < orbits.size(); o++) {
        type.push_back(orbits[o].size() == 2 ? 's' : D["sign"][0][orbits[o][0]] < 0 ? 'o' : 'f');
        if (type[o] == 'o') { outPts[o] = D["outer" + to_string(o)]; for (auto& x : outPts[o]) outN[o].push_back(Norm(x.data(), x.size(), off[orbits[o][0]])); }
    }
}

// ------------------------------------------------------------------ short vectors of cosets
static unordered_map<string, shared_ptr<Row>> c0[12], c1[12];
static string Key(const V& a) { string s; for (double x : a) { ll k = llround(x * 1e6); s.append((char*)&k, 8); } return s; }
static V Greedy(V t, int at, const M2& v, const V& vn, const function<bool(int)>& use) {
    int d = t.size();
    double best = Norm(t.data(), d, at);
    V y(d), kb;
    while (true) {
        bool got = false;
        for (size_t i = 0; i < v.size(); i++) {
            if (vn[i] > 2.1) { if (use) break; continue; }
            if (vn[i] < 1e-9 || (use && !use(i))) continue;
            for (int j = 0; j < d; j++) y[j] = t[j] + v[i][j];
            double m = Norm(y.data(), d, at);
            if (m < best - 1e-9) { best = m; kb = y; got = true; }
        }
        if (!got) return t;
        t = kb;
    }
}
static V Reduce(const V& a, int id, int at) { return Greedy(a, at, pts[id], ptn[id], [&](int i) { return ptc[id][i] == 0 && ptn[id][i] > 1.9; }); }
static int Form(int b) { return kinds[b] == 6 ? 4 : kinds[b] == 2 ? 2 : 0; }
static V Gen(int k) { if (k == 8) return V(8, 0.0); int id = KindId(k); for (size_t i = 0; i < ptc[id].size(); i++) if (ptc[id][i] == 1) return pts[id][i]; die("gen"); return V(); }
static double With(const V& w, int at, const V& full) { double t = 0; for (size_t i = 0; i < w.size(); i++) for (size_t j = 0; j < w.size(); j++) t += w[i] * G[at + i][at + j] * full[at + j]; return t; }
static int Units(double m) { double u = round(m * U); if (fabs(m * U - u) > 1e-3) die("norm"); return (int)u; }
static shared_ptr<Row> Sorted(const vector<int>& nn, const vector<ll>& ss, const V& xx, int d, int checks) {
    vector<int> o(nn.size());
    for (size_t i = 0; i < o.size(); i++) o[i] = i;
    stable_sort(o.begin(), o.end(), [&](int a, int b) { return nn[a] < nn[b]; });
    auto v = make_shared<Row>();
    v->n = o.size();
    for (int i : o) { v->norm.push_back(nn[i]); v->syn.push_back(ss[i]); int q = 0; for (int c = 0; c < checks; c++) q = 3 * q + (int)((ss[i] >> (5 * c)) & 31) % 3; v->chk.push_back(q); for (int j = 0; j < d; j++) v->x.push_back(xx[(size_t)i * d + j]); }
    return v;
}
static shared_ptr<Row> Coset0(int b, const V& a) {
    string key = Key(a);
    auto it = c0[b].find(key);
    if (it != c0[b].end()) return it->second;
    int id = KindId(kinds[b]), at = off[b], d = kinds[b];
    V t = Reduce(a, id, at), w = Gen(d), y(d), xx;
    double need = pow(sqrt(2.0) + sqrt(max(0.0, Norm(t.data(), d, at))), 2);
    if (need > BOUND[id] + EPS) die("shift not reduced");
    ll syn[3] = {0, 0, 0};
    for (int c = 0; c < 3; c++) {
        for (size_t r = 0; r < code.size(); r++) syn[c] += (ll)((c * (int)code[r][b] * Form(b)) % 3) << (5 * r);
        for (int i = 0; i < 3; i++) syn[c] += (ll)Mod3(-3 * c * With(w, at, R[i])) << (5 * (code.size() + i));
    }
    vector<int> nn;
    vector<ll> ss;
    for (size_t i = 0; i < pts[id].size() && ptn[id][i] <= need + EPS; i++) {
        for (int j = 0; j < d; j++) y[j] = t[j] + pts[id][i][j];
        double m = Norm(y.data(), d, at);
        if (m > 2 + EPS) continue;
        nn.push_back(Units(m)); ss.push_back(syn[ptc[id][i]]); xx.insert(xx.end(), y.begin(), y.end());
    }
    if (c0[b].size() > 3000) c0[b].clear();
    return c0[b][key] = Sorted(nn, ss, xx, d, code.size());
}
static shared_ptr<Row> Coset1(int o, const V& a, double bound) {
    string key = Key(a);
    auto it = c1[o].find(key);
    if (it != c1[o].end()) return it->second;
    int b = orbits[o][0], id = KindId(kinds[b]), at = off[b], d = kinds[b];
    double f = type[o] == 's' ? 2 : 1, lim = BOUND[id];
    const M2* P = &pts[id];
    const V* N = &ptn[id];
    bool cls = true;
    V t;
    if (type[o] == 'f') t = Reduce(a, id, at);
    else if (type[o] == 's') { V z = a; for (auto& x : z) x *= 2; t = Reduce(z, id, at); for (auto& x : t) x /= 2; }
    else { P = &outPts[o]; N = &outN[o]; cls = false; lim = 6; t = Greedy(a, at, *P, *N, nullptr); }
    double need = f * pow(sqrt(bound) + sqrt(max(0.0, f * Norm(t.data(), d, at))), 2);
    if (need > lim + EPS) die("shift not reduced (projected)");
    V w = Gen(d), y(d), xx;
    ll syn[3] = {0, 0, 0};
    for (int c = 0; c < 3; c++) {
        for (size_t r = 0; r < fixd.size(); r++) syn[c] += (ll)((c * (int)fixd[r][b] * Form(b)) % 3) << (5 * r);
        if (cls) syn[c] += (ll)Mod3(-3 * c * With(w, at, R[2])) << (5 * fixd.size());
    }
    vector<int> nn;
    vector<ll> ss;
    for (size_t i = 0; i < P->size(); i++) {
        if ((*N)[i] > need + EPS) { if (cls) break; continue; }
        for (int j = 0; j < d; j++) y[j] = t[j] + (*P)[i][j] / f;
        double m = f * Norm(y.data(), d, at);
        if (m > bound + EPS) continue;
        nn.push_back(Units(m)); ss.push_back(cls ? syn[ptc[id][i]] : 0); xx.insert(xx.end(), y.begin(), y.end());
    }
    if (c1[o].size() > 4000) c1[o].clear();
    return c1[o][key] = Sorted(nn, ss, xx, d, fixd.size());
}
static void Fill(Row& r, const Row& v, int b, const V& gw, const V& gs, const V& gv, double f) {
    r.n = v.n; r.norm = v.norm; r.syn = v.syn; r.chk = v.chk; r.x = v.x; r.w.resize(v.n); r.s.resize(v.n); r.v.resize(v.n);
    int d = kinds[b], at = off[b];
    for (int i = 0; i < v.n; i++) {
        double x = 0, y = 0, z = 0;
        for (int j = 0; j < d; j++) { double c = v.x[(size_t)i * d + j]; x += c * gw[at + j]; y += c * gs[at + j]; z += c * gv[at + j]; }
        r.w[i] = f * x; r.s[i] = f * y; r.v[i] = f * z;
    }
}
static shared_ptr<Part> MakePart(int o, const V& h, const V& s) {
    auto p = make_shared<Part>();
    p->h = h; p->s = s;
    V W(22, 0.0), S(22, 0.0), Z(22, 0.0);
    for (int b : orbits[o]) for (int i = off[b]; i < off[b + 1]; i++) { W[i] = 4 * h[i] + 2 * chi[i]; S[i] = 4 * s[i]; Z[i] = 3 * h[i] + chi[i]; }
    V gw = Low(W), gs = Low(S), gv = Low(Z);
    for (int g = 0; g < 5; g++) {
        int j = HALF[g][0], k = HALF[g][1];
        for (size_t m = 0; m < orbits[o].size(); m++) {
            int b = orbits[o][m];
            V a(kinds[b]);
            for (size_t i = 0; i < a.size(); i++) a[i] = j * W[off[b] + i] + k * S[off[b] + i];
            Fill(p->e0[m][g], *Coset0(b, a), b, gw, gs, gv, 1);
            if (m > 0) continue;
            for (size_t i = 0; i < a.size(); i++) a[i] += Z[off[b] + i];
            Fill(p->e1[g], *Coset1(o, a, 2 - n / 8.0), b, gw, gs, gv, type[o] == 's' ? 2 : 1);
        }
    }
    return p;
}

// ------------------------------------------------------------------ coefficient tables
static Cx RHO1[3][3], RHO3[27][27];
static CV T1(3), T3(27), PL[3][3];
static Cx MU1, MU;
static const int Q3[3] = {0, 1, 1};
static CV Mul(bool three, const CV& v) { int d = v.size(); CV o(d); for (int i = 0; i < d; i++) { Cx a; for (int j = 0; j < d; j++) a = a + (three ? RHO3[i][j] : RHO1[i][j]) * v[j]; o[i] = a; } return o; }
static CV Scale(CV v, Cx c) { for (auto& x : v) x = x * c; return v; }
static CV Had(const CV& v, const CV& t) { CV o(v.size()); for (size_t i = 0; i < v.size(); i++) o[i] = v[i] * t[i]; return o; }
static double Dist(const CV& a, const CV& b) { if (a.size() != b.size()) die("sizes"); double m = 0; for (size_t i = 0; i < a.size(); i++) m = max(m, fabs(a[i].r - b[i].r) + fabs(a[i].i - b[i].i)); return m; }
static Cx Mu(bool three, const CV& t) {
    for (double sg : {1.0, -1.0}) {
        Cx mu(0, sg);
        double worst = 0;
        for (size_t c = 0; c < t.size(); c++) {
            CV v(t.size());
            v[c] = Cx(1, 0);
            CV a = v;
            for (int i = 0; i < 3; i++) a = Scale(Mul(three, Had(a, t)), mu);
            worst = max(worst, Dist(a, Scale(Mul(three, Scale(Mul(three, v), mu)), mu)));
        }
        if (worst < EPS) return mu;
    }
    die("multiplier");
    return Cx();
}
static void PutPlane(int a, int b, const CV& v, vector<pair<int, int>>& todo) {
    a = ((a % 3) + 3) % 3; b = ((b % 3) + 3) % 3;
    if (!PL[a][b].empty()) { if (Dist(PL[a][b], v) > EPS) die("plane"); } else { PL[a][b] = v; todo.push_back({a, b}); }
}
static void Constants() {
    for (int c = 0; c < 3; c++) { T1[c] = Cx::E(Q3[c] / 3.0); for (int d = 0; d < 3; d++) RHO1[d][c] = Cx::E(-2.0 * c * d / 3) * (1 / sqrt(3.0)); }
    for (int i = 0; i < 27; i++) { T3[i] = T1[i / 9] * T1[i / 3 % 3] * T1[i % 3]; for (int j = 0; j < 27; j++) RHO3[i][j] = RHO1[i / 9][j / 9] * RHO1[i / 3 % 3][j / 3 % 3] * RHO1[i % 3][j % 3]; }
    MU1 = Mu(false, T1); MU = Mu(true, T3);
    vector<pair<int, int>> todo;
    for (int b = 1; b < 3; b++) PutPlane(0, b, CV{Cx(0, 2 * sin(2 * M_PI * b / 3)), Cx(), Cx()}, todo);
    for (size_t i = 0; i < todo.size(); i++) { auto q = todo[i]; CV v = PL[q.first][q.second]; PutPlane(q.first, q.first + q.second, Had(v, T1), todo); PutPlane(q.second, -q.first, Scale(Mul(false, v), MU1), todo); }
}
static const double ANG[3][3] = {{4 / 6.0, 4 / 6.0, -8 / 6.0}, {-4 / 6.0, 4 / 6.0, 0}, {3 / 6.0, 3 / 6.0, -1.0}};
static const int PA[3] = {-1, 1, 0}, PB[3] = {1, 1, -2};
static int Fl(int a) { return a >= 0 ? a / 3 : -((2 - a) / 3); }
static int Id(int a, int b, int c) { return 9 * c + 3 * a + b; }
typedef array<vector<CV>, 3> Tab;
typedef array<int, 3> I3;
static double Snap(double x) { return round(x * 1296) / 1296; }
static vector<CV> Solve(const double la[3][3], const double ll_[3][3], const double ax[3], double sc, int kappa) {
    vector<CV> T(324);
    vector<array<int, 6>> todo;
    double worst = 0, n16 = n / 16.0;
    I3 zero = {0, 0, 0};
    Cx sign = Cx::E(sc) * -1.0;
    auto put = [&](I3 u1, I3 m1, I3 u2, I3 m2, CV v) {
        int ma[3] = {Fl(u1[0]) + m1[0], Fl(u1[1]) + m1[1], m1[2]}, mb[3] = {Fl(u2[0]) + m2[0], Fl(u2[1]) + m2[1], m2[2]};
        int a[3] = {u1[0] - 3 * Fl(u1[0]), u1[1] - 3 * Fl(u1[1]), u1[2]}, b[3] = {u2[0] - 3 * Fl(u2[0]), u2[1] - 3 * Fl(u2[1]), u2[2]};
        double ph = 0;
        for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) ph += a[i] * la[j][i] * mb[j] - ma[i] * la[i][j] * b[j] + ma[i] * ll_[i][j] * mb[j];
        v = Scale(move(v), Cx::E(ph / 2));
        int key = Id(a[0], a[1], a[2]) * 18 + Id(b[0], b[1], b[2]);
        if (!T[key].empty()) worst = max(worst, Dist(T[key], v)); else { T[key] = move(v); todo.push_back({a[0], a[1], a[2], b[0], b[1], b[2]}); }
    };
    for (int j = 0; j < 3; j++) for (int k = 0; k < 3; k++) for (int c = 0; c < 2; c++) {
        Cx r(1, 0);
        for (int i = 0; i < 3; i++) r = r * Cx(0, 2 * sin(M_PI * (j * ANG[0][i] + k * ANG[1][i] + c * ANG[2][i])));
        CV v(c == 0 ? 27 : 3);
        v[0] = r;
        put({0, 0, 0}, zero, {j, k, c}, zero, v);
    }
    for (int m = 1; m < 3; m++) {
        const CV* f[3];
        for (int i = 0; i < 3; i++) f[i] = &PL[(PA[i] + 3) % 3][((m * PB[i]) % 3 + 3) % 3];
        Cx ph = Cx::E(m * kappa / 3.0);
        CV v(27);
        for (int i = 0; i < 27; i++) v[i] = (*f[0])[i / 9] * (*f[1])[i / 3 % 3] * (*f[2])[i % 3] * ph;
        put({0, 1, 0}, zero, {m, 0, 0}, zero, v);
        put({0, 1, 0}, zero, {m, 0, 1}, zero, Scale(*f[2], (*f[0])[0] * (*f[1])[0] * ph * sign));
    }
    CV Q2(3);
    for (int i = 0; i < 3; i++) Q2[i] = Cx::E(2 * Q3[i] / 3.0);
    for (size_t at = 0; at < todo.size(); at++) {
        auto u = todo[at];
        I3 x = {u[0], u[1], u[2]}, y = {u[3], u[4], u[5]}, xy = {x[0] + y[0], x[1] + y[1], x[2] + y[2]}, mx = {-x[0], -x[1], -x[2]};
        CV v = T[Id(x[0], x[1], x[2]) * 18 + Id(y[0], y[1], y[2])];
        double yax = 0, xax = 0;
        for (int i = 0; i < 3; i++) { yax += y[i] * ax[i]; xax += x[i] * ax[i]; }
        if (x[2] == 0) {
            put(x, zero, xy, zero, Had(v, y[2] == 0 ? T3 : T1));
            if (y[2] == 0) put(y, zero, mx, zero, Scale(Mul(true, v), MU)); else put(y, zero, mx, zero, Scale(Mul(false, v), MU * (K * sqrt(3.0))));
        } else if (y[2] == 0) {
            put(x, zero, xy, zero, Scale(v, Cx::E(n16)));
            put(y, zero, {-x[0], -x[1], 1}, {0, 0, -1}, Scale(Mul(false, v), MU * (sqrt(3.0) / (3 * K)) * Cx::E(yax / 2)));
        } else put(x, zero, {x[0] + y[0], x[1] + y[1], 0}, {0, 0, 1}, Scale(Had(v, Q2), Cx::E(n16 - xax / 2)));
    }
    if (todo.size() != 324 || worst > EPS) die("closure");
    return T;
}
static unordered_map<string, shared_ptr<Tab>> tabs;
static long solved;
static shared_ptr<Tab> Tables3(double la[3][3], double lq[3][3], double ax[3], double sc) {
    string key;
    auto q = [&](double x, int m) { double y = round(x * 1296); if (fabs(x * 1296 - y) > 1e-2) die("grid"); ll k = (ll)y % (1296 * m); if (k < 0) k += 1296 * m; int z = k; key.append((char*)&z, 4); };
    for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) { q(la[i][j], 2); q(lq[i][j], 2); }
    for (int i = 0; i < 3; i++) q(ax[i], 2);
    q(sc, 1);
    auto it = tabs.find(key);
    if (it != tabs.end()) return it->second;
    for (int i = 0; i < 3; i++) { ax[i] = Snap(ax[i]); for (int j = 0; j < 3; j++) { la[i][j] = Snap(la[i][j]); lq[i][j] = Snap(lq[i][j]); } }
    auto r = make_shared<Tab>();
    for (int k = 0; k < 3; k++) (*r)[k] = Solve(la, lq, ax, sc, k);
    if (tabs.size() > 1500) tabs.clear();
    solved++;
    return tabs[key] = r;
}

// ------------------------------------------------------------------ net spectrum
static M2 P, Q;                                  // charges
static vector<array<double, 3>> N, QN;           // net numbers for the three torsions
static bool trivial, quarks;
static int side = 1, weakLabel = 1, qco, qwo;
static V qa, qb, qw, cur(22, 0.0), hh, ss, rnd;
static string qkey;
static Row* rows[12];
static int rb[12], rb2[12], depth_, target, e, rowsN, states, ADD[81][81], least[13][81];
static double weightF;
static const CV *tabG[3][9], *tabH[3][9];
static Cx c00[9], c01[9];
static void Digits() { for (int a = 0; a < 81; a++) for (int b = 0; b < 81; b++) { int r = 0, m = 1, x = a, y = b; for (int i = 0; i < 4; i++) { r += m * ((x + y) % 3); x /= 3; y /= 3; m *= 3; } ADD[a][b] = r; } }
static void Suffix() {
    states = 1;
    for (int i = 0; i < rowsN; i++) states *= 3;
    if (states > 81) die("states");
    for (int q = 0; q < states; q++) least[depth_][q] = q == 0 ? 0 : 1 << 28;
    for (int i = depth_ - 1; i >= 0; i--) {
        Row& r = *rows[i];
        if (r.glue.empty()) for (int k = 0; k < r.n; k++) if (find(r.glue.begin(), r.glue.end(), r.chk[k]) == r.glue.end()) { r.glue.push_back(r.chk[k]); r.least.push_back(r.norm[k]); }
        for (int q = 0; q < states; q++) { int m = 1 << 28; for (size_t c = 0; c < r.glue.size(); c++) m = min(m, r.least[c] + least[i + 1][ADD[q][r.glue[c]]]); least[i][q] = m; }
    }
}
static bool Check(ll s, int cnt) { for (int i = 0; i < cnt; i++) if (((s >> (5 * i)) & 31) % 3) return false; return true; }
static void Leaf(ll syn, double w, double s, double v) {
    if (!Check(syn, rowsN)) return;
    array<double, 3> tot;
    double im = 0;
    Cx ew = Cx::E(w), es = Cx::E(s), one(1, 0), pw[3] = {one, ew, ew * ew}, ps[3] = {one, es, es * es};
    int d1 = (int)((syn >> (5 * rowsN)) & 31) % 3;
    if (e == 0) {
        int d2 = (int)((syn >> (5 * rowsN + 5)) & 31) % 3, d3 = (int)((syn >> (5 * rowsN + 10)) & 31) % 3, id = 9 * d1 + 3 * d2 + d3;
        Cx ev = Cx::E(v);
        bool fx = IsFix(cur);
        for (int q = 0; q < 3; q++) {
            Cx t;
            for (int k = 0; k < 9; k++) { Cx f = pw[k / 3] * ps[k % 3]; t = t + (*tabG[q][k])[id] * f * c00[k]; if (fx) t = t + (*tabH[q][k])[d3] * f * ev * c01[k]; }
            tot[q] = t.r / 18; im = max(im, fabs(t.i));
        }
    } else for (int q = 0; q < 3; q++) {
        Cx t;
        for (int k = 0; k < 9; k++) t = t + (*tabG[q][k])[d1] * pw[k / 3] * ps[k % 3] * c00[k];
        tot[q] = t.r / 9; im = max(im, fabs(t.i));
    }
    if (im > 1e-4) die("complex index");
    for (int q = 0; q < 3; q++) { double t = tot[q] * (e == 1 ? 1 : 2); if (fabs(t - round(t)) > 1e-4) die("index not integer"); tot[q] *= weightF; }
    if (fabs(tot[0]) + fabs(tot[1]) + fabs(tot[2]) < 1e-6) return;
    V p = cur;
    if (e == 1) for (auto& o : orbits) if (o.size() == 2) for (int j = off[o[0]]; j < off[o[0] + 1]; j++) p[nuIdx[j]] = p[j];
    P.push_back(p); N.push_back(tot);
}
static void Dfs(int i, int norm, int q, ll syn, double w, double s, double v) {
    if (i == depth_) { Leaf(syn, w, s, v); return; }
    const Row& r = *rows[i];
    int b = rb[i], d = kinds[b], at = off[b], c = rb2[i], cap = target - norm, k = 0, D2 = c < 0 ? d : 2 * d;
    const int* y = least[i + 1];
    if (i == depth_ - 1) k = lower_bound(r.norm.begin(), r.norm.end(), cap) - r.norm.begin();  // the last block has the exact norm
    for (; k < r.n; k++) {
        if (r.norm[k] > cap) break;
        int z = ADD[q][r.chk[k]];
        if (r.norm[k] + y[z] > cap) continue;
        memcpy(&cur[at], &r.x[(size_t)k * D2], d * sizeof(double));
        if (c >= 0) memcpy(&cur[off[c]], &r.x[(size_t)k * D2 + d], d * sizeof(double));
        Dfs(i + 1, norm + r.norm[k], z, syn + r.syn[k], w + r.w[k], s + r.s[k], v + r.v[k]);
    }
}
static Row& Cut(Part& p, int o, int g) {  // vectors of the colour (weak) orbit with labels side * (0, 1) (side * weakLabel)
    string key = to_string(o) + "|" + to_string(g) + "|" + to_string(e) + "|" + to_string(side) + "|" + (o == qco ? qkey : to_string(weakLabel) + Key(qw));
    auto it = p.cut.find(key);
    if (it != p.cut.end()) return it->second;
    if (p.cut.size() > 400) p.cut.clear();
    int b = orbits[o][0], d = kinds[b];
    bool two = orbits[o].size() == 2;
    const Row &A = e == 0 ? p.e0[0][g] : p.e1[g], *Bq = e == 0 && two ? &p.e0[1][g] : nullptr;
    double f = e == 1 && two ? 2 : 1;
    auto dot = [&](const double* x, const V& root, int block) { double t = 0; for (int k = 0; k < d; k++) t += x[k] * root[off[block] + k]; return t; };
    struct E1 { int norm, i, j; };
    vector<E1> l;
    const V *r1 = o == qco ? &qa : &qw, *r2 = o == qco ? &qb : nullptr;
    double w1 = o == qco ? 0 : side * weakLabel, w2 = side;
    V Ba, Bb;
    if (Bq) for (int j = 0; j < Bq->n; j++) { Ba.push_back(dot(&Bq->x[(size_t)j * d], *r1, orbits[o][1])); Bb.push_back(r2 ? dot(&Bq->x[(size_t)j * d], *r2, orbits[o][1]) : 0); }
    for (int i = 0; i < A.n; i++) {
        double x = f * dot(&A.x[(size_t)i * d], *r1, b), y = r2 ? f * dot(&A.x[(size_t)i * d], *r2, b) : 0;
        for (int j = 0; j < (Bq ? Bq->n : 1); j++) {
            int norm = A.norm[i] + (Bq ? Bq->norm[j] : 0);
            if (norm > 2 * U) break;
            if (fabs(2 * (x + (Bq ? Ba[j] : 0)) - w1) > 1e-4 || (r2 && fabs(2 * (y + (Bq ? Bb[j] : 0)) - w2) > 1e-4)) continue;
            l.push_back({norm, i, j});
        }
    }
    stable_sort(l.begin(), l.end(), [](const E1& a, const E1& z) { return a.norm < z.norm; });
    Row r;
    r.n = l.size();
    for (auto& t : l) {
        r.norm.push_back(t.norm); r.chk.push_back(Bq ? ADD[A.chk[t.i]][Bq->chk[t.j]] : A.chk[t.i]); r.syn.push_back(A.syn[t.i] + (Bq ? Bq->syn[t.j] : 0));
        r.x.insert(r.x.end(), A.x.begin() + (size_t)t.i * d, A.x.begin() + (size_t)(t.i + 1) * d);
        if (Bq) r.x.insert(r.x.end(), Bq->x.begin() + (size_t)t.j * d, Bq->x.begin() + (size_t)(t.j + 1) * d);
        r.w.push_back(A.w[t.i] + (Bq ? Bq->w[t.j] : 0)); r.s.push_back(A.s[t.i] + (Bq ? Bq->s[t.j] : 0)); r.v.push_back(A.v[t.i] + (Bq ? Bq->v[t.j] : 0));
    }
    return p.cut[key] = move(r);
}
static bool Load(vector<shared_ptr<Part>>& part, int g) {
    depth_ = 0;
    for (size_t o = 0; o < orbits.size(); o++) {
        if (quarks && ((int)o == qco || (int)o == qwo)) {
            Row& r = Cut(*part[o], o, g);
            if (r.n == 0) return false;
            rb2[depth_] = e == 0 && orbits[o].size() == 2 ? orbits[o][1] : -1; rows[depth_] = &r; rb[depth_++] = orbits[o][0];
            continue;
        }
        for (size_t m = 0; m < (e == 0 ? orbits[o].size() : 1); m++) { Row& r = e == 0 ? part[o]->e0[m][g] : part[o]->e1[g]; if (r.n == 0) return false; rb2[depth_] = -1; rows[depth_] = &r; rb[depth_++] = orbits[o][m]; }
    }
    int sum = 0;
    for (int i = 0; i < depth_; i++) sum += rows[i]->norm[0];
    return sum <= Units(e == 0 ? 2 : 2 - n / 8.0);
}
static void Net(vector<shared_ptr<Part>>& part) {
    V h(22, 0.0), s(22, 0.0);
    for (auto& p : part) for (int i = 0; i < 22; i++) { h[i] += p->h[i]; s[i] += p->s[i]; }
    hh = h; ss = s;
    V A[3], L[3], AG[3], LG[3], X(chi, chi + 22);
    for (int i = 0; i < 3; i++) { A[i].resize(22); L[i].resize(22); }
    for (int i = 0; i < 22; i++) { A[0][i] = 4 * h[i] + 2 * chi[i]; A[1][i] = 4 * s[i]; A[2][i] = 3 * h[i] + chi[i]; L[0][i] = 3 * A[0][i]; L[1][i] = 3 * A[1][i]; L[2][i] = 6 * h[i] + 3 * chi[i]; }
    V cg = Low(X);
    double la[3][3], lq[3][3], aa[3][3], ax[3];
    for (int i = 0; i < 3; i++) { AG[i] = Low(A[i]); LG[i] = Low(L[i]); }
    for (int i = 0; i < 3; i++) { ax[i] = Dot(A[i], cg); for (int j = 0; j < 3; j++) { la[i][j] = Dot(L[i], AG[j]); lq[i][j] = Dot(L[i], LG[j]); aa[i][j] = Dot(A[i], AG[j]); } }
    auto T = Tables3(la, lq, ax, Dot(s, cg));
    P.clear(); N.clear(); trivial = false;
    for (int g = 0; g < 5; g++) for (e = 0; e < 2; e++) for (side = quarks ? -1 : 1; side < 2; side += 2) {
        int j = HALF[g][0], k = HALF[g][1];
        if (!Load(part, g)) continue;
        for (int i = 1; i < depth_; i++) for (int q = i; q > 0 && rows[q]->n < rows[q - 1]->n; q--) { swap(rows[q], rows[q - 1]); swap(rb[q], rb[q - 1]); swap(rb2[q], rb2[q - 1]); }
        int low = 0;
        for (int i = 0; i < depth_; i++) low += rows[i]->norm[0];
        int ga = Id(j, k, e) * 18;
        rowsN = e == 0 ? code.size() : fixd.size();
        Suffix();
        for (int q = 0; q < 3; q++) for (int x = 0; x < 9; x++) { tabG[q][x] = &(*T)[q][ga + x]; tabH[q][x] = &(*T)[q][ga + 9 + x]; }
        for (int x = 0; x < 9; x++) {
            int a = x / 3, b = x % 3;
            double c = (a * (j * aa[0][0] + k * aa[1][0] + e * aa[2][0]) + b * (j * aa[0][1] + k * aa[1][1] + e * aa[2][1])) / 2;
            c00[x] = Cx::E(-c); c01[x] = Cx::E(-c - (j * aa[0][2] + k * aa[1][2] + e * aa[2][2]) / 2);
        }
        double half = g == 0 ? 0.5 : 1;
        if (!quarks && e == 0 && g > 0 && low == 0) { ll z = 0; for (int i = 0; i < depth_; i++) z += rows[i]->syn[0]; if (Check(z, code.size())) trivial = true; }
        if (e == 0) { target = 2 * U; weightF = half; if (least[0][0] <= target) Dfs(0, 0, 0, 0, 0, 0, 0); }
        else for (int w = 2; w > 0; w--) { double nm = w - n / 8.0; if (nm < EPS) continue; target = Units(nm); weightF = half * (w == 2 ? 1 : n); if (least[0][0] <= target) Dfs(0, 0, 0, 0, 0, 0, 0); }
    }
}
static void Direction() { mt19937_64 r(3); V w(22), v(22); for (auto& x : v) x = r() / 1.8446744073709552e19 - 0.5; for (int i = 0; i < 22; i++) w[i] = (v[i] + v[nuIdx[i]]) / 2; V g = Low(w); double m = sqrt(Dot(w, g)); rnd = g; for (auto& x : rnd) x /= m; }
static double Defect(int q) { double a = 0, b = 0, c = 1; for (size_t i = 0; i < P.size(); i++) { double y = Dot(P[i], rnd); a += N[i][q] * y * y * y; b += N[i][q] * y; c += fabs(N[i][q]); } return fabs(a - b / 4) / c; }
static void Merge() {
    Q.clear(); QN.clear();
    unordered_map<ll, int> at;
    for (size_t i = 0; i < P.size(); i++) {
        double y = Dot(P[i], rnd);
        int sg = y < 0 ? -1 : 1, j = -1;
        ll k = llround(sg * y * 1e10);
        if (k == 0) continue;
        for (ll d : {0, 1, -1}) { auto it = at.find(k + d); if (it != at.end()) { j = it->second; break; } }
        if (j < 0) { at[k] = j = Q.size(); V p = P[i]; for (auto& x : p) x *= sg; Q.push_back(p); QN.push_back({0, 0, 0}); }
        for (int q = 0; q < 3; q++) QN[j][q] += sg * N[i][q];
    }
    size_t m = 0;
    for (size_t i = 0; i < Q.size(); i++) if (fabs(QN[i][0]) + fabs(QN[i][1]) + fabs(QN[i][2]) > 1e-6) { if (m != i) { Q[m] = Q[i]; QN[m] = QN[i]; } m++; }
    Q.resize(m); QN.resize(m);
}

// ------------------------------------------------------------------ gauge group and frames
static M2 UR, URG, rootsG, rootP, rootPG;
static V UN, rootN;
static vector<int> rootK;
static void Unbroken() {
    if (rootsG.empty()) {
        map<vector<ll>, int> id;
        for (auto& x : roots) {
            V p(22);
            vector<ll> k;
            for (int j = 0; j < 22; j++) { p[j] = (x[j] + x[nuIdx[j]]) / 2; k.push_back(llround(p[j] * 1e6)); }
            rootsG.push_back(Low(x)); rootP.push_back(p); rootPG.push_back(Low(p)); rootN.push_back(Dot(p, rootPG.back())); rootK.push_back(id.emplace(k, id.size()).first->second);
        }
    }
    UR.clear(); URG.clear(); UN.clear();
    vector<char> seen(roots.size(), 0);
    V X(chi, chi + 22);
    for (size_t i = 0; i < roots.size(); i++) {
        double t = Dot(rootsG[i], hh);
        if (!rootFix[i]) t = 2 * t + Dot(rootsG[i], X);
        if (!Int(t) || !Int(Dot(rootsG[i], ss)) || seen[rootK[i]]) continue;
        seen[rootK[i]] = 1;
        UR.push_back(rootP[i]); URG.push_back(rootPG[i]); UN.push_back(rootN[i]);
    }
}
static double ip(int i, int j) { return Dot(UR[i], URG[j]); }
static vector<vector<int>> Comps(const vector<int>& l) {
    vector<vector<int>> o;
    set<int> left(l.begin(), l.end());
    for (int i : l) {
        if (!left.erase(i)) continue;
        vector<int> c{i};
        for (size_t k = 0; k < c.size(); k++) for (int j : l) if (left.count(j) && fabs(ip(c[k], j)) > 1e-6) { left.erase(j); c.push_back(j); }
        o.push_back(c);
    }
    return o;
}
static string Group() {
    vector<int> all(UR.size());
    for (size_t i = 0; i < all.size(); i++) all[i] = i;
    vector<string> o;
    for (auto& x : Comps(all)) { double m = 0; int sh = 0; for (int i : x) m = max(m, UN[i]); for (int i : x) sh += UN[i] < m - 1e-6; o.push_back(to_string(x.size()) + "/" + to_string((int)round(2 / m)) + "/" + to_string(sh)); }
    sort(o.begin(), o.end());
    string s;
    for (auto& x : o) s += (s.empty() ? "" : " ") + x;
    return s;
}
static vector<Frame> Frames() {
    vector<Frame> o;
    vector<int> u1, fs;
    for (size_t i = 0; i < UR.size(); i++) if (fabs(UN[i] - 1) < 1e-6) u1.push_back(i);
    if (u1.size() < 8) return o;
    for (size_t i = 0; i < F.size(); i++) if (Int(Dot(FG[i], hh)) && Int(Dot(FG[i], ss))) fs.push_back(i);
    if (fs.empty()) return o;
    for (auto& c : Comps(u1)) {
        if (c.size() < 6) continue;
        int a = c[0], b = -1;
        for (int j : c) if (fabs(ip(a, j) + 0.5) < 1e-6) { b = j; break; }
        if (b < 0) die("colour");
        vector<int> ws;
        for (int j : u1) if (fabs(ip(a, j)) < 1e-6 && fabs(ip(b, j)) < 1e-6) ws.push_back(j);
        for (auto& cw : Comps(ws)) for (int turn = 0; turn < 2; turn++) {
            int x = turn == 0 ? a : b, y = turn == 0 ? b : a, w = cw[0];
            for (int f : fs) {
                if (fabs(Dot(UR[x], FG[f]) - 1) > 1e-5 || fabs(Dot(UR[y], FG[f])) > 1e-5 || fabs(Dot(UR[w], FG[f]) - 1) > 1e-5) continue;
                V yy(22);
                for (int j = 0; j < 22; j++) yy[j] = F[f][j] - (4 * UR[x][j] + 2 * UR[y][j]) / 3 - UR[w][j];
                double yn = Dot(yy, Low(yy));
                int inside = 0;
                for (size_t r = 0; r < UR.size(); r++) {
                    double ra = ip(r, x), rc = ip(r, y), rw = ip(r, w), ry = Dot(yy, URG[r]);
                    if (fabs(4 / 3.0 * (ra * ra + ra * rc + rc * rc) + rw * rw + ry * ry / yn - UN[r]) < 1e-5) inside++;
                }
                if (inside == 8) o.push_back({UR[x], UR[y], UR[w], URG[x], URG[y], URG[w], f, {}});
            }
        }
    }
    return o;
}
static int Pack(int a, int b, int t, int y) { return (((a + 8) * 16 + b + 8) * 16 + t + 8) * 256 + y + 128; }
static const int FAM[15][4] = {{0, 1, 1, 1}, {1, -1, 1, 1}, {-1, 0, 1, 1}, {0, 1, -1, 1}, {1, -1, -1, 1}, {-1, 0, -1, 1}, {1, 0, 0, -4}, {-1, 1, 0, -4}, {0, -1, 0, -4}, {1, 0, 0, 2}, {-1, 1, 0, 2}, {0, -1, 0, 2}, {0, 0, 1, -3}, {0, 0, -1, -3}, {0, 0, 0, 6}};
static set<int> FAMK;
static vector<array<int, 4>> Labels(const Frame& f, const M2& X) {
    vector<array<int, 4>> lab;
    for (auto& p : X) {
        double a = 2 * Dot(p, f.ag), b = 2 * Dot(p, f.bg), t = 2 * Dot(p, f.wg), y = 6 * Dot(p, FG[f.f]) - 4 * a - 2 * b - 3 * t;
        array<int, 4> l = {(int)round(a), (int)round(b), (int)round(t), (int)round(y)};
        if (fabs(a - l[0]) + fabs(b - l[1]) + fabs(t - l[2]) + fabs(y - l[3]) > 1e-3) die("label");
        lab.push_back(l);
    }
    return lab;
}
static int Families(const Frame& f, int q) {
    map<int, double> d;
    for (size_t i = 0; i < Q.size(); i++) {
        double x = QN[i][q];
        if (x == 0) continue;
        auto& l = f.lab[i];
        int k = Pack(l[0], l[1], l[2], l[3]), m = Pack(-l[0], -l[1], -l[2], -l[3]);
        if (k == m) continue;
        if (k < m) { k = m; x = -x; }
        d[k] += x;
    }
    double num = 0;
    int seen = 0;
    for (auto& kv : d) {
        if (fabs(kv.second) < 1e-6) continue;
        int k = kv.first;
        double x = kv.second;
        if (!FAMK.count(k)) { k = Pack(8 - (k >> 16), 8 - ((k >> 12) & 15), 8 - ((k >> 8) & 15), 128 - (k & 255)); x = -x; if (!FAMK.count(k)) return -1; }
        if (seen == 0) num = x; else if (fabs(num - x) > 1e-6) return -1;
        seen++;
    }
    return seen == 0 ? 0 : seen == 15 ? (int)round(fabs(num)) : -1;
}
static string Table(const Frame& f, int q) {
    map<int, double> d, c;
    auto lab = Labels(f, P);
    for (size_t i = 0; i < P.size(); i++) {
        double x = N[i][q];
        if (fabs(x) < 1e-6) continue;
        int g = x > 0 ? 1 : -1;
        auto& l = lab[i];
        d[Pack(g * l[0], g * l[1], g * l[2], g * l[3])] += fabs(x); c[Pack(-g * l[0], -g * l[1], -g * l[2], -g * l[3])] += fabs(x);
    }
    string s[2];
    int z = 0;
    for (auto* m : {&d, &c}) { for (auto& kv : *m) s[z] += (s[z].empty() ? "" : ";") + to_string(kv.first) + ":" + to_string((int)round(kv.second)); z++; }
    return min(s[0], s[1]);
}
static int Pairs(const string& table, string& content) {  // lower bound of the extra pairs, highest weights by the Weyl formula
    static const int RHO[6][3] = {{0, 0, 1}, {2, -1, -1}, {-1, 2, -1}, {3, 0, 1}, {0, 3, 1}, {2, 2, -1}};
    map<int, int> d, m;
    stringstream st(table);
    string x;
    while (getline(st, x, ';')) d[atoi(x.c_str())] = atoi(x.c_str() + x.find(':') + 1);
    for (auto& kv : d) {
        int k = kv.first, a = (k >> 16) - 8, b = ((k >> 12) & 15) - 8, t = ((k >> 8) & 15) - 8, y = (k & 255) - 128, nn = 0;
        if (a < 0 || b < 0 || t < 0) continue;
        for (auto& r : RHO) for (int up = 0; up < 2; up++) { int A = a + r[0], C = b + r[1]; if (A > 7 || C > 7 || A < -8 || C < -8) continue; auto it = d.find(Pack(A, C, t + 2 * up, y)); if (it != d.end()) nn += (up ? -1 : 1) * r[2] * it->second; }
        if (nn < 0) die("multiplicity");
        if (nn > 0) m[k] = nn;
    }
    int p = 0;
    map<string, int> c;
    for (auto& kv : m) {
        int k = kv.first, a = (k >> 16) - 8, b = ((k >> 12) & 15) - 8, t = ((k >> 8) & 15) - 8, y = (k & 255) - 128, u = Pack(b, a, t, -y);
        if (!a && !b && !t && !y) continue;
        if (u != k && (!m.count(u) || u > k)) continue;
        int nn = u == k ? kv.second : min(kv.second, m[u]), s = FAMK.count(k) ? k : u;
        string nm = to_string((s >> 16) - 8) + "," + to_string(((s >> 12) & 15) - 8) + "," + to_string(((s >> 8) & 15) - 8) + "," + to_string((s & 255) - 128);
        if (nm == "0,0,1,-3") nn--;
        if (nn == 0) continue;
        p += nn; c[nm] = nn;
    }
    for (auto& kv : c) content += (content.empty() ? "" : " ") + kv.first + ":" + to_string(kv.second);
    return p;
}
static string Extra(const Frame& f) {
    map<string, int> c;
    auto lab = Labels(f, UR);
    for (auto& l : lab) {
        if ((!l[0] && !l[1] && !l[2] && !l[3]) || l[0] < 0 || l[1] < 0 || l[2] < 0) continue;
        if (l[3] == 0 && ((l[0] == 1 && l[1] == 1 && l[2] == 0) || (l[0] == 0 && l[1] == 0 && l[2] == 2))) continue;
        c[to_string(l[0]) + "," + to_string(l[1]) + "," + to_string(l[2]) + "," + to_string(l[3])]++;
    }
    string s;
    for (auto& kv : c) s += (s.empty() ? "" : " ") + kv.first + ":" + to_string(kv.second);
    return s;
}

// ------------------------------------------------------------------ net quark doublets first
static bool Close(const V& a, const V& b) { for (int i = 0; i < 22; i++) if (fabs(a[i] - b[i]) > 1e-6) return false; return true; }
static int OrbitOf(const V& r) { for (size_t o = 0; o < orbits.size(); o++) for (int i = off[orbits[o][0]]; i < off[orbits[o][0] + 1]; i++) if (fabs(r[i]) > 1e-6) return o; die("root"); return -1; }
static void Partial(vector<shared_ptr<Part>>& part) { quarks = true; Net(part); quarks = false; }
static vector<V> Table1(const Frame& f, const Frame& f0, bool turn, int k0, int k1) {
    vector<V> net(3, V(128, 0.0));
    for (size_t j = 0; j < P.size(); j++) {
        int sg = 2 * Dot(P[j], f0.bg) > 0 ? 1 : -1;
        double y = 6 * sg * Dot(P[j], FG[f.f]), z = turn ? k1 - y : y - k0;
        int k = (int)round(z);
        if (fabs(k - z) > 1e-3) die("label");
        for (int q = 0; q < 3; q++) net[q][k + 64] += (turn ? -sg : sg) * N[j][q];
    }
    return net;
}
static bool Rest(const V& x, int a, int b) { for (int k = 0; k < 128; k++) if (k != a && k != b && fabs(x[k]) > 1e-4) return false; return true; }
static bool Quarks(vector<shared_ptr<Part>>& part, vector<Frame>& fr, vector<char>& ok) {
    int nf = fr.size();
    ok.assign(3 * nf, 0);
    vector<int> sign(3 * nf, 0);
    vector<char> done(nf, 0);
    for (int i0 = 0; i0 < nf; i0++) {
        if (done[i0]) continue;
        Frame& f0 = fr[i0];
        qa = f0.ag; qb = f0.bg; qw = f0.wg; qco = OrbitOf(f0.a); qwo = OrbitOf(f0.w);
        if (qco == qwo) { ok.assign(3 * nf, 1); return true; }  // colour and weak in one orbit: no filter
        qkey = Key(f0.a) + Key(f0.b);
        vector<pair<int, bool>> mine;
        for (int i = i0; i < nf; i++) {
            Frame& f = fr[i];
            if (done[i] || !Close(f.w, f0.w)) continue;
            bool same = Close(f.a, f0.a) && Close(f.b, f0.b);
            if (!same && !(Close(f.a, f0.b) && Close(f.b, f0.a))) continue;
            done[i] = 1; mine.push_back({i, !same});
        }
        bool any = false;
        weakLabel = 1; Partial(part);
        for (auto& m : mine) { auto net = Table1(fr[m.first], f0, m.second, 5, 7); for (int q = 0; q < 3; q++) { double x = net[q][65]; if (fabs(fabs(x) - 3) < 1e-4 && Rest(net[q], 65, 65)) { ok[3 * m.first + q] = 1; sign[3 * m.first + q] = x > 0 ? 1 : -1; any = true; } } }
        if (!any) continue;
        weakLabel = 0; Partial(part);
        for (auto& m : mine) { auto net = Table1(fr[m.first], f0, m.second, 2, 4); for (int q = 0; q < 3; q++) { int k = 3 * m.first + q; if (ok[k]) ok[k] = fabs(net[q][68] + 3 * sign[k]) < 1e-4 && fabs(net[q][62] + 3 * sign[k]) < 1e-4 && Rest(net[q], 68, 62); } }
        weakLabel = 1;
    }
    return find(ok.begin(), ok.end(), 1) != ok.end();
}

// ------------------------------------------------------------------ random models
struct Cls { short raw[44]; ll state; int flag; };
static vector<vector<Cls>> cls;
static vector<unordered_map<int, shared_ptr<Part>>> parts;
static vector<int> pick;
static int c2_;
static ll Enc(const double* v) { ll q = 0; for (int i = 0; i < c2_; i++) q = q * 3 + ((ll)v[i] % 3 + 3) % 3; for (int i = 0; i < 3; i++) q = q * 432 + ((ll)v[c2_ + i] % 432 + 432) % 432; return q; }
static ll Add(ll a, ll b, int sg) { ll r = 0, m = 1; for (int i = 0; i < 3 + c2_; i++) { int k = i < 3 ? 432 : 3; ll x = a % k, y = b % k; a /= k; b /= k; r += m * ((x + sg * y + k) % k); m *= k; } return r; }
static int Join(int f, int g) { return 6 * ((f / 6) | (g / 6)) + 3 * (((f / 3) % 2) | ((g / 3) % 2)) + min(2, f % 3 + g % 3); }
static bool Ok(int f) { return f >= 6 || (f / 3 == 1 && f % 3 == 2); }
static string Str(const V& x) { string s = "["; for (int i = 0; i < 22; i++) s += (i ? "," : "") + to_string(llround(432 * x[i])); return s + "]"; }
static long visits, withF, quarkOk, trivialN, three;
static double worst;
static map<int, long> hist;
static bool nofilter;
static double least_s = 0;                       // only models with at least this many helper units are written; the others are counted by content
static map<string, long> contents;
// helper units of wide2b_window.py: S = sum of n max(0, (2, 3, -3).b)/6 over the pairs, b the one-loop coefficients of a pair
static double UnitsS(const string& content) {
    stringstream st(content);
    string x;
    double s = 0;
    while (st >> x) {
        int a, b, t, y, num;
        if (sscanf(x.c_str(), "%d,%d,%d,%d:%d", &a, &b, &t, &y, &num) != 5) die("content");
        double d3 = (a + 1) * (b + 1) * (a + b + 2) / 2.0, t3 = d3 * (a * a + b * b + a * b + 3 * a + 3 * b) / 24, w = t + 1;
        double l = 2 * t3 * w + 3 * d3 * w * (w * w - 1) / 12 - 3 * d3 * w * y * y / 36;
        s += num * max(0.0, (a == b && y == 0 ? 1 : 2) * l) / 6;
    }
    return s;
}
static void Visit(FILE* out) {
    int no = orbits.size();
    V h(22, 0.0), s(22, 0.0);
    for (int o = 0; o < no; o++) for (int j = 0; j < 22; j++) { h[j] += cls[o][pick[o]].raw[j] / 432.0; s[j] += cls[o][pick[o]].raw[22 + j] / 432.0; }
    visits++;
    hh = h; ss = s;
    Unbroken();
    auto fr = Frames();
    if (fr.empty()) return;
    withF++;
    vector<shared_ptr<Part>> p(no);
    for (int o = 0; o < no; o++) {
        auto it = parts[o].find(pick[o]);
        if (it == parts[o].end()) {
            if (parts[o].size() > 600) parts[o].clear();
            V a(22), b(22);
            for (int j = 0; j < 22; j++) { a[j] = cls[o][pick[o]].raw[j] / 432.0; b[j] = cls[o][pick[o]].raw[22 + j] / 432.0; }
            it = parts[o].emplace(pick[o], MakePart(o, a, b)).first;
        }
        p[o] = it->second;
    }
    vector<char> ok(3 * fr.size(), 1);
    if (!nofilter && !Quarks(p, fr, ok)) return;
    quarkOk++;
    Net(p);
    if (trivial) { trivialN++; return; }
    Merge();
    string grp;
    for (int q = 0; q < 3; q++) {
        set<string> own;
        for (size_t i = 0; i < fr.size(); i++) {
            Frame& f = fr[i];
            if (!ok[3 * i + q]) continue;
            if (f.lab.empty()) f.lab = Labels(f, Q);
            if (Families(f, q) != 3) continue;
            double tr = 0;
            for (size_t j = 0; j < Q.size(); j++) tr += QN[j][q] * Dot(Q[j], FG[f.f]);
            if (fabs(tr) > 1e-4) continue;
            double g = Defect(q);
            worst = max(worst, g);
            if (g > 1e-6) die("Green-Schwarz");
            string tb = Table(f, q);
            if (!own.insert(tb).second) continue;
            string content;
            int np = Pairs(tb, content);
            if (own.size() == 1) { three++; hist[np]++; }
            if (grp.empty()) grp = Group();
            string ex = Extra(f);
            contents[content + "|" + ex]++;
            if (UnitsS(content) < least_s - 1e-6) continue;
            fprintf(out, "{\"P\": %d, \"content\": \"%s\", \"extra\": \"%s\", \"kappa\": %d, \"group\": \"%s\", \"h\": %s, \"s\": %s, \"frame\": [%s, %s, %s, %s], \"left\": \"%s\"}\n", np, content.c_str(), ex.c_str(), q, grp.c_str(), Str(h).c_str(), Str(s).c_str(), Str(f.a).c_str(), Str(f.b).c_str(), Str(f.w).c_str(), Str(F[f.f]).c_str(), tb.c_str());
        }
    }
}
static double Seconds() { static auto t = chrono::steady_clock::now(); return chrono::duration<double>(chrono::steady_clock::now() - t).count(); }
static void Report(const char* tag) {
    printf("%s visited %ld with a frame %ld after the quark filter %ld trivial %ld three families %ld | by pairs", tag, visits, withF, quarkOk, trivialN, three);
    for (auto& k : hist) printf(" %d:%ld", k.first, k.second);
    printf(" | GS %.1e | tables %ld | %.0f s\n", worst, solved, Seconds());
    fflush(stdout);
}
static void Draw(const char* file, ll seed, long count, double limit) {
    FILE* out = fopen(file, "w");
    int no = orbits.size(), u = 0, v = 1;
    c2_ = (int)D["checks"][0][0];
    ll goal = Enc(D["goal"][0].data()), best = -1;
    cls.resize(no); parts.resize(no); pick.assign(no, 0);
    for (int o = 0; o < no; o++) {
        for (auto& r : D["class" + to_string(o)]) { Cls c; for (int i = 0; i < 44; i++) c.raw[i] = (short)lround(r[i]); c.state = Enc(&r[44]); c.flag = (int)(6 * r[47 + c2_] + 3 * r[48 + c2_] + r[49 + c2_]); cls[o].push_back(c); }
        D.erase("class" + to_string(o));
    }
    for (int i = 0; i < no; i++) for (int j = i + 1; j < no; j++) { ll z = (ll)cls[i].size() * cls[j].size(); if (z <= 4000000 && z > best) { best = z; u = i; v = j; } }
    int nv = cls[v].size();
    vector<pair<ll, int>> st;
    for (size_t i = 0; i < cls[u].size(); i++) for (int j = 0; j < nv; j++) st.push_back({Add(cls[u][i].state, cls[v][j].state, 1), (int)i * nv + j});
    sort(st.begin(), st.end());
    unordered_map<ll, int> at;
    size_t wmax = 0, b = 0;
    for (size_t i = 0; i < st.size(); i++) { if (i == 0 || st[i].first != st[i - 1].first) { at[st[i].first] = i; b = i; } wmax = max(wmax, i - b + 1); }
    mt19937_64 rng(seed);
    auto below = [&](ll k) { return (int)uniform_int_distribution<ll>(0, k - 1)(rng); };
    double sum = 0, sq = 0, pre = 1, trials = 0;
    vector<int> rest, ok;
    for (int o = 0; o < no; o++) if (o != u && o != v) { rest.push_back(o); pre *= cls[o].size(); }
    while (visits < count && Seconds() < limit) {
        ll need = goal;
        int fl = 0;
        trials++; ok.clear();
        for (int o : rest) { int k = pick[o] = below(cls[o].size()); need = Add(need, cls[o][k].state, -1); fl = Join(fl, cls[o][k].flag); }
        auto it = at.find(need);
        if (it == at.end()) continue;
        for (size_t k = it->second; k < st.size() && st[k].first == need; k++) if (Ok(Join(fl, Join(cls[u][st[k].second / nv].flag, cls[v][st[k].second % nv].flag)))) ok.push_back(st[k].second);
        sum += ok.size(); sq += (double)ok.size() * ok.size();
        if (uniform_real_distribution<double>(0, 1)(rng) * wmax >= ok.size()) continue;
        int k = ok[below(ok.size())];
        pick[u] = k / nv; pick[v] = k % nv;
        Visit(out);
        if (visits % 20000 == 0) { Report("..."); fflush(out); }
    }
    double mean = sum / trials;
    printf("trials %.0f tuples with a frame %.4e +- %.1e\n", trials, pre * mean, pre * sqrt((sq / trials - mean * mean) / trials));
    Report("END");
    fclose(out);
    out = fopen((string(file) + ".contents").c_str(), "w");
    for (auto& kv : contents) fprintf(out, "%ld|%s\n", kv.second, kv.first.c_str());
    fclose(out);
}
static void Test(const char* file, const char* outf) {
    ifstream f(file);
    FILE* w = fopen(outf, "w");
    string line;
    while (getline(f, line)) {
        stringstream st(line);
        V x(44);
        for (auto& t : x) { st >> t; t /= 432; }
        vector<shared_ptr<Part>> p;
        for (size_t o = 0; o < orbits.size(); o++) { V h(22, 0.0), s(22, 0.0); for (int b : orbits[o]) for (int i = off[b]; i < off[b + 1]; i++) { h[i] = x[i]; s[i] = x[22 + i]; } p.push_back(MakePart(o, h, s)); }
        Net(p);
        fprintf(w, "model %zu %d %.1e\n", P.size(), (int)trivial, Defect(0));
        for (size_t i = 0; i < P.size(); i++) { for (double t : P[i]) fprintf(w, "%.15g ", t); fprintf(w, "%.15g %.15g %.15g\n", N[i][0], N[i][1], N[i][2]); }
    }
    fclose(w);
    printf("%.1f s\n", Seconds());
}
int main(int c, char** a) {
    Seconds();
    Read(a[2]); Constants(); Digits(); Direction();
    for (auto& x : FAM) FAMK.insert(Pack(x[0], x[1], x[2], x[3]));
    if (string(a[1]) == "test") Test(a[3], a[4]);
    else { least_s = c > 7 ? atof(a[7]) : 0; nofilter = c > 8; Draw(a[3], atoll(a[4]), atol(a[5]), atof(a[6])); }
}
