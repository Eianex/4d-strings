// build-odd3: every finite rule of order N on the visible fields, and how many pairs of each kind it keeps light  (report build-odd3.md)
// A pair can be heavy only if the two charges of the rule cancel; best matching class by class, so the number of light pairs is a true lower bound for any set of neutral fields that respects the rule.
// Input: N, number of generators, for each its order; number of fields, for each its kind (0..9 = Q ~Q u ~u e ~e d ~d L ~L, 10 neutral, 11 neutral that breaks SU(4) x SU(2)_R); then the table generators x fields; then the number of matter parities and for each its value on every field.
// Output: histogram of (Q u e d L) light with nothing more than 3 d and 1 L; the same for rule and parity together, d and L split in even and odd; for three d and one even L: which proton terms of the even d the rule allows, and the different sets of neutral fields left.
// Build: g++ -O3 -march=native -o build_odd3 build_odd3.cpp ; run: ./build_odd3 < PROBLEM
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <string>
#include <vector>
int main(int argc, char **) {                                              // any argument: no cap on Q, u, e; two: whole histogram
    int N, g, F;
    if (scanf("%d %d", &N, &g) != 2) return 1;
    std::vector<int> ord(g), kind;
    for (int &x : ord) if (scanf("%d", &x) != 1) return 1;
    if (scanf("%d", &F) != 1) return 1;
    kind.resize(F);
    for (int &x : kind) if (scanf("%d", &x) != 1) return 1;
    std::vector<std::vector<uint8_t>> G(g, std::vector<uint8_t>(F));
    for (auto &v : G) for (auto &x : v) { int y; if (scanf("%d", &y) != 1) return 1; x = y; }
    int np = 0;
    if (scanf("%d", &np) != 1) np = 0;
    std::vector<std::vector<uint8_t>> P(np, std::vector<uint8_t>(F));
    for (auto &v : P) for (auto &x : v) { int y; if (scanf("%d", &y) != 1) return 1; x = y; }
    std::vector<std::array<std::array<int, 2>, 5>> pf(np);                  // pairs of each kind and parity
    for (int p = 0; p < np; p++) for (int q = 0; q < 5; q++) for (int o = 0; o < 2; o++) {
        int n[2] = {}; for (int f = 0; f < F; f++) if (kind[f] / 2 == q && P[p][f] == o) n[kind[f] % 2]++;
        pf[p][q][o] = std::min(n[0], n[1]);
    }
    auto half = [&](int a, int b) {
        std::vector<std::vector<uint8_t>> T{std::vector<uint8_t>(F, 0)};
        for (int i = a; i < b; i++) {
            size_t n = T.size();
            for (int k = 1; k < ord[i]; k++) for (size_t j = 0; j < n; j++) { auto v = T[j]; for (int f = 0; f < F; f++) v[f] = (v[f] + k * G[i][f]) % N; T.push_back(v); }
        }
        return T;
    };
    auto A = half(0, g / 2), B = half(g / 2, g);
    int full[5] = {}, cnt[12] = {};
    for (int k : kind) cnt[k]++;
    for (int q = 0; q < 5; q++) full[q] = std::min(cnt[2 * q], cnt[2 * q + 1]);
    const int order[5] = {4, 0, 1, 2, 3};                                   // L first, d last
    std::vector<int> at[12];
    for (int f = 0; f < F; f++) at[kind[f]].push_back(f);
    std::map<std::array<int, 5>, long long> H, J, K;
    std::map<std::string, std::array<size_t, 6>> sets;
    const int cap[5] = {argc > 1 ? 9 : 0, argc > 1 ? 9 : 0, argc > 1 ? 9 : 0, 3, 1};
    for (size_t j = 0; j < B.size(); j++) for (size_t i = 0; i < A.size(); i++) {
        const uint8_t *a = A[i].data(), *b = B[j].data();
        std::array<int, 5> l{};
        bool ok = true;
        for (int o = 0; o < 5 && ok; o++) {
            int q = order[o]; int8_t h[2][16] = {};
            for (int f : at[2 * q]) h[0][(a[f] + b[f]) % N]++;
            for (int f : at[2 * q + 1]) h[1][(2 * N - a[f] - b[f]) % N]++;
            int m = 0;
            for (int c = 0; c < N; c++) m += std::min(h[0][c], h[1][c]);
            l[q] = full[q] - m;
            ok = l[q] <= cap[q];
        }
        if (!ok) continue;
        H[l]++;
        for (int p = 0; p < np; p++) {
            std::array<int, 5> m{}; bool good = true;                       // d even, d odd, L even, L odd
            for (int o = 0; o < 5 && good; o++) {
                int q = order[o]; int8_t h[2][2][16] = {};
                for (int f : at[2 * q]) h[0][P[p][f]][(a[f] + b[f]) % N]++;
                for (int f : at[2 * q + 1]) h[1][P[p][f]][(2 * N - a[f] - b[f]) % N]++;
                for (int e = 0; e < 2; e++) {
                    int k = pf[p][q][e];
                    for (int c = 0; c < N; c++) k -= std::min(h[0][e][c], h[1][e][c]);
                    if (q < 3 && k) good = false;
                    if (q >= 3) m[2 * (q - 3) + e] = k;
                }
                if (argc < 3 && q == 4 && (m[2] != 1 || m[3])) good = false;
            }
            if (!good || m[0] + m[1] > 6 || m[2] + m[3] > 3) continue;
            J[m]++;
            if (m[0] + m[1] != 3 || m[2] != 1 || m[3]) continue;
            // the proton: classes of what is left light, families included
            std::vector<int> X[10][2];
            for (int q = 0; q < 5; q++) for (int e = 0; e < 2; e++) {
                int h[2][16] = {};
                for (int f : at[2 * q]) if (P[p][f] == e) h[0][(a[f] + b[f]) % N]++;
                for (int f : at[2 * q + 1]) if (P[p][f] == e) h[1][(2 * N - a[f] - b[f]) % N]++;
                for (int c = 0; c < N; c++) { if (h[0][c] > h[1][c]) X[2 * q][e].push_back(c); if (h[1][c] > h[0][c]) X[2 * q + 1][e].push_back((N - c) % N); }
            }
            auto has = [&](const std::vector<int> &u, const std::vector<int> &v, const std::vector<int> &w) { for (int x : u) for (int y : v) for (int z : w) if ((x + y + z) % N == 0) return true; return false; };
            bool di = has(X[0][1], X[0][1], X[7][0]) || has(X[2][1], X[6][1], X[6][0]), lq = has(X[0][1], X[8][1], X[6][0]) || has(X[2][1], X[4][1], X[7][0]);
            std::string key(1, char(p));
            bool br = false;
            for (int f = 0; f < F; f++) if (kind[f] >= 10 && !P[p][f] && (a[f] + b[f]) % N == 0) { key.push_back(char(f + 1)); br |= kind[f] == 11; }
            auto &t = K[{m[0], m[1], di, lq, br}]; t++;
            if ((di && lq) || !br) continue;
            sets[key] = {i, j, size_t(p), size_t(m[1]), di, lq};
        }
    }
    printf("rules %zu\n", A.size() * B.size());
    for (auto &[k, n] : K) printf("three d (even %d odd %d), one L: diquark %d leptoquark %d breaker %d : %lld\n", k[0], k[1], k[2], k[3], k[4], n);
    printf("different sets of values with a breaker and a safe proton %zu\n", sets.size());
    for (auto &[k, r] : sets) printf("rule %zu %zu %zu %zu %zu %zu\n", r[0], r[1], r[2], r[3], r[4], r[5]);
    if (argc > 2) for (auto &[k, n] : J) printf("with parity: d even %d odd %d, L even %d odd %d : %lld\n", k[0], k[1], k[2], k[3], n);
    for (auto &[k, n] : H) printf("light Q %d u %d e %d d %d L %d : %lld\n", k[0], k[1], k[2], k[3], k[4], n);
}
