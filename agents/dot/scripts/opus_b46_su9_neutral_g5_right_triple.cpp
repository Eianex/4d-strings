#include "opus_b46_su9_neutral_g5_assignment_dag.hpp"
#include <iostream>
#include <map>

using dot_w18::AssignmentDAG;
using dot_w18::Key;
using U = uint64_t;
struct Opt { Key v; U x; };
struct Edge { int degree; U value; };
std::vector<std::vector<Opt>> opts;
Edge edge[18][18][8][8]{};
unsigned path[18]{};
U modulus;
std::map<int, std::pair<U,U>> result;

void visit(const AssignmentDAG& g, unsigned n, AssignmentDAG::Id id, int degree, U value) {
    if (n == 18) {
        assert(id == 1);
        auto& [count,sum] = result[degree];
        ++count;
        sum = (sum + value) % modulus;
        return;
    }
    for (unsigned k = 0; k < opts[n].size(); ++k) {
        if (auto child = g.get(n,id).children[k]) {
            auto d = degree;
            auto v = value * opts[n][k].x % modulus;
            for (unsigned j = 0; j < n; ++j) {
                auto p = edge[j][n][path[j]][k];
                d += p.degree;
                v = v * p.value % modulus;
            }
            path[n] = k;
            visit(g,n+1,child,d,v);
        }
    }
}

int main() {
    std::cin >> modulus;
    assert(modulus > 2 && modulus < (1ULL << 31));
    Key t{};
    for (auto& x : t.a) std::cin >> x;
    for (int i = 0; i < 18; ++i) {
        int n; std::cin >> n;
        assert(n > 0 && n <= 8);
        std::vector<Opt> a(n);
        for (auto& o : a) {
            for (auto& x : o.v.a) std::cin >> x;
            std::cin >> o.x;
            assert(o.x < modulus);
        }
        opts.push_back(a);
    }
    for (int i = 0; i < 18; ++i) for (int j = i+1; j < 18; ++j) {
        for (unsigned a = 0; a < opts[i].size(); ++a) {
            for (unsigned b = 0; b < opts[j].size(); ++b) {
                auto& e = edge[i][j][a][b];
                std::cin >> e.degree >> e.value;
                assert(e.value < modulus);
            }
        }
    }
    assert(std::cin.good());
    AssignmentDAG g(opts,t);
    visit(g,0,g.start(),0,1);
    U count = 0;
    for (auto [d,r] : result) {
        count += r.first;
        std::cout << d << ' ' << r.first << ' ' << r.second << '\n';
    }
    assert(count == g.paths() && count == 3110400);
}
