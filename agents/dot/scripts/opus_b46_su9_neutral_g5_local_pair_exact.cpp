#include "opus_b46_su9_neutral_g5_assignment_dag.hpp"
#include <gmpxx.h>
#include <iostream>

using cpp_int = mpz_class;
using dot_w18::AssignmentDAG;
using dot_w18::Key;

struct Opt { Key v; cpp_int re, im; };
struct Edge { int degree; cpp_int value; };
std::vector<std::vector<Opt>> opts;
Edge edge[18][18][8][8]{};
unsigned path[18]{};
cpp_int total_re, total_im;
uint64_t total = 0, selected = 0;

void visit(const AssignmentDAG& g, unsigned n, AssignmentDAG::Id id, int degree) {
    if (n == 18) {
        assert(id == 1 && degree >= 4);
        ++total;
        if (degree != 4) return;
        ++selected;
        cpp_int factor = 1, re = 1, im = 0;
        for (unsigned i = 0; i < n; ++i) {
            const auto& o = opts[i][path[i]];
            cpp_int nr = re * o.re - 3 * im * o.im;
            im = re * o.im + im * o.re;
            re = nr;
            for (unsigned j = 0; j < i; ++j) factor *= edge[j][i][path[j]][path[i]].value;
        }
        total_re += re * factor;
        total_im += im * factor;
        return;
    }
    for (unsigned k = 0; k < opts[n].size(); ++k) {
        if (auto child = g.get(n,id).children[k]) {
            auto d = degree;
            for (unsigned j = 0; j < n; ++j) d += edge[j][n][path[j]][k].degree;
            path[n] = k;
            visit(g,n+1,child,d);
        }
    }
}

int main() {
    Key t{};
    for (auto& x : t.a) std::cin >> x;
    for (int i = 0; i < 18; ++i) {
        int n; std::cin >> n;
        assert(n > 0 && n <= 8);
        std::vector<Opt> a(n);
        for (auto& o : a) {
            for (auto& x : o.v.a) std::cin >> x;
            std::cin >> o.re >> o.im;
        }
        opts.push_back(a);
    }
    for (int i = 0; i < 18; ++i) for (int j = i+1; j < 18; ++j) {
        for (unsigned a = 0; a < opts[i].size(); ++a) {
            for (unsigned b = 0; b < opts[j].size(); ++b) {
                auto& e = edge[i][j][a][b];
                std::cin >> e.degree >> e.value;
            }
        }
    }
    assert(std::cin.good());
    AssignmentDAG g(opts,t);
    visit(g,0,g.start(),0);
    assert(total == g.paths() && total == 3110400 && selected == 163296);
    std::cout << total_re << ' ' << total_im << '\n';
}
