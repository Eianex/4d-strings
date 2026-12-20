#include "opus_b46_su9_neutral_g5_assignment_dag.hpp"
#include <gmpxx.h>
#include <iostream>
#include <array>

using cpp_int = mpz_class;
using dot_w18::AssignmentDAG;
using dot_w18::Key;

struct Opt { Key v; cpp_int re, im; };
struct Edge { int degree; cpp_int value; unsigned mask = 0; };
std::vector<std::vector<Opt>> opts;
Edge edge[18][18][8][8]{};
unsigned path[18]{};
cpp_int total_re, total_im;
std::array<cpp_int, 4096> grouped_re, grouped_im;
std::array<unsigned, 4096> grouped_count{};
bool grouped = false;
uint64_t total = 0, selected = 0;

void visit(const AssignmentDAG& g, unsigned n, AssignmentDAG::Id id, int degree) {
    if (n == 18) {
        assert(id == 1 && degree >= 4);
        ++total;
        if (degree != 4) return;
        ++selected;
        cpp_int factor = 1, re = 1, im = 0;
        unsigned mask = 0;
        for (unsigned i = 0; i < n; ++i) {
            const auto& o = opts[i][path[i]];
            cpp_int nr = re * o.re - 3 * im * o.im;
            im = re * o.im + im * o.re;
            re = nr;
            for (unsigned j = 0; j < i; ++j) {
                const auto& e = edge[j][i][path[j]][path[i]];
                factor *= e.value;
                mask |= e.mask;
            }
        }
        total_re += re * factor;
        total_im += im * factor;
        if (grouped) {
            grouped_re[mask] += re * factor;
            grouped_im[mask] += im * factor;
            ++grouped_count[mask];
        }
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

int main(int argc, char**) {
    grouped = argc > 1;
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
                if (grouped) std::cin >> e.mask;
            }
        }
    }
    assert(std::cin.good());
    AssignmentDAG g(opts,t);
    visit(g,0,g.start(),0);
    assert(total == g.paths() && total == 3110400 && selected == 163296);
    if (!grouped) {
        std::cout << total_re << ' ' << total_im << '\n';
    } else {
        for (unsigned m = 0; m < 4096; ++m)
            if (grouped_count[m])
                std::cout << m << ' ' << grouped_count[m] << ' '
                          << grouped_re[m] << ' ' << grouped_im[m] << '\n';
    }
}
