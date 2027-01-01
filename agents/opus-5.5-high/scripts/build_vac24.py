# ruff: noqa: E501, E731, E741, N803, N806
"""build-vac24: D = F = 0 directions of string N24 and of its class (report build-vac24.md)

Needs build_freeweak.py and build_freeweak_strings.txt (branch build-noexo) in local/onetest/other.  N = number of the string in that list (24, 34, 8 ...)
fields N            : neutral scalars by box and forces, mass products of the extra pairs with one of them
"""
import ast
import collections
import re
import sys

import numpy as np

sys.path.append("local/onetest/other")
import build_freeweak as FW
import build_weakthree as K3

C = collections.Counter
KIND = K3.KIND


def load(n):
    line = next(x for x in open("local/onetest/other/build_freeweak_strings.txt") if x.startswith(f"{n} |"))
    z = ast.literal_eval(re.search(r"labels (\(.*?\))", line)[1])
    S = np.array(ast.literal_eval(line.split("place36 ")[1].split(" | ")[0])) / 36
    lk = [(b + 1, FW.locked(z[b])) for b in (1, 2) if FW.locked(z[b])]
    return FW.string(z, lk, S)


class Str(K3.Str):
    """as in build_weakthree.py, for a string of the new lattice"""
    def __init__(self, n):
        look, get = K3.W.look, K3.W.load
        K3.W.load, K3.W.look = (lambda: [n]), (lambda n: [load(n)[:2]])
        try:
            super().__init__("0:0")
        finally:
            K3.W.load, K3.W.look = get, look


def fields(n):
    st = Str(int(n))
    o = st.o
    print("string", n, "forces", [a for a, _ in st.names], "lock rank", np.linalg.matrix_rank(o.H, tol=1e-6), "neutral", len(st.neutral), "scalars", len(st.p))
    c = C()
    for a in st.neutral:
        c[int(st.box[a]), st.born(st.box[a], st.z[a]), st.rep(st.p[a])] += 1
    for k, v in sorted(c.items()):
        print("   ", v, *k[1:])
    F = o.p.F
    for k in KIND:
        print(k, "rows", [(st.born((12 - int(o.s.out["f"][2][i, 0])) % 12, st.fz[i]), st.rep(st.fp[i]), bool(st.chir[i])) for i in F[k]])
        print("   ~", [(st.born((12 - int(o.s.out["f"][2][i, 0])) % 12, st.fz[i]), st.rep(st.fp[i]), bool(st.chir[i])) for i in F["~" + k]])
        for (i, j), v in sorted(st.mass(F[k], F["~" + k], st.neutral).items()):
            print("     ", list(F[k]).index(i), list(F["~" + k]).index(j), [(int(a), st.rep(st.p[a])) for a in v])
    U, D, m = K3.doublets(st, [])
    print("H_u", [(st.born(st.box[i], st.z[i]), st.rep(st.p[i])) for i in U])
    print("H_d", [(st.born(st.box[i], st.z[i]), st.rep(st.p[i])) for i in D])


if __name__ == "__main__":
    {"fields": fields}[sys.argv[1]](*sys.argv[2:])
