# ruff: noqa: E501, E731, E741
r"""Feed order6hyper_tree.cpp with the Z3 x Z3 spectra and read its answer (task order6-hyper).
write OUT.txt [FIRST LAST]     one block per spectrum: forms of 6 Y on the U(1) directions, starting equations of the cubic top, Gram matrix
read ANSWER.txt OUT.pkl        hypercharges (least k_Y in each family), written like order6hyper_lattice.py so that order6hyper_judge.py takes them
"""

import pickle
import sys
from fractions import Fraction as Fr

import numpy as np
import order6_close as K
import order6_full as f
import order6_hyper as h
import wminus_hyper as Hy
import wminus_hyper_all as HA

T = K.T
CODE = {"32": 0, "3b": 1, "2": 2, "1": 3}


def basis(S):
    """Directions orthogonal to colour, weak and every other simple factor."""
    s = f.simple(f.gauge_roots(S))
    oth = []
    for comp in f.components(s):
        r = np.linalg.matrix_rank(s[comp])
        if not any(np.linalg.matrix_rank(np.r_[s[comp], [v]]) == r for v in T):
            oth += [s[k] for k in comp]
    return Hy.null_int(np.array([*T, *oth]))


def starts(w, I, X, sg, SK):
    d = np.rint(w @ T.T / 6).astype(int) * sg
    hw = {}
    for y in np.nonzero((d[:, :2] == 0).all(1) & (np.abs(d[:, 2]) == 1))[0]:
        hw.setdefault(tuple(np.rint(2 * w[y]).astype(int).tolist()), []).append(y)
    out = set()
    for y in np.nonzero((d == [1, 0, 1]).all(1))[0]:
        for v in np.nonzero((d == [-1, 0, 0]).all(1))[0]:
            for g in hw.get(tuple(np.rint(-2 * (w[y] + w[v])).astype(int).tolist()), ()):
                J = I[[y, v, g]]
                if ((J[:, 3:6].sum(0) - 3) % 9 == 0).all() and (SK[J[:, 0]].sum(0) % 3 == 0).all():
                    out.add((tuple((sg * X[y]).tolist()), tuple((sg * X[v]).tolist())))
    return sorted(out)


def block(n, w, I, S, SK):
    B = basis(S)
    if not len(B):
        return None
    h.BASIS = B
    F, sg = h.forms(w, I)
    X = np.rint(w @ B.T).astype(int)
    st = starts(w, I, X, sg, SK)
    an = np.rint(B @ (w * (I[:, 2] * I[:, 6])[:, None]).sum(0)).astype(int).tolist()
    t = [f"{n} {len(B)} {len(F)} {len(st)}"]
    t += [" ".join(map(str, (CODE[k], v, *c))) for (k, c), v in F.items()]
    t += ["3\n" + "\n".join(" ".join(map(str, r)) for r in ((*p, -1), (*q, 4), (*an, 0))) for p, q in st]
    t += [" ".join(map(str, r)) for r in (B @ B.T).tolist()]
    return "\n".join(t)


if __name__ == "__main__":
    from order6_z33_top import spec, z

    SK = np.array([(0, 0), *z.SEC])
    with open("/tmp/order6/z33sig.pkl", "rb") as fh:
        reps = [v[0] for v in pickle.load(fh).values()]
    if sys.argv[1] == "write":
        a, b = (int(x) for x in sys.argv[3:5]) if len(sys.argv) > 3 else (0, len(reps))
        with open(sys.argv[2], "w") as fh:
            for n in range(a, b):
                P, (w, I) = spec(*reps[n])
                s = block(n, w, I, [2 * p for p in P], SK)
                if s:
                    fh.write(s + "\n")
    else:
        out, done, cut, nodes = [], 0, [], 0
        with open(sys.argv[2]) as fh:
            for line in fh:
                n, nd, c, k = map(int, line.split())
                nodes += nd
                done += c
                if not c:
                    cut.append(n)
                sol = [list(map(int, fh.readline().split())) for _ in range(k)]
                if not k:
                    continue
                P, (w, I) = spec(*reps[n])
                B = basis([2 * p for p in P])
                h.BASIS = B
                sg = h.forms(w, I)[1]
                for s in sol:
                    m, r = s[0], np.array(s[1:]).reshape(s[0], -1)
                    y, ky = HA.least(B, [tuple(x) for x in r.tolist()])
                    out.append((n, reps[n], (str(ky), len(B) - m), np.array([float(Fr(v)) for v in y]), sg))
        print("complete", done, "cut", len(cut), "steps", nodes, "hypercharges", len(out))
        with open(sys.argv[3], "wb") as fh:
            pickle.dump(out, fh)
