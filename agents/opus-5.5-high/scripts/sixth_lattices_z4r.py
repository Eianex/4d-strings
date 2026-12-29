# ruff: noqa: E501, E741
r"""The half turn W -> -W on N(D4^6) minus an A2, and the classes of Z4R  (task sixth-lattices, step 3)

g = (-1 on the right E6) x G,  G = -1 on the rank-two lattice K (exchanges the classes glued to the right side) and, on the hidden D4, the identity or a Weyl element that keeps the Kac label (a turn of the affine diagram).
G must send V to V mod L* and leave colour, weak force and Y alone.  Then the exact list of target_symmetry_flip.py: matter 1/4, Higgs 0, every other pair massive from W.
Run: python FILE SCAN.sol ./count OUT.json [k_Y maximum]        (count: target_symmetry_count.cpp compiled)
"""
import itertools
import json
import sys
import time

import numpy as np
import sixth_lattices_engine as Q
import target_symmetry_flip as TF
from nosusy_e6_engine import vec
from sixth_lattices_tests import model, read

E = Q.E
L = E.Left("D4^5")
TF.L, TF.STAR = L, {w: k for w, k in L.star}


def turns():
    """The four turns of the affine D4: (class, node permutation, linear part x -> x R)."""
    _, s, m, w, _ = E.comp("D4")
    n = np.vstack([-(m @ s), s])
    mk, C, out = np.r_[1, m], np.round(n @ n.T).astype(int), []
    for p in map(list, itertools.permutations(range(5))):
        if (mk[p] != mk).any() or (C[np.ix_(p, p)] != C).any():
            continue
        R = np.linalg.lstsq(n, n[p], rcond=None)[0]                     # n R = n[p]
        if all(E.klass("D4", E.lattice("D4", g)[0] @ R) == g for g in range(4)):
            q = [p.index(i) for i in range(5)]
            c = 0 if q[0] == 0 else E.klass("D4", w[q[0] - 1])
            out.append((c, p, R))
    assert len(out) == 4 and sorted(x[0] for x in out) == [0, 1, 2, 3], [x[:2] for x in out]
    return out


TURN = turns()


def nodes(V):
    """Unbroken simple roots from the zero nodes of the labels."""
    out = []
    for c, (t, i) in enumerate(zip(L.types[:5], V, strict=False)):
        _, s, m, _, lab = E.comp(t)
        n = np.vstack([-(m @ s), s])[[k == 0 for k in lab[i][0]]]
        out.append(np.pad(n, ((0, 0), (L.off[c], L.off[-1] - L.off[c + 1]))))
    return np.vstack(out)


TF.nodes = nodes


def flips(V, M):
    lab = [E.comp(t)[4][i][0] for t, i in zip(L.types, V, strict=True)]
    v = vec(L, V)
    out = []
    opt = [[(c, R) for c, p, R in TURN if all(lab[i][p[k]] == lab[i][k] for k in range(5))] for i in range(5)]
    for o in itertools.product(*opt):
        G = np.zeros((L.off[-1],) * 2)
        for i in range(5):
            G[L.off[i]:L.off[i + 1], L.off[i]:L.off[i + 1]] = o[i][1].T
        G[L.off[5]:, L.off[5]:] = -np.eye(6)
        if np.abs(np.vstack([M.c, M.w, M.Y]) @ G.T - np.vstack([M.c, M.w, M.Y])).max() > 1e-6:
            continue
        d = v - G @ v
        try:
            w = tuple(int(E.klass(t, d[L.off[c]:L.off[c + 1]])) for c, t in enumerate(L.types))
        except ValueError:
            continue
        if w in TF.STAR:
            out.append((w, G))
    return out


def main():
    rows = [r for r in read(sys.argv[1]) if not r["loose"] and r["kY"] < (float(sys.argv[4]) if len(sys.argv) > 4 else 1.7)]
    # -1 on K needs 2 V_K in the weight lattice of K
    ks = E.comp("K")[4]

    def easy(i):
        try:
            E.klass("K", 2 * ks[i][1])
            return True
        except ValueError:
            return False
    good = {i for i in range(144) if easy(i)}
    pre = [r for r in rows if r["V"][5] in good and np.abs(r["y"][-2:]).max() < 1e-6]
    print(len(rows), "solutions; K part allows the turn and Y has no part there:", len(pre), flush=True)
    t0, out = time.time(), []
    for n, r in enumerate(pre):
        M = model("d4", r)
        fl = flips(r["V"], M)
        best = []
        for w, G in fl:
            h = TF.Half(r["V"], M.ic, M.iw, M.Y, G)
            a = TF.anomaly(h, np.random.default_rng(1))
            c = TF.count(h, sys.argv[2])
            best.append({"class": w, "symmetric": bool(h.symmetric), "anomaly equal": bool(a[1]), "parities": c[0], "Z4R": c[1], "reached": c[2]})
        out.append({k: r[k] for k in ("V", "c", "w", "kY", "Qb", "xu", "xd", "xe", "L", "Hu", "up", "down", "lep")} | {"y": r["y"].tolist(), "flips": best})
        if any(b["Z4R"] for b in best) or n < 4:
            print(n, r["V"], [r[k] for k in ("Qb", "xu", "xd", "xe", "L", "Hu", "up", "down", "lep")], [(b["symmetric"], b["anomaly equal"], b["parities"], b["Z4R"]) for b in best], round(time.time() - t0), "s", flush=True)
        json.dump(out, open(sys.argv[3], "w"))
    print("with a half turn", sum(bool(o["flips"]) for o in out), "with Z4R", sum(any(b["Z4R"] for b in o["flips"]) for o in out))


if __name__ == "__main__":
    main()
