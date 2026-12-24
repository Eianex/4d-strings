# ruff: noqa: E501
"""Hidden SU(2)_1 of content 28: which doublets can be massive while it is unbroken (task skeptic-2).

1. Doublets under SU(3) x SU(2) x U(1)_Y x SU(2)_h; every invariant pair, a doublet with itself included.
2. SU(2)_h mixed anomalies, least number of light doublets, neutral mesons, b, strong scale.
3. Partial breaking: is there a U(1)' = T3 + X (T3 part not zero) under which every extra pair d, L, e is still
   vector-like, with a D-flat point of the U(1)'-neutral singlets? Randomised depth-first search over
   pairings (a sample, not exhaustive); D-flatness by linear programming.
Run: python FILE FIELDS.json [TRIALS]
"""

import json
import sys
from collections import Counter
from fractions import Fraction as Fr

import numpy as np
from scipy.optimize import linprog

CARTAN = {"2": np.array([[2, -1], [-1, 2]])}


def dim(l1, l2):
    return (l1 + 1) * (l2 + 1) * (l1 + l2 + 2) // 2


def main(path, trials="3000"):
    c = json.load(open(path, encoding="utf8"))["content 28"]
    assert set(c["definition"]["blocks"]) == {"2"}
    gram = np.kron(np.eye(11), CARTAN["2"]) / 432**2
    sr = np.array(c["simple roots (over 432): a, b (colour), w (weak), hidden A1"], float)
    kinds = Counter()
    for f in c["fields"]:
        kinds[tuple(f["rep"]), f["6Y"]] += 1
    dbl = {k: n for k, n in kinds.items() if k[0][3]}
    print("doublets:", {str(k): n for k, n in dbl.items()})
    assert max(k[0][3] for k in kinds) == 1
    # own recount from the components: weights +1/2 of T3
    t3 = Counter()
    for f in c["fields"]:
        for q in f["components"]:
            t3[round(float(2 * np.array(q) @ gram @ sr[3] / (sr[3] @ gram @ sr[3])))] += 1
    print("components by 2 T3:", dict(t3))
    # pairs: R1 x R2 contains a singlet iff R2 = conj R1 and Y adds to 0. Doublet x doublet x SM part
    print("invariant pairs of doublets:")
    for (r, y), n in dbl.items():
        partner = ((r[1], r[0], r[2], 1), -y)
        print("  ", r, y, "copies", n, "conjugate copies", dbl.get(partner, 0))
    neutral = dbl[(0, 0, 0, 1), 0]
    num = {k: n * dim(*k[0][:2]) * (k[0][2] + 1) for k, n in dbl.items()}
    ch = sum(n for k, n in num.items() if k != ((0, 0, 0, 1), 0))
    print(
        "charged doublets",
        ch,
        "neutral",
        neutral,
        "sum of 6Y",
        sum(n * k[1] for k, n in num.items()),
        "b with all matter",
        6 - sum(num.values()) / 2,
        "least light doublets",
        ch + neutral % 2,
    )
    partial(c, gram, sr, int(trials))


def partial(c, gram, sr, trials):
    rng = np.random.default_rng(3)
    y = np.array([float(Fr(v)) for v in c["Y (over 432)"]])
    t = np.array([float(Fr(v)) for v in c["t, Tr q = q.t (over 432)"]])
    basis = np.array(c["432 basis of the charge lattice's dual I"], float)
    # coordinates of a charge: products with 11 directions orthogonal to the Standard Model
    sm = np.vstack([sr[:3], y])
    k = np.linalg.svd(sm @ gram @ basis.T)[2][4:]  # combinations of I orthogonal to the SM
    dirs = k @ basis
    co = lambda q: np.array(q, float) @ gram @ dirs.T * 1.0  # noqa: E731
    th = co(sr[3])
    comp = {}
    for f in c["fields"]:
        l1, l2, w, _ = f["rep"]
        key = (l1, l2, w, f["6Y"])
        s = sr
        top = [q for q in f["components"]]
        # keep one SM component (highest weight) for each T3 value
        for q in top:
            v = [
                round(float(2 * np.array(q) @ gram @ s[i] / (s[i] @ gram @ s[i]))) for i in range(3)
            ]
            if v == [l1, l2, w]:
                comp.setdefault(key, []).append(co(q))
    print("components orthogonal to colour, weak:", {k: len(v) for k, v in comp.items()})
    need = []
    for less, more in (
        ((0, 1, 0, -2), (1, 0, 0, 2)),
        ((0, 0, 1, 3), (0, 0, 1, -3)),
        ((0, 0, 0, -6), (0, 0, 0, 6)),
    ):
        drop = 1 if less[2] else 0  # one Higgs pair may stay light
        need.append((np.array(comp[less]), np.array(comp[more]), drop))
    neu = np.unique(np.round(np.array(comp[0, 0, 0, 0]), 7), axis=0)
    tt = t @ gram @ dirs.T
    found, best = [], Counter()
    # the sextet pair and the weak triplet must be neutral too, or one of them stays massless
    extra = np.array([comp[0, 2, 0, 2][0] + comp[2, 0, 0, -2][0], comp[0, 0, 2, 0][0]])
    extra = extra[np.abs(extra).max(1) > 1e-6]
    print("conditions from sextet and triplet:", len(extra))
    for _ in range(trials):
        con = extra
        used = [set() for _ in need]
        items = [
            (a, i)
            for a, (x, _, d) in enumerate(need)
            for i in rng.permutation(len(x))[: len(x) - d]
        ]
        ok = True
        left = [items[i] for i in rng.permutation(len(items))]
        while left and ok:
            proj = np.eye(11) - np.linalg.pinv(con) @ con if len(con) else np.eye(11)
            free = None
            for a, i in left:  # something already allowed?
                s = (need[a][1] + need[a][0][i]) @ proj
                j = [z for z in np.flatnonzero(np.abs(s).max(1) < 1e-7) if z not in used[a]]
                if j:
                    free = (a, i, j[0])
                    break
            if free is None:
                a, i = left[0]
                opt = []
                for z in range(len(need[a][1])):
                    if z in used[a]:
                        continue
                    n2 = np.vstack([con, need[a][1][z] + need[a][0][i]])
                    if np.linalg.matrix_rank(n2, 1e-7) > 10:
                        continue
                    if np.linalg.matrix_rank(np.vstack([n2, th]), 1e-7) == np.linalg.matrix_rank(
                        n2, 1e-7
                    ):
                        continue  # T3 itself would be broken with no U(1)' containing it
                    opt.append((z, n2))
                if not opt:
                    ok = False
                    break
                z, con = opt[rng.integers(len(opt))]
                free = (a, i, z)
            used[free[0]].add(free[2])
            left.remove((free[0], free[1]))
        best[len(left)] += 1
        if not ok:
            continue
        # all pairs vector-like under the U(1)s orthogonal to con; vevs: neutral components in that span
        proj = np.eye(11) - np.linalg.pinv(con) @ con
        on = neu[np.abs(neu @ proj).max(1) < 1e-5]
        rk = np.linalg.matrix_rank(con, 1e-7)
        found.append(
            (
                int(rk),
                len(on),
                int(np.linalg.matrix_rank(on, 1e-4)) if len(on) else 0,
                len(on) > 0 and support(on, tt),
            )
        )
    print("left unpaired: trials", sorted(best.items()))
    print("(rank of the conditions, neutral components on, their rank, D-flat):", Counter(found))


def support(q, t):
    """Is there x >= 0, s = 1 with sum x q = -t? (necessary condition: Cartan D-terms only)."""
    r = linprog(np.zeros(len(q)), A_eq=q.T, b_eq=-t, bounds=[(0, None)] * len(q))
    return r.status == 0


if __name__ == "__main__":
    main(*sys.argv[1:])
