# ruff: noqa: E501, E741
r"""CORE-7, fifth part: two strings with exactly three net families and whole charges, dissected  (R10820-R10839).      python core_families_model.py [OUT.json]

Both have g = exp(2 pi i Y) in two E8 and the right turn (1/6, 1/6, 1/3), plus one left shift h of order 3 (labels as in core_families_h).
"two and one": forces at level 1, k_Y = 17/3; the quark doublets are a pair and a single one.   "two copies": colour and weak force shared by two factors, levels (2, 2, 10/3), so k_Y / k_2 = 5/3.
First-order masses: cubic terms allowed by every charge (sixth_susy_engine.cubics).  D = 0 is checked for the 22 Cartan charges only; F = 0 is not checked.
"""
import json
import sys
from collections import Counter

import numpy as np
from core_families import FAMILY, TOL, comps, group, name, readings, residue
from core_families_h import e6_elements
from core_families_states import build, chirals, irreps, locks, nice, sm_labels
from sixth_susy_engine import cubics

KIND = {(2, 1, 1): "Q", (1, 0, -4): "u", (1, 0, 2): "d", (0, 1, 3): "H", (0, 1, -3): "L", (0, 0, 6): "e", (1, 1, -1): "Qb", (2, 0, 4): "ub", (2, 0, -2): "db", (0, 0, -6): "eb", (0, 0, 0): "1"}


def kind(y, g):
    d1, d2, t, w = (g * z for z in y)
    return KIND.get(((d1 - d2) % 3, t % 2, round(6 * (w - (2 * d1 + d2) / 3 - t / 2))))


def simple(c):
    f = c @ np.random.default_rng(5).normal(size=24)
    P = c[f > 0]
    return np.array([y for y in P if not any(np.abs(P - (y - z)).sum(1).min() < TOL for z in P)])


def flat(S, P, lab, A, B, W):
    """D = 0 for all Cartan charges with neutral light fields only, the anomalous one included: sum c p = -T, c >= 0, as many fields on as possible."""
    from scipy.optimize import linprog
    n = P[[y == (0, 0, 0, 0) for y in lab]]
    T = P.sum(0)
    on = np.zeros(len(n), bool)
    for i in range(len(n)):
        if not on[i]:
            c = np.zeros(len(n))
            c[i] = -1
            r = linprog(c, A_eq=n.T, b_eq=-T, bounds=(0, 1e4), method="highs")
            if r.status:
                return None
            on |= r.x > 1e-7
    R = S.roots()
    left = R[np.abs(R @ n[on].T).max(1) < TOL]
    sm = np.array([*A[0], B[0], W])
    return int(on.sum()), len(n), int(np.linalg.matrix_rank(n[on], tol=1e-6)), group(left), int((np.abs(left @ sm.T).max(1) > TOL).sum()) if len(left) else 0


def first_order(ch, cu, lab, ty):
    """{pair: (fields, mirrors, rank of the mass matrix)} with every neutral light field on and one random number for each cubic term: an upper bound of the pairs heavy at first order."""
    rng, out = np.random.default_rng(7), {}
    v = {i: rng.normal() for i in range(len(ch)) if lab[i] == (0, 0, 0, 0)}
    for a, b, dim in (("u", "ub", 3), ("d", "db", 3), ("e", "eb", 1), ("H", "L", 2)):
        x, y = ({i: k for k, i in enumerate(i for i in range(len(ch)) if ty[i] == z)} for z in (a, b))
        M = np.zeros((len(x), len(y)))
        for t in cu:
            for k in range(3):
                i, j = (t[m] for m in range(3) if m != k)
                for p, q in ((i, j), (j, i)):
                    if t[k] in v and p in x and q in y:
                        M[x[p], y[q]] += rng.normal() * v[t[k]]
        out[f"{a} {b}"] = len(x) // dim, len(y) // dim, int(np.linalg.matrix_rank(M, tol=1e-9)) // dim
    return out


CHOICE = {"two and one": ((1, 4, 1), (0, 3, 3), "000011", 1, (1, 1)), "two copies": ((0, 3, 3), (0, 3, 3), "010000", 0, (2, 2))}


def model(title):
    k1, k2, x, t, level = CHOICE[title]
    X = {k[2]: k for k in e6_elements()}
    S = build(k1, k2, X[x], t)
    S.fac = comps(S.roots())
    print("\n==", title, "| h =", k1, k2, X[x], "t =", t, "| group", group(S.roots()), "| left lattice", group(S.points(0, 0, 2)))
    print("anomaly", f"{S.anomaly():.0e}", "| anomalous U(1):", S.T2 > TOL, "| lowest left level by sector", [round(min(float((p * p).sum(1).min()) for c in range(3) if len(p := S.points(a, c, 2, exact=False))) / 2 - 1, 4) for a in range(1, 6)])
    T = S.n @ S.P
    ch = chirals(S)
    P = np.array([p for _, p, _, _ in ch])
    cu = cubics(ch)
    print("chiral fields", len(ch), "(states and index agree) | cubic terms", len(cu), dict(Counter("".join(str(ch[i][0]) for i in t) for t in cu)))
    readings(S, levels=[level])
    out, seen, count = [], set(), Counter()
    for _k3, _k2, kY, A, B, W in S.three:
        lab = sm_labels(P, A, B, W)
        r = irreps(lab)
        q, qb = r.get((0, 1, 1, 1), 0), r.get((1, 0, 1, -1), 0)
        if q * qb:
            continue
        g = 1 if q else -1
        res, fam = residue(S, A, B, W), {k: 3 * n for k, n in FAMILY.items()}
        assert res in (fam, {k: -n for k, n in fam.items()}), "exactly three families net"
        ty = [kind(y, g) for y in lab]
        top = [i for i, y in enumerate(lab) if y == ((0, 1, 1, 1) if g > 0 else (1, 0, 1, 1))]
        c = Counter(ch[i][0] for i in top)
        n = nice({(a2, a1, t, -y): v for (a1, a2, t, y), v in r.items()} if g < 0 else r)
        sig = str(sorted(c.items())) + str(sorted(n.items()))
        count[sig] += 1
        if sig in seen or level == (1, 1) and sorted(c.values()) != [1, 2]:
            continue
        seen.add(sig)
        f = flat(S, P, lab, A, B, W)
        if level == (2, 2) and (f is None or f[-1] or f[2] < 14 or min(locks(P, lab, A, B, W)) == 0):
            continue
        fac = lambda v: [name(z) + f"#{i}" for i, z in enumerate(S.fac) if abs(z @ v).max() > .5]   # noqa: E731
        print("\n  reading: colour in", [fac(a[0]) for a in A], "weak in", [fac(b) for b in B], "| W^2 by block", [round(float(W[i:i + 8] @ W[i:i + 8]), 3) for i in (0, 8, 16)], "| W.T =", round(float(W @ T), 6) + 0., "k_Y =", round(kY, 4))
        print("    fields", n)
        print("    D = 0 with neutral fields (on, neutral, rank broken, roots left, of them charged under the Standard Model):", f, "| neutral states that join the two copies (colour, weak):", locks(P, lab, A, B, W))
        fams = []
        for i in top:
            M = np.array([*[a[j] for a in A for j in (0, 1)], *B, W])
            hid = tuple((np.round(6 * (P[i] - (P[i] @ np.linalg.pinv(M)) @ M), 3) + 0.).tolist())
            terms = {nm: sum(1 for t in cu if i in t and "".join(sorted(ty[j] or "~" for j in t)) == nm) for nm in ("HQu", "LQd")}
            fams.append({"sector": ch[i][0], "planes": np.round(ch[i][3], 3).tolist(), "hidden charge": hid, "terms": terms})
        ids = {h: k for k, h in enumerate(dict.fromkeys(z["hidden charge"] for z in fams))}
        for z in fams:
            print("    Q from sector", z["sector"], "planes", z["planes"], "| hidden charge number", ids[z["hidden charge"]], "| first-order masses: up", z["terms"]["HQu"], "down", z["terms"]["LQd"])
        fo = first_order(ch, cu, lab, ty)
        print("    pairs (fields, mirrors, at most heavy at first order)", fo)
        out.append({"fields": n, "k_Y": kY, "D=0": f, "families": [{k: v for k, v in z.items() if k != "hidden charge"} for z in fams], "hidden charges": len(ids), "pairs": fo})
    print("  readings without mirror quark doublets:", sum(count.values()), "with", len(count), "spectra")
    return {"h": [k1, k2, x, t], "group": group(S.roots()), "readings": out}


if __name__ == "__main__":
    out = {k: model(k) for k in CHOICE}
    if len(sys.argv) > 1:
        json.dump(out, open(sys.argv[1], "w"), indent=1, default=str)
