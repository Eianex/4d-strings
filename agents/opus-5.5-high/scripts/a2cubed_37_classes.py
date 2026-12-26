# ruff: noqa: E501
r"""Task a2cubed-37: every Z3 of the label lattice that acts on the net families as B + L - 2Y and lets all extra pairs be massive, with W neutral; its number of
right-handed neutrinos, D = 0 (one component per hidden multiplet) and, with every invariant vev on, the mass and Yukawa ranks (an upper bound for every set).
Run: python FILE FIELDS.json OUT.json [K]
"""

import json
import sys
import time
from collections import Counter

import a2cubed_37_check as ck
import numpy as np
from a2cubed_37_model import D, Model, Terms, memory
from scipy.optimize import Bounds, LinearConstraint, milp

NET = (("Q", "Qb", 0), ("u", "ub", 1), ("d", "db", 2), ("L", "H", 2), ("e", "eb", 0))


def characters(m):
    """All homomorphisms label lattice -> Z3 that are trivial on the picture changes, as rows of charges of the components."""
    s = ck.Symmetry(m, [])
    x = np.array(s.cls, np.int64)
    gens = [(j, 1 if d == 0 else d // 3) for j, d in enumerate(s.d) if d == 0 or d % 3 == 0]
    col = np.array([x[:, j] % 3 for j, _ in gens], np.int8)  # value 1/3 of a generator of order divisible by 3 on x_j is x_j mod 3
    w = np.array([s.w[j] % 3 for j, _ in gens], np.int8)
    return s.d, col, w


def scan(m):
    div, col, w = characters(m)
    n, k = len(col), 9
    low = np.array(np.meshgrid(*[range(3)] * k, indexing="ij"), np.int8).reshape(k, -1).T
    base = low @ col[:k] % 3
    wl = low @ w[:k] % 3
    ix = {a: np.array(m.by[a]) for a, b, _ in NET} | {b: np.array(m.by[b]) for _, b, _ in NET}
    out, total = [], 0
    for h in np.ndindex(*[3] * (n - k)):
        h = np.array(h, np.int8)
        v = (base + h @ col[k:]) % 3
        ok = (wl + h @ w[k:]) % 3 == 0
        total += int(ok.sum())
        for a, b, x in NET:
            for c in range(3):
                net = (v[:, ix[a]] == c).sum(1) - (v[:, ix[b]] == -c % 3).sum(1)
                ok &= net == (3 if c == x else 0)
        out += [v[i] for i in np.flatnonzero(ok)]
        memory()
    return div, total, np.array(out)


def reflect(m, chi, s):
    """The character after the Weyl reflection of a hidden SU(2): components of a multiplet swap."""
    out = chi.copy()
    for k, (i, j) in enumerate(m.comp):
        js = m.f[i]["comps"][j]["down"]
        z = [t if a != s else m.f[i]["spins"][a] - t for a, t in enumerate(js)]
        jj = next(b for b, c in enumerate(m.f[i]["comps"]) if c["down"] == z)
        out[k] = chi[m.at[i, jj]]
    return out


def flat(m, chi, seconds=60, score=None):
    """Largest D-flat set of invariant neutral components, one component per multiplet: MILP. Returns (vevs, |v|^2) or None."""
    inv = [k for k in m.by["1"] if chi[k] == 0 and m.q[k].any()]
    t = np.array(m.d["Tr q"], float) / D
    a = m.q[inv].astype(float).T / D
    n, big = len(inv), 200.0
    c = np.r_[np.zeros(n), -np.ones(n) if score is None else -np.asarray(score)]
    mult = {}
    for i, k in enumerate(inv):
        mult.setdefault(m.comp[k][0], []).append(i)
    rows = [z for z in mult.values() if len(z) > 1]
    one = np.zeros((len(rows), 2 * n))
    for r, z in enumerate(rows):
        one[r, [n + i for i in z]] = 1
    cons = [LinearConstraint(np.c_[a, np.zeros_like(a)], -t, -t), LinearConstraint(np.c_[np.eye(n), -big * np.eye(n)], -np.inf, 0), LinearConstraint(np.c_[np.eye(n), -np.eye(n)], 0, np.inf)]
    if rows:
        cons.append(LinearConstraint(one, -np.inf, 1))
    r = milp(c, constraints=cons, integrality=np.r_[np.zeros(n), np.ones(n)], bounds=Bounds(0, np.r_[np.full(n, big), np.ones(n)]), options={"time_limit": seconds})
    if r.x is None:
        return None
    on = [i for i in range(n) if r.x[n + i] > 0.5]
    return [inv[i] for i in on], [float(r.x[i]) for i in on]


def main(path, out, kmax=6):
    t0 = time.time()
    m = Model(path)
    div, total, chis = scan(m)
    print("label lattice (0 = U(1)):", Counter(div), "characters of order 3 with W neutral:", total, "| B + L - 2Y with every pair allowed a mass:", len(chis), f"[{memory()} MB, {time.time() - t0:.0f} s]", flush=True)
    seen, res = {}, []
    ns = len(m.hid)
    for v in chis:
        orb = {tuple(v)}
        for _ in range(ns):
            orb |= {tuple(reflect(m, np.array(x), s)) for x in list(orb) for s in range(ns)}
        k = min(orb)
        if k in seen:
            continue
        seen[k] = len(orb)
        one = [int((v[m.by["1"]] == c).sum()) for c in range(3)]
        roots = [int(next((v[m.at[i, 1]] - v[m.at[i, 0]]) % 3 for i, f in enumerate(m.f) if f["spins"][s])) for s in range(ns)]
        z = flat(m, v)
        rec = {"characters in the class": len(orb), "singlets with charge 0, 1, 2": one, "net N (charge 2 minus charge 1)": one[2] - one[1], "charge of the hidden roots": roots, "D-flat": z is not None, "chi": [int(x) for x in v]}
        if z:
            vevs, v2 = z
            left = ck.dflat(m, vevs, [ck.Fr(x).limit_denominator(10**6) for x in v2])
            rec |= {"vevs of the largest set": len(vevs), "Cartan left": left["Cartan left"], "roots left": left["roots left"]}
        inv = [k for k in m.by["1"] if v[k] == 0 and m.q[k].any()]
        st = ck.Study(m, inv, v, lambda ids, v=v: sum(int(v[k]) for k in ids) % 3)
        miss = {}
        for o, (x, y) in {"Qb Q": ("Qb", "Q"), "ub u": ("ub", "u"), "db d": ("db", "d"), "eb e": ("eb", "e"), "H L": ("H", "L")}.items():
            if not (m.by.get(x) and m.by.get(y)):
                continue
            ten, _, _ = st.tensor(o, int(kmax))
            size = sum(np.linalg.norm(t) for t in ten)
            miss[o] = [ck.rank(sum(ten[: k + 1]), size) for k in range(int(kmax) + 1)]
        rec["ranks with every invariant vev on, by order"] = miss
        res.append(rec)
        print({k: x for k, x in rec.items() if k != "chi"}, f"[{memory()} MB, {time.time() - t0:.0f} s]", flush=True)
    with open(out, "w", encoding="utf8", newline="\n") as f:
        f.write(json.dumps({"characters": total, "with the pattern": len(chis), "classes": res}, separators=(",", ":")) + "\n")


_ = Terms
if __name__ == "__main__":
    main(*sys.argv[1:])
