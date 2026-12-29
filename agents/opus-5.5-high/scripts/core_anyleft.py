# ruff: noqa: E501, E731, E741
r"""CORE-20: D = 6 strings with the left element of a known D = 4 string that separates colour and weak force  (report core-anyleft.md, R11080 to R11099)

Left lattice: a Niemeier lattice N without two orthogonal A2 (rank 20).  Right lattice: A2 + A2, turned by (0,0,1,1)/3.  The left element is the SAME vector V = x/3 as in D = 4:
in the D = 4 string one A2 is removed and the right lattice is E6; the second A2 is there an unbroken hidden SU(3), orthogonal to V.
Glue: class c = (c1, c2) of the removed A2 + A2 on the left goes with class d = (c1 + c2, c1 - c2) on the right, because d^2 = 2 c^2 = - c^2 mod 3.
The right turn is written as the shift rho/3 of each A2 and s = (0, 0, 1/3, -1/3) on the fermion pairs.
Checks inside: level matching, every state has its CPT partner, no tachyon, H - V = 244, and the exact gauge anomaly in random directions of the 20 left ones,
    sum_H (q.h)^4 - sum_V (q.h)^4 = h^2/2 [sum_H (q.h)^2 - sum_V (q.h)^2] - 6 h^4      (factorisation with one tensor, all levels 1).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_anyleft.py
"""
import itertools
import json
from collections import Counter
from pathlib import Path

import numpy as np
from asym_planes_lattice import NIEMEIER, algebra, code, order_of, states, vectors
from asym_planes_turn import species

DATA = Path(__file__).resolve().parent.parent / "data" / "asym_planes.json"
TOL = 1e-6
A2 = np.array([[1., -1, 0], [0, 1, -1]])
W2 = np.linalg.pinv(A2).T
RHO = W2.sum(0)


def right(a):
    """[(class d, k, r, boson, E_R)] with E_R <= 0"""
    lat = [i * A2[0] + j * A2[1] for i in range(-4, 5) for j in range(-4, 5)]
    pl = [[(d, v) for v in (y + d * W2[0] + a * RHO / 3 for y in lat) if v @ v < 1 + TOL] for d in range(3)]
    pl = [z for p in pl for z in p]
    s, out = a * np.array([0, 0, 1 / 3, -1 / 3]), []
    for b in (True, False):
        for n in itertools.product(range(-2, 3), repeat=4):
            if sum(n) % 2 != int(b):
                continue
            r = np.array(n) + s + (0 if b else .5)
            if r @ r > 1 + TOL:
                continue
            for (d1, k1), (d2, k2) in itertools.product(pl, repeat=2):
                e = (k1 @ k1 + k2 @ k2 + r @ r - 1) / 2
                if e < TOL:
                    out.append(((d1, d2), np.r_[k1, k2], r, b, e))
    return out


def left(name, cut, x, a):
    """All p + aV of the rank 20 lattice and its classes with norm <= 2: (vectors, class c1, class c2)"""
    types = NIEMEIER[name][0]
    words, L = code(name), {}
    for i, t in enumerate(types):
        for g in {w[i] for w in words}:
            v, no = vectors(t, g, a * x[i] / 3, 2., "star" if i in cut else None)
            c = np.zeros(len(v), int)
            if i in cut:
                off = -g / order_of(t) if t[0] == "A" else .5 * (g % 2)
                z = 3 * (v[:, 0] - a * x[i][0] / 3 - off)
                assert np.abs(z - np.round(z)).max(initial=0) < TOL
                c = np.round(z).astype(int) % 3
            L[i, g] = v, no, c * (3 if len(cut) > 1 and i == cut[1] else 1)
    out = []
    for w in words:
        ls = [L[i, g] for i, g in enumerate(w)]
        if any(len(l[1]) == 0 for l in ls):
            continue
        rest = np.r_[np.cumsum([l[1].min() for l in ls][::-1])[::-1], 0]
        y, no, c = np.zeros((1, 0)), np.zeros(1), np.zeros(1, int)
        for i, (v, n, k) in enumerate(ls):
            p, q = np.nonzero(no[:, None] + n[None] < 2 - rest[i + 1] + TOL)
            y, no, c = np.c_[y[p], v[q]], no[p] + n[q], c[p] + k[q]
        out.append(np.c_[y, c])
    out = np.vstack(out)
    return out[:, :-1], np.round(out[:, -1]).astype(int) % 3, np.round(out[:, -1]).astype(int) // 3


def spectrum(name, cut, x):
    V = np.concatenate(x) / 3
    s = np.array([0, 0, 1 / 3, -1 / 3])
    xr = np.r_[RHO, RHO] / 3
    V2 = V @ V - xr @ xr - s @ s
    z = 3 * V2 / 2
    print("   level matching, 3 V^2/2 =", round(z, 6))
    assert abs(z - round(z)) < TOL and all(np.ptp(x[i][:3]) < TOL for i in cut)
    rows = []                                                              # (sector, p, r, boson, E, inner oscillators, space oscillators)
    for a in range(3):
        P, c1, c2 = left(name, cut, x, a)
        no = (P * P).sum(1)
        for (d1, d2), k, r, b, e in right(a):
            ok = ((c1 + c2) % 3 == d1) & ((c1 - c2) % 3 == d2)
            ph = P @ V - k @ xr - r @ s - a * V2 / 2
            ok &= np.abs(ph - np.round(ph)) < 1e-5
            for i in np.flatnonzero(ok & (np.abs(no / 2 - 1 - e) < 1e-5)):
                rows.append((a, P[i], r, b, e, 1, 0))
            for i in np.flatnonzero(ok & (np.abs(no / 2 - e) < 1e-5)):
                rows.append((a, P[i], r, b, e, 20, 4))
    return rows


def study(text, name, cut, x, w):
    print(f"== {text}: {name}, A2 removed from components {cut}")
    n = sum(len(v) for v in x)
    rows = spectrum(name, cut, x)
    assert not any(e < -TOL for *_, e, _, _ in rows)
    print("   tachyons: 0")
    key = lambda *v: tuple(np.round(np.concatenate(v), 4) + 0.)
    cpt = Counter()
    for _, p, r, b, _, m, _ in rows:
        cpt[(b, *key(p, r))] += m
    assert all(cpt[(q[0], *[-t + 0. for t in q[1:]])] == m for q, m in cpt.items())
    vec, hyp, hand, sec = Counter(), Counter(), {1: Counter(), -1: Counter()}, Counter()
    grav = 0
    for a, p, r, b, _, m, sp in rows:
        gauge = max(abs(r[0]), abs(r[1])) > .6 if b else r[0] * r[1] > 0
        if b:
            (vec if gauge else hyp)[key(p)] += m
            if not gauge:
                sec[a, "charged" if p.any() else "neutral"] += m
        else:
            hand[1 if gauge else -1][key(p)] += m
            grav += bool(gauge and sp)
    V, H = sum(vec.values()) / 4, sum(hyp.values()) / 4
    print(f"   vector fields {V:g}, matter fields {H:g}, H - V = {H - V:g}; matter by sector", {k: v / 4 for k, v in sorted(sec.items())}, "; gravitino weights", grav)
    assert H - V == 244
    for h in hand.values():                                                # CPT keeps the handedness: list of charges = its opposite
        assert all(h[tuple(-t + 0. for t in q)] == m for q, m in h.items())
    print("   every list of charges of one handedness equals its opposite; forces only in one handedness, matter only in the other")
    rng = np.random.default_rng(0)
    Pv, mv, Ph, mh = np.round(18 * np.array(list(vec))) / 18, np.array(list(vec.values())) / 4, np.round(18 * np.array(list(hyp))) / 18, np.array(list(hyp.values())) / 4
    off = np.eye(n)
    o = np.cumsum([0, *[len(v) for v in x]])
    for i, t in enumerate(NIEMEIER[name][0]):
        q = np.zeros((1, n))
        if t[0] == "A":
            q[0, o[i]:o[i + 1]] = 1
            off = off @ (np.eye(n) - q.T @ q / (q @ q.T))
        if i in cut:
            for v in ((1, -1, 0), (1, 1, -2)):
                q[:] = 0
                q[0, o[i]:o[i] + 3] = v
                off = off @ (np.eye(n) - q.T @ q / (q @ q.T))
    assert round(np.trace(off)) == 20
    worst = 0.
    for _ in range(20):
        h = off @ rng.normal(size=n)
        S = lambda k, h=h: (mh * (Ph @ h)**k).sum() - (mv * (Pv @ h)**k).sum()
        worst = max(worst, abs(S(4) - (h @ h) * S(2) / 2 + 6 * (h @ h)**2) / (h @ h)**2)
    print(f"   gauge anomaly, largest relative remainder in 20 random directions: {worst:.1e}")
    assert worst < 1e-9
    al = algebra(Pv[np.abs((Pv * Pv).sum(1) - 2) < 1e-3])
    e = np.eye(n)
    col, wk = np.array([e[0] - e[1], e[1] - e[2]]), e[3] - e[4]
    print("   forces:", " x ".join(q for q, _ in al), f"x U(1)^{20 - sum(len(s) for _, s in al)}")
    for nm, g in (("colour", col), ("weak", wk[None])):
        f = [q for q, s in al if np.abs(s @ g.T).max() > .5]
        print(f"   {nm} lives in the simple factor {f}")
        assert f == [{"colour": "A2", "weak": "A1"}[nm]]
    Y = w - (col[0] + 2 * col[1]) / 3 - wk / 2
    print(f"   k_Y = {2 * Y @ Y:.4f}; hypercharge orthogonal to the removed A2 {np.abs(off @ w - w).max() < 1e-3}, no root of the hidden forces charged {all(np.abs(s @ Y).max() < 1e-3 for _, s in al)}")

    def table(P, m):
        a, b, y, em = np.round(P @ col.T).astype(int), np.round(P @ wk).astype(int), np.round(6 * P @ Y, 2) + 0., P @ w
        out = Counter()
        for i in range(len(P)):
            rep = {(1, 0, 1): "(3,2)", (0, 1, 1): "(3b,2)", (1, 0, 0): "(3,1)", (0, 1, 0): "(3b,1)", (0, 0, 1): "(1,2)", (0, 0, 0): "(1,1)"}.get((*a[i], b[i]))
            if rep:                                                        # a field and its antiparticle are one matter field: write one of the two
                f = 1 if rep in ("(3,2)", "(3,1)") or rep in ("(1,2)", "(1,1)") and y[i] > 0 else .5 if y[i] == 0 and rep[1] == "1" else 0
                if f:
                    out[rep, float(y[i])] += 2 * f * m[i]
        return dict(sorted(out.items())), sorted({round(float(q) % 1, 2) % 1 for q in em})
    t, ch = table(Ph, mh)
    print("   matter fields by (colour, weak), 6 Y:", {f"{r} {y:g}": round(float(v), 3) for (r, y), v in t.items()})
    print("   electric charges of matter modulo 1:", ch)
    a, b, y = np.round(Ph @ col.T).astype(int), np.round(Ph @ wk).astype(int), np.round(6 * Ph @ Y, 2)
    one = [2 * float(mh[(a == z).all(1) & (b == 1) & (y == q)].sum()) for z, q in (((1, 0), 1), ((0, 1), -1))]
    print("   D = 6, matter handedness: quark doublets and doublets of opposite charges", one)
    r, k, T = states(name, cut[0], x)                                      # the D = 4 string with the same V: three planes, right E6, only the first A2 removed
    q = Counter(z for z in species(np.vstack([r[k == 1], T]), col, wk, w) if z)
    f3 = [i for i, (_, s) in enumerate(algebra(r[k == 0])) if len(s) == 2 and np.abs(s).sum(0)[o[cut[1]]:o[cut[1]] + 3].min() > .5]
    print(f"   D = 4 with the same V: left-handed quark doublets {3 * q['Q']}, left-handed doublets of opposite charges {3 * q['~Q']}; the second removed A2 is there a hidden SU(3): {len(f3) == 1}")
    assert one[0] == one[1] > 0 and 3 * q["Q"] == 3 and not q["~Q"] and len(f3) == 1
    return rows


if __name__ == "__main__":
    d = json.loads(DATA.read_text())
    for text, key, cut in (("left element of M20", "model k_Y 8/3, vacuum of the rule", (4, 2)), ("left element of the string c 36, whole charges in D = 4", "model with half turn, k_Y 17/3", (4, 2))):
        m = d[key]
        x = [np.round(18 * np.array(v)) / 18 for v in m["x"]]                  # stored with nine decimals
        study(text, m["case"].split()[0], cut, x, np.round(6 * np.array(m["w"])) / 6)
