# ruff: noqa: E501
"""Independent count of the massless states of the SU(3)^7 model of R7926 (task su3-7-breaking).

Does not import the engine (strings4d.front_a3) nor read its stored spectrum: lattice vectors only.
Left lattice E6^3 A2^2, classes (w, w + r1, w - r1, r2, r3), glued to right A2^3; g swaps E6 no. 2, 3 and
the two A2 (with a sign), shift h = (w4/3; w4/3, w4/3; 0, 0); right twist v = (1/6, 1/6, -1/3).
Left-movers: a in the first E6, s = b + c (exchanged pair, level 2), u = d - e (exchanged A2, level 2).
 U    roots (norm 2), projection e(p.h - q.v) = 1 with the exchange
 T1   p in I* + h, p^2 / 2 + N = 1/2;   T2  p in I2* + 2h, p^2 / 2 + N = 1, then g;   T3  p^2 / 2 + N = 1/2
Run: python FILE      (writes data/su3_7_spectrum.json)
"""

import itertools
import json
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

E6 = 2 * np.eye(6, dtype=int)
for i, j in [(0, 2), (2, 3), (1, 3), (3, 4), (4, 5)]:
    E6[i, j] = E6[j, i] = -1
A2 = np.array([[2, -1], [-1, 2]])
DEN = 36
W4 = np.linalg.inv(E6)[3]
G6, G2 = np.linalg.inv(E6)[0], np.linalg.inv(A2)[0]


def key(x):
    r = np.round(np.asarray(x, float) * DEN).astype(int)
    assert np.abs(r / DEN - x).max() < 1e-9
    return tuple(int(v) for v in r)


def ball(gram, off, top):
    """All x in Z^n + off with x.gram.x <= top."""
    n = len(gram)
    r = np.linalg.cholesky(gram).T
    out = []

    def go(i, x, left):
        if i < 0:
            out.append(x.copy())
            return
        c = sum(r[i, j] * x[j] for j in range(i + 1, n)) / r[i, i]
        w = max(left, 0) ** 0.5 / r[i, i]
        for z in range(int(np.ceil(-c - w - off[i] - 1e-9)), int(np.floor(-c + w - off[i] + 1e-9)) + 1):
            x[i] = z + off[i]
            go(i - 1, x, left - (r[i, i] * (x[i] + c)) ** 2 + 1e-12)

    go(n - 1, np.zeros(n), top + 1e-9)
    return out


def norm(g, x):
    return Fr(float(x @ g @ x)).limit_denominator(1000)


THETA = np.array([1, 2, 2, 3, 2, 1])  # highest root of E6
assert norm(E6, THETA) == 2 and (E6 @ THETA == np.array([0, 1, 0, 0, 0, 0])).all()
I6 = np.eye(6, dtype=int)
TRIPLES = [(I6[0], I6[2]), (I6[4], I6[5]), (I6[1], -THETA)]  # simple roots of SU(3)^3 left by w4/3


def labels6(x):
    """Dynkin labels of a weight of E6 under SU(3)^3 (a level-2 weight s = b + c pairs the same way)."""
    return tuple(int(round(float(x @ E6 @ r))) for t in TRIPLES for r in t)


def lab(a, s, u):
    return labels6(a) + labels6(s) + tuple(int(round(float(v))) for v in u @ A2)


def untwisted():
    out = {q: Counter() for q in ("V", "1/6", "-1/3")}
    roots, r2, z6, z2 = [x for x in ball(E6, np.zeros(6), 2) if x.any()], [x for x in ball(A2, np.zeros(2), 2) if x.any()], np.zeros(6), np.zeros(2)
    assert (len(roots), len(r2)) == (72, 6)
    want = {"V": (Fr(0), 1), "1/6": (Fr(1, 6), 2), "-1/3": (Fr(2, 3), 1)}
    for x in roots:
        ph = Fr(float(x @ E6 @ W4) / 3).limit_denominator(6) % 1
        for q, (t, m) in want.items():
            if ph == t:
                out[q][lab(x, z6, z2)] += m
            for sign in (Fr(0), Fr(1, 2)):  # x on E6 no. 2 plus / minus x on no. 3
                if (ph + sign) % 1 == t:
                    out[q][lab(z6, x, z2)] += m
    for x in r2:  # x on A2 no. 1 plus / minus -x on no. 2
        for q, (t, m) in want.items():
            for sign in (Fr(0), Fr(1, 2)):
                if sign == t:
                    out[q][lab(z6, z6, x)] += m
    # Cartans: 6 + 6 + 2 invariant, 8 odd (phase 1/2, not among the three planes)
    out["V"][(0,) * 14] += 14
    return out


def shifted(k, scale=1, top=2.0):
    """{class: vectors} of E6* + scale * k * w4 / 3 with norm <= top."""
    return {c: ball(E6, c * G6 + scale * k * W4 / 3, top) for c in range(3)}


def halves(k):
    """T1 and T3: p = (a, s/2, s/2, u/2, -u/2), cls(s) = -cls(a), a^2 + s^2/2 + u^2/2 = 1 (or 0 with N = 1/2)."""
    a_, s_ = shifted(k, 1, 1.0), shifted(k, 2, 2.0)
    u_ = [ball(A2, c * G2, 2.0) for c in ((0,) if k == 3 else range(3))]  # T3: u in A2 when the right part is 0
    out, osc = Counter(), 0
    for w in range(3):
        for a, s in itertools.product(a_[w], s_[-w % 3]):
            for u in itertools.chain(*u_):
                n = norm(E6, a) + (norm(E6, s) + norm(A2, u)) / 2
                if n == 1:
                    out[lab(a, s, u)] += 1
                if n == 0:
                    osc += 8  # one half-integer oscillator in the 8 rotated left directions
                    out[lab(a, s, u)] += 8
    return out, osc


def second():
    """T2: p = (a, b, c, d, e), cls a + cls b + cls c = 0, norm 2; pairs (b, c) != (c, b) give one state each."""
    e_ = shifted(2, 1, 2.0)
    u_ = [x for c in range(3) for x in ball(A2, c * G2, 2.0)]
    pairs, fixed = Counter(), Counter()
    flat = [(c, x, norm(E6, x)) for c in range(3) for x in e_[c]]
    lo = min(n for *_, n in flat)
    print("T2: smallest norm in E6* + 2 w4/3:", lo, "number", sum(n == lo for *_, n in flat))
    us = [(d, e, norm(A2, d) + norm(A2, e)) for d in u_ for e in u_]
    for (ca, a, na), (cb, b, nb), (cc, c, nc) in itertools.product(flat, repeat=3):
        if (ca + cb + cc) % 3 or na + nb + nc > 2:
            continue
        for d, e, nd in us:
            if na + nb + nc + nd != 2:
                continue
            k = lab(a, b + c, d - e)
            if key(b) == key(c) and key(d) == key(-e):
                ph = Fr(float(a @ E6 @ W4 + (b + c) @ E6 @ W4) / 3).limit_denominator(36) % 1
                fixed[k, ph] += 1
            else:
                pairs[k] += 1
    assert all(v % 2 == 0 for v in pairs.values())
    return Counter({k: v // 2 for k, v in pairs.items()}), fixed


def su3(a, b):
    out = Counter()
    for p, q in itertools.product(range(b, a + b + 1), range(b + 1)):
        for s in range(q, p + 1):
            n = (s, p + q - s, a + 2 * b - p - q)
            out[n[0] - n[1], n[1] - n[2]] += 1
    return out


def reps(cont):
    """Decompose a Counter of 14 Dynkin labels into SU(3)^7 representations."""
    left, out = Counter(cont), Counter()
    while left:
        top = max(left, key=lambda w: (sum(w), w))
        n = left[top]
        assert n > 0 and min(top) >= 0
        out[top] += n
        for ws in itertools.product(*[su3(top[2 * i], top[2 * i + 1]).items() for i in range(7)]):
            k = sum((w for w, _ in ws), ())
            left[k] -= n * int(np.prod([m for _, m in ws]))
            assert left[k] >= 0
            if not left[k]:
                del left[k]
    return out


def show(r):
    n = {(0, 0): "1", (1, 0): "3", (0, 1): "3b", (1, 1): "8", (2, 0): "6", (0, 2): "6b"}
    return "(" + ",".join(n[r[2 * i], r[2 * i + 1]] for i in range(7)) + ")"


def bar(r):
    return tuple(x for i in range(7) for x in (r[2 * i + 1], r[2 * i]))


def dim(r):
    return int(np.prod([(r[2 * i] + 1) * (r[2 * i + 1] + 1) * (r[2 * i] + r[2 * i + 1] + 2) // 2 for i in range(7)]))


def anomaly(tot):
    idx = {(1, 0): 1, (0, 1): -1, (1, 1): 0, (0, 0): 0, (2, 0): 7, (0, 2): -7}
    return [sum(n * idx[r[2 * i], r[2 * i + 1]] * dim(r) // ((r[2 * i] + 1) * (r[2 * i + 1] + 1) * (r[2 * i] + r[2 * i + 1] + 2) // 2) for r, n in tot.items()) for i in range(7)]


def main():
    u = untwisted()
    ru = {q: reps(c) for q, c in u.items()}
    for q, c in ru.items():
        print("U", q, {show(r): n for r, n in c.items()})
    t1, o1 = halves(1)
    rt1 = reps(t1)
    print("T1", {show(r): n for r, n in rt1.items()}, "oscillator states", o1)
    pairs, fixed = second()
    print("T2 pairs", sum(pairs.values()), "fixed", sum(fixed.values()), "phases of the fixed ones", Counter(p for (_, p), n in fixed.items() for _ in range(n)))
    t3, o3 = halves(3)
    print("T3 weights", sum(t3.values()), "oscillator states", o3)
    adj = Counter({w: n for w, n in t3.items() if (sum(w[6:8]) * 0 + (w[6] - w[7]) % 3, (w[8] - w[9]) % 3) == (0, 0)})
    rad = reps(adj)
    rest = reps(t3 - adj)
    print("T3 weights as representations", {show(r): n for r, n in (rad + rest).items()})
    # the only undetermined signs: which fixed states of T2 survive (one sign) and which orientation in T3
    phases = sorted({p for _, p in fixed})
    ok = []
    for keep in itertools.chain([()], [(p,) for p in phases]):
        for ori in list(rest) + [None]:
            t2 = reps(pairs + Counter({k: n for (k, p), n in fixed.items() if p in keep}))
            tot = ru["1/6"] + ru["-1/3"] + rt1 + t2 + rad + (Counter({ori: 1}) if ori else Counter())
            an = anomaly(tot)
            print("T2 fixed phase kept", [str(p) for p in keep], "T3", show(ori) if ori else None, "anomalies", an, "chiral fields", sum(n * dim(r) for r, n in tot.items()))
            if not any(an):
                ok.append((t2, ori, tot))
    assert len(ok) == 1, "the free signs are not fixed by the anomalies"
    t2, ori, tot = ok[0]
    nv = sum(n * dim(r) for r, n in ru["V"].items())
    nc = sum(n * dim(r) for r, n in tot.items())
    print("vectors", nv, "chiral", nc, "left-handed fermions with gauginos", nv + nc)
    fields = [(s, r, n) for s, c in (("U1/6", ru["1/6"]), ("U-1/3", ru["-1/3"]), ("T1", rt1), ("T2", t2), ("T3", rad + Counter({ori: 1}))) for r, n in sorted(c.items())]
    for s, r, n in fields:
        print(f"  {s:6s} {n} {show(r)}")
    Path(__file__).parent.parent.joinpath("data/su3_7_spectrum.json").write_text(json.dumps(
        {"what": "massless chiral fields of the SU(3)^7 model, derived by su3_7_check.py from lattice vectors", "order": "SU(3)^3 of the first E6 (level 1), SU(3)^3 of the exchanged pair (level 2), Z (level 2); Dynkin labels",
         "levels": [1, 1, 1, 2, 2, 2, 2], "fields": [[s, list(r), n] for s, r, n in fields]}, indent=0))


if __name__ == "__main__":
    main()
