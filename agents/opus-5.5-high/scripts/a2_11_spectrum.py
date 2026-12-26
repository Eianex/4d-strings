# ruff: noqa: E501
"""Engine run and reading of one model of a2_11_build.py (task a2-11-build).

run(code, right, shift): lift, modular closure of the 36 pairs, massless states of the six sectors
(integrality and positivity are asserted by the engine), level-matched states below zero mass.
Stored in /tmp/a2-11-build/model_CODE_RIGHT[_SHIFT].pkl; `read` turns the store into the tables of
the report (gauge group, representations by sector, anomalies).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python a2_11_build.py model CODE RIGHT [SHIFT]
"""

import pickle
import time
from collections import defaultdict
from fractions import Fraction as Fr

import a2_11_build as ab

from strings4d import front_a3 as fa


def below(orb):
    """Level-matched states below zero mass after the projection: {sector: {key: number}}."""
    out = {}
    for a in range(orb.N):
        acc = defaultdict(complex)
        for b in range(orb.N):
            for key, c in orb.expand(a, b, below=True).items():
                acc[key] += c / orb.N
        got = {}
        for key, c in acc.items():
            if abs(c) > 1e-6:
                assert abs(c.imag) < 1e-6 and abs(c.real - round(c.real)) < 1e-6, (a, key, c)
                got[key] = round(c.real)
        if got:
            out[a] = got
    return out


def run(ci, right, shift=None):
    t0 = time.time()
    codes = ab.all_codes()
    orb = ab.orbifold(codes[ci], right, name=f"A2^11 code {ci} | {right}")
    if isinstance(orb, str):
        print(orb)
        return
    mu = None if shift is None else [int(x) for x in shift.split(",")]
    orb, m = ab.with_lift(orb, mu)
    print("lift obstruction (I coordinates of lam):", m, "characters:", dict(orb.lift_z), flush=True)
    print("shift h:", orb.h, flush=True)
    res = {"code": codes[ci], "right": right, "shift": mu, "obstruction": m,
           "I": orb.I.basis * orb.ambient, "lats": {d: (lt.r, lt.det, lt.signature) for d, lt in orb.lats.items()}}
    name = ab.TMP / f"model_{ci}_{right}{'' if shift is None else '_' + shift.replace(',', '')}.pkl"
    try:
        res["closure"] = orb.closure_defect()
    except AssertionError as err:
        res["closure"] = f"failed: {err!r}"
    print("closure defect of the 36 pairs:", res["closure"], f"[{time.time() - t0:.0f} s]", flush=True)
    name.write_bytes(pickle.dumps(res))
    spec = {}
    for a in range(6):
        try:
            spec[a] = orb.sector(a)
        except AssertionError as err:
            spec[a] = f"failed: {err!r}"[:400]
        n = spec[a] if isinstance(spec[a], str) else sum(spec[a].values())
        print("sector", a, "massless states:", n, f"[{time.time() - t0:.0f} s]", flush=True)
    res["spec"] = spec
    name.write_bytes(pickle.dumps(res))
    try:
        res["below"] = below(orb)
    except AssertionError as err:
        res["below"] = f"failed: {err!r}"[:400]
    print("below zero mass:", res["below"] if isinstance(res["below"], str)
          else {a: sum(v.values()) for a, v in res["below"].items()}, f"[{time.time() - t0:.0f} s]", flush=True)
    name.write_bytes(pickle.dumps(res))
    if all(not isinstance(s, str) for s in spec.values()):
        print("supersymmetries:", fa.supersymmetries(orb, spec), "vectors by sector:",
              {a: sum(c.values()) for a, c in fa.gauge_bosons(spec).items()})


HALF = Fr(1, 2)


# ---------------------------------------------------------------------- reading
def su3_weights(a, b):
    """{Dynkin labels: multiplicity} of the SU(3) representation with highest weight (a, b)."""
    out, layer = {}, 0
    while a >= 0 and b >= 0:
        # the boundary of the weight diagram of (a, b), every weight of it once
        pts = set()
        w = (a, b)
        if a == 0 and b == 0:
            pts.add(w)
        steps = ([(-1, 2)] * 0)
        # walk the hexagon: subtract a1 = (2, -1) a times, a1 + a2 = (1, 1) b times, a2 = (-1, 2) ...
        path = [(-2, 1)] * a + [(-1, -1)] * b + [(1, -2)] * a + [(2, -1)] * b + [(1, 1)] * a + [(-1, 2)] * b
        for st in path:
            pts.add(w)
            w = (w[0] + st[0], w[1] + st[1])
        assert w == (a, b) and not steps
        for p in pts:
            out[p] = layer + 1
        if a == 0 or b == 0:
            # triangle: inner layers keep the multiplicity
            m = layer + 1
            inner = _triangle(a, b)
            for p in inner:
                out.setdefault(p, m)
            break
        a, b, layer = a - 1, b - 1, layer + 1
    return out


def _triangle(a, b):
    """All weights of the representation (a, 0) or (0, b) (multiplicity one each)."""
    pts = set()
    if b == 0:
        for i in range(a + 1):
            for j in range(a + 1 - i):
                k = a - i - j  # i boxes of weight (1,0), j of (-1,1), k of (0,-1)
                pts.add((i - j, j - k))
    else:
        for i in range(b + 1):
            for j in range(b + 1 - i):
                k = b - i - j
                pts.add((j - i, k - j))
    return pts


def dim(a, b):
    return (a + 1) * (b + 1) * (a + b + 2) // 2


def decompose(weights):
    """{(labels of three SU(3)): n} -> {((a,b),(a,b),(a,b)): multiplicity} by highest weights."""
    import itertools

    left = {k: v for k, v in weights.items() if v}
    out = {}
    while left:
        # a highest weight: dominant, with the largest height
        dom = [w for w in left if all(x >= 0 for x in w)]
        assert dom, left
        top = max(dom, key=lambda w: (sum(w), w))
        n = left[top]
        assert n > 0, (top, n)
        hw = ((top[0], top[1]), (top[2], top[3]), (top[4], top[5]))
        out[hw] = n
        ws = [su3_weights(*h) for h in hw]
        for (w1, m1), (w2, m2), (w3, m3) in itertools.product(*[w.items() for w in ws]):
            key = w1 + w2 + w3
            left[key] = left.get(key, 0) - n * m1 * m2 * m3
            assert left[key] >= 0, (hw, key)
            if not left[key]:
                del left[key]
    return out


def labels(res):
    """Matrix turning the charges on the I basis into the six Dynkin labels (cycles 2, 3, 6)."""
    import sympy as sp

    ib = sp.Matrix(res["I"])
    rows, at = [], 0
    for c in ab.CYCLES[11]:
        for i in range(2):
            s = sp.zeros(1, ib.cols)
            for k in range(c):
                s[2 * (at + k) + i] = 1
            x = ib.T.solve(s.T)  # s = x . I basis (exact: s lies in I)
            assert (x.T * ib - s).is_zero_matrix
            rows.append([Fr(int(v.p), int(v.q)) for v in x])
        at += c
    return rows


def read(name):
    from collections import Counter

    res = pickle.loads((ab.TMP / name).read_bytes())
    lab = labels(res)
    print("model:", res["right"], "shift", res["shift"], "closure", res["closure"], "lattices", res["lats"])
    print("below zero mass:", res["below"])
    table, ferm, allf = {}, Counter(), Counter()
    for a, st in res["spec"].items():
        by = defaultdict(dict)
        for (ch, r, _pl2), n in st.items():
            w = tuple(sum(x * c for x, c in zip(row, ch, strict=True)) for row in lab)
            assert all(x.denominator == 1 for x in w), w
            w = tuple(int(x) for x in w)
            by[r][w] = by[r].get(w, 0) + n
            if r[0] == HALF:
                allf[ch] += n
        for r, ws in sorted(by.items()):
            dec = decompose(ws)
            table[(a, r)] = dec
            if r[0] == HALF:
                for k, n in dec.items():
                    ferm[k] += n
    for (a, r), dec in table.items():
        if r[0] in (1, HALF):
            print("sector", a, "r", tuple(str(x) for x in r), "v.r", str(sum(Fr(x) * Fr(y) for x, y in zip(r, ab.RIGHTS[res["right"]][2], strict=True))),
                  " + ".join(f"{n} x ({dim(*k[0])},{dim(*k[1])},{dim(*k[2])}){k}" for k, n in sorted(dec.items())))
    cub, lin = fa.anomaly_tensors(allf)
    print("helicity +1/2 Weyl fermions:", sum(allf.values()), "cubic anomaly tensor:", dict(cub), "linear:", dict(lin))
    return res, table, ferm


if __name__ == "__main__":
    import sys

    read(sys.argv[1])
