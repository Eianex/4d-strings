# ruff: noqa: E501, E741, E731, UP031, B007, F841
"""Second code for T1 and T2 (task t2-vacuum): spectrum, anomalies and cubic top from the glue code of A3^8, without strings4d.

Left lattice: A3^8 in R^32 with the octacode-type glue [3(2001011)] generated here.  The model definition is read from data/t2_vacuum_defs.json
(plane u, w and left shift s in simple-root coordinates).  I* = projection of L on the complement of (u, w); right lattice N* = dual of A2 + D4 in
R^3 + R^4; the glue I*/I = N*/N is rebuilt here from the norms.  Massless left-handed fermions of the sector k: p_L^2 = 2, p_R^2 + r^2 = 1 with
r = q + k v, q half-integral of even sum and helicity +1/2, and the projection
  p_L.s - p_R.phi - r.v - k (s^2 - phi^2 - v^2)/2 = 0 mod 1,   v = (1/6, 1/3, -1/2),   phi = (0, 2, -2; 0, 3, 2, 1)/6.
Run: python FILE DEFS.json 1|2 [TABLE.json from t2_vacuum_dump.py]   (numpy only)
"""

import itertools
import json
import sys
from collections import Counter
from fractions import Fraction as Fr

import numpy as np

V = np.array([0, 1 / 6, 1 / 3, -1 / 2])
PHI = np.array([0, 2, -2, 0, 3, 2, 1]) / 6


def reduce_int(rows):
    """Echelon basis of an integer row lattice."""
    rows, out = [list(map(int, r)) for r in rows], []
    for c in range(len(rows[0])):
        while sum(1 for r in rows if r[c]) > 1:
            p = min((r for r in rows if r[c]), key=lambda r: abs(r[c]))
            rows = [r if r is p else [a - (r[c] // p[c]) * b for a, b in zip(r, p, strict=True)] for r in rows]
        p = next((r for r in rows if r[c]), None)
        if p is not None:
            out.append(p)
            rows = [r for r in rows if r is not p]
        rows = [r for r in rows if any(r)]
    return np.array(out)


def lll(b, delta=0.99):
    b = b.astype(float).copy()
    n, k = len(b), 1

    def gs():
        q, r = np.linalg.qr(b.T)
        return r

    r = gs()
    while k < n:
        for j in range(k - 1, -1, -1):
            m = np.round(r[j, k] / r[j, j])
            if m:
                b[k] -= m * b[j]
                r[:, k] -= m * r[:, j]
        if r[k, k] ** 2 + r[k - 1, k] ** 2 >= delta * r[k - 1, k - 1] ** 2:
            k += 1
        else:
            b[[k - 1, k]] = b[[k, k - 1]]
            r = gs()
            k = max(k - 1, 1)
    return b


def shell(b, centre, norm):
    """All x in centre + Z b with x.x = norm (level by level, vectorised)."""
    q, r = np.linalg.qr(b.T)
    c = q.T @ centre
    n = len(b)
    co, used = np.zeros((1, 0)), np.zeros(1)
    for i in range(n - 1, -1, -1):
        mid = -(c[i] + (co @ r[i, i + 1:] if co.shape[1] else 0)) / r[i, i]
        mid = np.broadcast_to(mid, (len(co),))
        rad = np.sqrt(np.maximum(norm + 1e-9 - used, 0)) / abs(r[i, i])
        lo, hi = np.ceil(mid - rad - 1e-12).astype(int), np.floor(mid + rad + 1e-12).astype(int)
        cnt = np.maximum(hi - lo + 1, 0)
        idx = np.repeat(np.arange(len(co)), cnt)
        z = lo[idx] + np.arange(len(idx)) - np.repeat(np.cumsum(cnt) - cnt, cnt)
        used = used[idx] + ((z - mid[idx]) * r[i, i]) ** 2
        co = np.c_[z, co[idx]]
        assert len(co) < 6e6
    x = centre + co @ b
    return x[np.abs((x * x).sum(1) - norm) < 1e-7]


def main(defs, which, table=None):
    d = json.loads(open(defs).read())[which]
    root = np.zeros((24, 32))
    for f in range(8):
        for i in range(3):
            root[3 * f + i, 4 * f + i], root[3 * f + i, 4 * f + i + 1] = 1, -1
    vec = lambda z: np.array([float(Fr(x)) for x in z]) @ root  # noqa: E731
    u, w, s = vec(d["u"]), vec(d["w"]), vec(d["s"])
    glue = [np.zeros(4), np.array([1, 1, 1, -3]) / 4, np.array([1, 1, -1, -1]) / 2, np.array([3, -1, -1, -1]) / 4]
    best = None
    for word in ([2, 0, 0, 1, 0, 1, 1], [1, 1, 0, 1, 0, 0, 2]):
        gens = [np.concatenate([glue[c] for c in [3, *word[-k:], *word[:-k]]]) for k in range(1, 8)]
        gen = np.array([*root, *gens])
        base = reduce_int(np.round(gen * 4)) / 4
        g = base @ base.T
        ok = np.abs(g - np.round(g)).max() < 1e-9 and abs(np.linalg.det(g) - 1) < 1e-6
        inl = lambda x, base=base: np.abs(base @ x - np.round(base @ x)).max() < 1e-9  # noqa: E731
        if ok and inl(u) and inl(w):
            best = base
    assert best is not None, "u, w are not in the lattice"
    base = best
    print("Niemeier lattice: det 1, even", all(round(x) % 2 == 0 for x in np.diag(base @ base.T)), " u.u w.w u.w =", u @ u, w @ w, u @ w)
    f = np.array([u, w])
    pr = np.eye(32) - f.T @ np.linalg.inv(f @ f.T) @ f
    dual = lll(reduce_int(np.round(base @ pr * 48)) / 48)  # I* = projection of L
    gram = dual @ dual.T
    print("rank and det of I*:", len(dual), 1 / np.linalg.det(gram), " s in the span:", np.abs(s @ f.T).max() < 1e-9, " s^2 =", s @ s)
    ibas = np.linalg.inv(gram) @ dual  # basis of I
    # classes of I*/I as p.p mod 2 and inner products with I* mod 1
    cls = lambda p: tuple(np.round((p @ dual.T) * 12).astype(int) % 12)  # noqa: E731
    reps = {}
    for a in itertools.product(range(-1, 2), repeat=3):
        for c in itertools.combinations(range(22), 3):
            p = sum(x * dual[i] for x, i in zip(a, c, strict=True))
            reps.setdefault(cls(p), p)
        if len(reps) == 12:
            break
    lc = list(reps)
    assert len(lc) == 12
    # right classes: A2* / A2 (3) x D4* / D4 (4)
    a2 = [np.zeros(3), np.array([1, 1, -2]) / 3, np.array([2, -1, -1]) / 3]
    d4 = [np.zeros(4), np.array([1, 0, 0, 0]), np.full(4, 0.5), np.array([0.5, 0.5, 0.5, -0.5])]
    rc = [np.r_[x, y] for x in a2 for y in d4]
    rb = np.array([[1, -1, 0, 0, 0, 0, 0], [0, 1, -1, 0, 0, 0, 0], [0, 0, 0, 1, -1, 0, 0], [0, 0, 0, 0, 1, -1, 0], [0, 0, 0, 0, 0, 1, -1], [0, 0, 0, 0, 0, 1, 1]], float)
    in_n = lambda p: np.abs(np.linalg.lstsq(rb.T, p, rcond=None)[0] - np.round(np.linalg.lstsq(rb.T, p, rcond=None)[0])).max() < 1e-9  # noqa: E731
    rcls = lambda p: next(i for i, x in enumerate(rc) if in_n(p - x))  # noqa: E731
    b = lambda x, y: (x @ y) % 1  # noqa: E731
    order = lambda p, z: next(n for n in range(1, 13) if z(n * p))  # noqa: E731
    in_i = lambda p: cls(p) == cls(0 * p)  # noqa: E731
    g3 = next(reps[c] for c in lc if order(reps[c], in_i) == 3)
    g2 = [reps[c] for c in lc if order(reps[c], in_i) == 2]
    near = lambda x, m=1: abs((x + 1e-9) % m) < 1e-6  # noqa: E731
    maps = []
    for r3 in rc:
        for r2, r2b in itertools.permutations([r for r in rc if order(r, in_n) == 2], 2):
            if order(r3, in_n) == 3 and near(g3 @ g3 - r3 @ r3, 2) and near(g2[0] @ g2[0] - r2 @ r2, 2) and near(g2[1] @ g2[1] - r2b @ r2b, 2) and near(g2[0] @ g2[1] - r2 @ r2b):
                maps.append((r3, r2, r2b))
    print("glue maps:", len(maps))
    r3, r2, r2b = maps[0]
    gl = {cls(x * g3 + y * g2[0] + z * g2[1]): x * r3 + y * r2 + z * r2b for x in range(3) for y in range(2) for z in range(2)}
    assert len(gl) == 12
    lev = s @ s - PHI @ PHI - V @ V
    print("level matching 6 (s^2 - phi^2 - v^2) / 2 in Z:", round(6 * lev / 2, 9))
    fields, gauge, un = [], [], 0
    for k in range(6):
        left = shell(dual, k * s, 2.0) if k else shell(dual, 0 * s, 2.0)
        spins = []
        for q in itertools.product(np.arange(-3.5, 4), repeat=3):
            for h in (0.5,):
                if round(h + sum(q)) % 2 == 0:
                    r = np.array([h, *q]) + k * V
                    if r @ r <= 1 + 1e-9:
                        spins.append(r)
        for p in left:
            c = gl[cls(p - k * s)]
            if k == 0 and in_i(p) and near(p @ s):
                gauge.append(p)
            for r in spins:
                for q in shell(lll(np.array(rb)), c + k * PHI, 1 - r @ r) if 1 - r @ r > 1e-9 else ([np.zeros(7)] if np.abs(shell(rb, c + k * PHI, 0.0)).size else []):
                    if near(p @ s - q @ PHI - r @ V - k * lev / 2):
                        if k == 0 and abs(r @ r - 1) < 1e-9 and np.abs(r[1:] - r[1]).max() < 1e-9 and r[1] == 0.5 * np.sign(r[1]) and near(r[1:] @ V[1:]) and in_i(p):
                            un += 1  # gaugino
                            continue
                        fields.append((k, p, r[1:] + 0.5, q))
    print("roots", len(gauge), " gauginos seen among the untwisted states", un, " left-handed matter by sector", Counter(x[0] for x in fields))
    P = np.array([x[1] for x in fields])
    print("T = |sum of charges| =", np.abs(P.sum(0)).max(), " max |sum q q q| =", np.abs(np.einsum("ai,aj,ak->ijk", P, P, P)).max())
    rr = np.array(gauge)
    # sum over fields of q q restricted: mixed U(1)-G-G anomalies are contained in sum q q q; gravitational one in T
    if table:
        t = json.loads(open(table).read())
        bas = np.array([[float(Fr(x)) for x in r] for r in d["charge basis"]]) @ root
        mine = Counter((tuple(np.round(bas @ p * 6).astype(int)), k, tuple(np.round(h * 6).astype(int))) for k, p, h, _ in fields)
        old = Counter((tuple(int(6 * Fr(x)) for x in f["q"]), f["t"], tuple(int(6 * Fr(x)) for x in f["h"])) for f in t["fields"])
        print("same (charge, sector, H-momentum) list as the census engine:", mine == old, len(mine), " roots:", len(rr), len(t["roots"]))
        gi = np.array([[float(Fr(x)) for x in r] for r in t["gi"]])
        toleft = lambda q: np.array([float(Fr(x)) for x in q]) @ gi @ bas  # noqa: E731
        e = [toleft(z) for z in t["colour and weak"]] + [toleft(t["Y"])]
        lab = [tuple(np.round([p @ z for z in e], 6)) for p in P]
        hw = Counter(x for x in lab if min(x[:3]) >= 0)
        net = {x: n - hw.get((x[1], x[0], x[2], -x[3]), 0) for x, n in hw.items()}
        print("k_Y =", 2 * e[3] @ e[3], " net:", {k: v for k, v in net.items() if v > 0})
        qs = [i for i, x in enumerate(lab) if x[2] == 1 and abs(x[3] - 1 / 6) < 1e-5]
        us = [i for i, x in enumerate(lab) if abs(x[3] + 2 / 3) < 1e-5]
        hs = [i for i, x in enumerate(lab) if x[0] == x[1] == 0 and x[2] == -1 and x[3] == 0.5]
        tr = []
        for i, j, k in itertools.product(qs, us, hs):
            if np.abs(P[i] + P[j] + P[k]).max() < 1e-6:
                h = fields[i][2] + fields[j][2] + fields[k][2]
                r = fields[i][3] + fields[j][3] + fields[k][3]
                tr.append((i, k, tuple(np.round(h, 6)), float(np.abs(r).max())))
        print("Q u^c H with zero left momentum (one colour state each):", len(tr) // 3, " H-momentum sums", Counter(x[2] for x in tr), " max |right momentum| =", max(x[3] for x in tr))
    return fields


if __name__ == "__main__":
    main(*sys.argv[1:])
