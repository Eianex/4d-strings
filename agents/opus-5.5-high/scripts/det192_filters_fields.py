"""Exact labels of all Standard Model multiplets of the (2, 2, 10/3) models on det 192.

Label of a field: (36 p.b_j for a basis b of L', 6 P_R.a_i for the simple roots of E6, 6 r), all integers.
Relations: every root (0, a, -e_i) in the support of the lowered current dX_i. W = (0, 0, (1, 1, 1)).
A symmetry must commute with the diagonal colour and weak groups, so it is trivial on the six half roots: relations too.
Run: PYTHONPATH=<repo>/src;. python FILE right            order of W (no model needed)
     PYTHONPATH=<repo>/src;. python FILE dump DIR [i ...]  one file per entry of data/index_audit.json
"""

import json
import pickle
import sys
import time
from collections import Counter
from pathlib import Path

import det192_tests_rules as ru
import det192_tests_scan as sc
import index_audit_rank22 as r22
import index_audit_y as iy
import numpy as np

DATA = Path(__file__).resolve().parents[1] / "data"
LIMIT = 200


def memory():
    import ctypes
    from ctypes import wintypes as w

    class C(ctypes.Structure):
        _fields_ = [("cb", w.DWORD), ("f", w.DWORD), ("peak", ctypes.c_size_t), ("ws", ctypes.c_size_t),
                    *[(f"x{i}", ctypes.c_size_t) for i in range(6)]]
    c = C()
    c.cb = ctypes.sizeof(c)
    k = ctypes.windll.kernel32
    k.GetCurrentProcess.restype = w.HANDLE
    ctypes.windll.psapi.GetProcessMemoryInfo.argtypes = [w.HANDLE, ctypes.c_void_p, w.DWORD]
    ctypes.windll.psapi.GetProcessMemoryInfo(k.GetCurrentProcess(), ctypes.byref(c), c.cb)
    return c.ws / 2**20


def guard():
    if memory() > LIMIT:
        sys.exit(f"stopped: {memory():.0f} MB")


def entries():
    return json.loads((DATA / "index_audit.json").read_text())["three families at (2, 2, 10/3)"]


def lowered(right):
    """[(plane, root)] with a.d = phi_i mod 1."""
    pco = json.loads((DATA / "det192_tests_pco.json").read_text())["support"]
    out = []
    for i, x in enumerate(pco):
        x = np.array(x, float)
        t = x @ ru.C @ right.d - ru.PHI[i]
        s = -x @ ru.C @ right.d - ru.PHI[i]
        if np.abs(t - np.round(t)).max() < 1e-6:
            out += [(i, a) for a in x]
        else:
            assert np.abs(s - np.round(s)).max() < 1e-6
            out += [(i, -a) for a in x]
    return out


def smith(rows, n):
    """(d, V): U rows V = diag(d), V unimodular (columns = new coordinates). Exact."""
    a = [[int(x) for x in r] for r in rows if any(r)]
    v = [[int(i == j) for j in range(n)] for i in range(n)]
    d, t = [], 0
    while t < len(a) and t < n:
        best = min(((abs(a[i][j]), i, j) for i in range(t, len(a)) for j in range(t, n) if a[i][j]), default=None)
        if best is None:
            break
        _, i, j = best
        a[t], a[i] = a[i], a[t]
        for r in (*a, *v):
            r[t], r[j] = r[j], r[t]
        p, clean = a[t][t], True
        for i in range(t + 1, len(a)):
            q = a[i][t] // p
            if q:
                a[i] = [x - q * y for x, y in zip(a[i], a[t], strict=True)]
            clean &= a[i][t] == 0
        for j in range(t + 1, n):
            q = a[t][j] // p
            if q:
                for r in (*a, *v):
                    r[j] -= q * r[t]
            clean &= a[t][j] == 0
        if not clean:
            continue
        bad = next((i for i in range(t + 1, len(a)) if any(x % p for x in a[i][t + 1:])), None)
        if bad is not None:
            a[t] = [x + y for x, y in zip(a[t], a[bad], strict=True)]
            continue
        d.append(abs(p))
        t += 1
        a = a[:t] + [r for r in a[t:] if any(r)]
    return d + [0] * (n - len(d)), v


def basis(rows):
    """Integer basis (Hermite) of the lattice of the rows, and coordinates function."""
    a, out, n = [list(map(int, r)) for r in {tuple(r) for r in rows}], [], len(rows[0])
    for j in range(n):
        while True:
            c = [r for r in a if r[j]]
            if len(c) < 2:
                break
            p = min(c, key=lambda r: abs(r[j]))
            a = [r if r is p or not r[j] else [x - (r[j] // p[j]) * y for x, y in zip(r, p, strict=True)] for r in a]
            a = [list(r) for r in {tuple(r) for r in a if any(r)}]
        if c:
            out.append((j, c[0]))
            a = [r for r in a if r is not c[0] and r != c[0]]

    def co(x):
        x, z = [int(t) for t in x], []
        for j, b in out:
            q, rest = divmod(x[j], b[j])
            assert rest == 0
            z.append(q)
            x = [s - q * t for s, t in zip(x, b, strict=True)]
        assert not any(x)
        return z
    return [b for _, b in out], co


def right_only():
    """Order of W among all labels that the right movers can carry (any sector)."""
    right = ru.Right()
    low = lowered(right)
    for i in range(3):
        print("plane", i, "roots", sum(j == i for j, _ in low))
    w = np.linalg.inv(ru.C)
    gen = [np.r_[np.round(6 * x @ ru.C), 0, 0, 0] for x in w]                         # E6*
    gen += [np.r_[np.round(6 * right.d @ ru.C), 1, 1, 4]]                             # theta
    gen += [np.r_[np.zeros(6), 6 * np.eye(3)[i]] for i in range(3)]
    rel = [np.r_[np.round(6 * a @ ru.C), -6 * np.eye(3)[i]] for i, a in low]
    b, co = basis([list(map(int, r)) for r in gen])
    d, v = smith([co(r) for r in rel], len(b))
    ww = co([0] * 6 + [6] * 3)
    z = [sum(x * v[i][j] for i, x in enumerate(ww)) for j in range(len(b))]
    print("invariant factors of the right labels", d, "W", [x % m if m else x for x, m in zip(z, d, strict=True)])
    return d, z


KIND = {(1, 0, 1, 1): "Q", (0, 1, 0, -4): "u", (0, 1, 0, 2): "d", (0, 0, 1, -3): "L", (0, 0, 0, 6): "e", (0, 0, 0, 0): "1"}


def bar(t):
    return (t[1], t[0], t[2], -t[3])


def peel(c):
    """Weights {(l1, l2, 2T, 6Y): n} to irreps of SU(3) x SU(2)."""
    c, out = Counter(c), Counter()
    while c:
        t = max(c, key=lambda t: (t[0] + t[1], t[2], t[0], t[3]))
        n = c[t]
        out[t] += n
        a, b, j, y = t
        for (x, z), m in su3(a, b).items():
            for s in range(-j, j + 1, 2):
                k = (x, z, s, y)
                c[k] -= n * m
                assert c[k] >= 0, (t, k)
                if not c[k]:
                    del c[k]
    return out


def su3(a, b, memo={}):  # noqa: B006
    if (a, b) not in memo:
        out = Counter()
        for m13 in range(b, a + b + 1):                                                # Gelfand-Tsetlin
            for m23 in range(b + 1):
                for m in range(m23, m13 + 1):
                    w1, w2, w3 = m, m13 + m23 - m, a + 2 * b - m13 - m23
                    out[w1 - w2, w2 - w3] += 1
        memo[a, b] = out
    return memo[a, b]


def fields(right, r):
    row = {"type": r["lattice"], "class": r["class"], "levels": [2, 2], "ties": [1, 1], "group": r["group"],
           "colour": r["colour"], "weak": r["weak"], "F": r["F (14 | 8)"]}
    r22.classes = lambda d, t: {r["class"]: np.array(r["216 h"]) / 216}
    return sc.from_audit(right, "", row)


def labels(f):
    lift = iy.Hit.lift
    b = (lift.big @ lift.proj22) * iy.FLAT
    p = r22.whole(36 * f.p @ b.T)
    return np.hstack([p, r22.whole(6 * f.pr @ ru.C), f.r]), r22.whole(36 * f.roots @ b.T), r22.whole(36 * f.halves @ b.T)


def pieces(f, lab):
    """{(type, exact label modulo the half roots)}: list of (type, representative label, n, states)."""
    h = f.halves
    proj = np.eye(22) - h.T @ np.linalg.solve(h @ h.T, h)
    key = np.round((f.p @ proj) @ ru.HASH, 3)
    q = np.stack([f.p @ (h[1] + h[3]), f.p @ (h[0] + h[2]), f.p @ (h[4] + h[5]), 6 * f.p @ f.y], 1)
    q = np.round(q).astype(int)
    grp = {}
    for i, k in enumerate(zip(key.tolist(), map(bytes, lab[:, 22:]), strict=True)):
        grp.setdefault(k, []).append(i)
    out = []
    for ids in grp.values():
        for t, n in peel(Counter(tuple(q[i].tolist()) for i in ids)).items():
            out.append((t, lab[ids[0]].tolist(), n, ids))
    return out, q


def dump(d, todo):
    right, low = ru.Right(), None
    low = lowered(right)
    rel = [[0] * 22 + np.round(6 * a @ ru.C).astype(int).tolist() + (-6 * np.eye(3, dtype=int)[i]).tolist()
           for i, a in low]
    es = entries()
    for i in todo or range(len(es)):
        out = Path(d) / f"{i}.pkl"
        if out.exists():
            continue
        t0 = time.time()
        try:
            f = fields(right, es[i])
            assert f.bad == 0, f"{f.bad} fields without P_R"
            lab, roots, halves = labels(f)
            ps, q = pieces(f, lab)
            good, _ = ru.monomials3(f)
            h = f.halves
            rq = np.round(np.stack([f.roots @ (h[1] + h[3]), f.roots @ (h[0] + h[2]), f.roots @ (h[4] + h[5]), 6 * f.roots @ f.y], 1)).astype(int)
            rec = {"entry": i, "name": f.name, "group": es[i]["group"], "pieces": ps, "roots": roots, "root q": rq, "halves": halves, "rel": rel,
                   "cubic": np.array(good, np.int16).reshape(-1, 3), "lab": lab, "q": q, "k": f.k}
            pickle.dump(rec, out.open("wb"))
            c = Counter()
            for t, _, n, _ in ps:
                c[t] += n
            print(i, f.name, "fields", len(f.p), "types", {str(KIND.get(t, t)): n for t, n in sorted(c.items())}, "cubic", len(good),
                  round(time.time() - t0, 1), "s", round(memory()), "MB", flush=True)
        except AssertionError as e:
            print(i, es[i]["lattice"], es[i]["class"], "FAILED", repr(e)[:200], flush=True)
        guard()


if __name__ == "__main__":
    if sys.argv[1] == "right":
        right_only()
    else:
        dump(sys.argv[2], [int(x) for x in sys.argv[3:]])
