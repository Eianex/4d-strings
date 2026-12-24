r"""Order-3 quotients that move the fixed points (task quotient-three).

In the 6A frames of e6_sixa_shifts.CLASSES (exchange times order-3 Weyl elements, D_1 = 3 or 1) the
group H1 = N / (1 - theta) Gamma can have 3-torsion. Every order-3 shift s with a class different
from 0 in H1 is listed, modulo Gamma and sign: s = c.b/3 with c (theta - 1) = 0 mod 3. For each one
that can be level matched, the lattice Gamma' = {p.s integer} + Z s:
    det I' (I' = invariant part; D_1^2 = det(1 - theta on N) / det I'),
    level-2 colour x weak x F in I' : a, b, w charges of norm 1 of left vectors of norm 2,
    a.b = -1/2, w orthogonal to both, F in I', F^2 = 4, F.(a, b, w) = (1, 0, 1).
If I'^perp contains roots, theta is inner on them and part of the Cartan is hidden: the test is made
with theta' = theta w, w in the Weyl group of those roots, which fixes a chamber. theta and theta'
differ by a shift, and I'' = fixed lattice of theta' carries the full maximal torus.
The test does not use the shift h of theta nor the phases: it is a necessary condition for all h.
Needs verify_sixa_frames.py, e6_sixa_shifts.py, e6_sixa_classes.py of local-sixa-exchange (3027b75a)
and the z6i-class files named in quotient_three.py.
Run: python FILE [class names; NAME:N for N random shifts]
"""

import itertools
import json
import sys
import time
from collections import Counter
from pathlib import Path

import e6_sixa_shifts as sh
import numpy as np
import verify_sixa_frames as vf
from quotient_three import rank3
from verify_610_hamiltonian import short

from strings4d.front_a3 import _lll
from strings4d.leech import _int_row_reduce

OUT = Path(__file__).parents[1] / "data/quotient_three_flux.json"
ONE = np.eye(28, dtype=int)


def null3(m):
    """Basis of {c: c m = 0 mod 3}."""
    n, k = np.shape(m)
    a, r = np.hstack([np.array(m, int) % 3, np.eye(n, dtype=int)]), 0
    for c in range(k):
        p = next((i for i in range(r, n) if a[i, c]), None)
        if p is None:
            continue
        a[[r, p]] = a[[p, r]]
        a[r] = a[r] * a[r, c] % 3
        for i in range(n):
            if i != r:
                a[i] = (a[i] - a[i, c] * a[r]) % 3
        r += 1
    return a[r:, k:]


def kernel(m):
    """Primitive basis of the integer c with c m = 0 (m rational, denominator a divisor of 18)."""
    r = np.round(18 * np.array(m, float))
    assert np.abs(r - 18 * np.array(m, float)).max() < 1e-5
    m = r.astype(np.int64)
    _, u, r = _int_row_reduce(np.array(m).astype(object).tolist())
    return np.array([[int(x) for x in y] for y in u[r:]], dtype=np.int64)


def reduce(b, g):
    return np.round(np.array(_lll((b @ g @ b.T).astype(float)).tolist(), float)).astype(int) @ b


def norm(x, g):
    return np.einsum("ni,ij,nj->n", x, g, x)


def quotient(c, g):
    """Basis (rows, units 1/3) of Gamma' for s = c/3, c g c = 0 mod 3."""
    w = c @ g % 3                                              # 3 s.p mod 3
    p = int(np.flatnonzero(w)[0])
    v = np.zeros(28, int)
    v[p] = (-(int(c @ g @ c) // 6) % 3) * int(w[p]) % 3
    s = c + 3 * v                                              # the vector of s + Gamma, norm even
    assert (s @ g @ s) % 18 == 0
    rows = 3 * ONE
    rows[:, p] -= 3 * w * int(w[p]) % 9 * (np.arange(28) != p)
    rows[p, p] = 9
    h, _, r = _int_row_reduce(np.vstack([rows, s]).astype(object).tolist())
    b = np.array([[int(x) for x in y] for y in h[:r]], dtype=np.int64)
    assert r == 28 and abs(abs(np.linalg.det(b / 3.0)) - 1) < 1e-6
    return b


def maximal(act, roots, g):
    """theta w with w in the Weyl group of the rows roots, fixing a chamber of them."""
    if not len(roots):
        return act
    v = np.random.default_rng(7).normal(size=len(roots)) @ roots
    pos = roots[roots @ g @ v > 0]
    x, m = v @ act, np.eye(28)
    while (k := np.argmin(ip := pos @ g @ x)) >= 0 and ip[k] < -1e-7:
        x = x - ip[k] * pos[k]
        m = m - np.outer(m @ g @ pos[k], pos[k])
    out = act @ m
    # theta' maps Gamma' to itself, not Gamma: rational entries
    assert np.abs(out @ g @ out.T - g).max() < 1e-6
    return out


def inv_projector(inv, g):
    return g @ inv.T @ np.linalg.inv((inv @ g @ inv.T).astype(float)) @ inv


def frame(one, f, g):
    ip, oo = np.round(f @ g @ one.T, 5), one @ g @ one.T
    for row in ip:
        a, b = np.flatnonzero(row == 1), np.flatnonzero(row == 0)
        for i in a:
            bb = b[np.abs(oo[i, b] + .5) < 1e-5]
            ww = a[np.abs(oo[i, a]) < 1e-5]
            if len(bb) and len(ww) and (np.abs(oo[np.ix_(bb, ww)]) < 1e-5).any():
                return True
    return False


def scan(name, size=0):
    t0, m = time.time(), vf.six_a_model(name)
    act, g = np.array(m.action_in_basis(1).tolist(), int), np.array(m.gram.tolist(), int)
    right = np.round(18 * np.array(m.coords.tolist(), float)[:, 24:]).astype(int)
    fix = kernel(act - ONE)
    free, extra = fix % 3, []
    assert rank3(free) == len(fix)
    for v in null3(act - ONE):
        if rank3(np.vstack([free, *extra, v])) > len(free) + len(extra):
            extra.append(v)
    mean = sum(np.linalg.matrix_power(act, i) for i in range(6)) / 6
    stat = Counter()
    det0 = round(abs(np.linalg.det((fix @ g @ fix.T).astype(float))))
    cls = [cl for cl in itertools.product(range(3), repeat=len(extra))
           if next((x for x in cl if x), 2) == 1]                # one of each pair s, -s
    rng = np.random.default_rng(8)
    if size:                                                    # random sample of shifts
        todo = [(cls[rng.integers(len(cls))], [rng.integers(0, 3, len(fix))]) for _ in range(size)]
    else:
        todo = [(cl, itertools.product(range(3), repeat=len(fix))) for cl in cls]
    for cl, ys in todo:
        c0 = sum(x * b for x, b in zip(cl, extra, strict=True))
        for y in ys:
            c = (c0 + np.array(y) @ free) % 3
            stat["shifts"] += 1
            if (c @ g @ c) % 3:
                continue
            b = quotient(c, g)
            left = reduce(kernel(b @ right) @ b, g)
            x = short((left @ g @ left.T) / 9., np.zeros(len(left)), 2.0) @ left / 3
            x = x[np.abs(norm(x, g) - 2) < 1e-6]
            th = maximal(act, x[np.abs(x @ mean).max(1) < 1e-6], g)
            inv = reduce(kernel(b @ (th - ONE)) @ b, g)
            gi = (inv @ g @ inv.T) / 9.
            z = np.unique(np.round(x @ inv_projector(inv, g), 6), axis=0)
            one = z[np.abs(norm(z, g) - 1) < 1e-5]
            f = short(gi, np.zeros(len(inv)), 4.0) @ inv / 3
            f = f[np.abs(norm(f, g) - 4) < 1e-6]
            old = kernel(b @ (act - ONE)) @ b
            stat["level matched"] += 1
            stat[f"det I' = {round(np.linalg.det((old @ g @ old.T) / 9.))}"] += 1
            det, full = np.linalg.det(gi), np.linalg.eigvals(th)
            full = np.prod([abs(1 - t) for t in full if abs(1 - t) > 1e-6])
            in_i = np.abs(x @ th - x).max(1) < 1e-6
            stat[f"rank {len(inv)}"] += 1
            stat[f"type: rank {len(inv)}, det {round(det)}, D_1^2 = {round(full / det)}, "
                 f"roots {len(x)}, {in_i.sum()} fixed, norm 1 charges {len(one)}"] += 1
            ok = frame(one, f, g)
            stat[f"rank {len(inv)} with colour, weak and F"] += ok
            if ok and f"example, rank {len(inv)}" not in stat:
                stat[f"example, rank {len(inv)}"] = c.tolist()
            stat["with F^2 = 4"] += bool(len(f))
            stat["with an A2 of level 2"] += bool((np.abs(one @ g @ one.T + .5) < 1e-5).any())
    if size:
        stat["random sample"] = size
    row = {"rank I": len(fix), "det I": det0, "3-rank of H1": len(extra), **stat}
    print(name, json.dumps(row), round(time.time() - t0), "s", flush=True)
    return row


if __name__ == "__main__":
    for nm in sys.argv[1:] or [x for x in sh.CLASSES if x != "E3A"]:
        d = json.loads(OUT.read_text()) if OUT.exists() else {}
        nm, _, size = nm.partition(":")
        d[nm] = scan(nm, int(size or 0))
        OUT.write_text(json.dumps(d, indent=1) + "\n", encoding="utf8", newline="\n")
