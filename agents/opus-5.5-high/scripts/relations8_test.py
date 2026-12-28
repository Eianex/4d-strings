# ruff: noqa: E501
"""Directed test of relations-8: the stored zero of content 56 (data/relations8_zeros.json).

Ranks of the mass matrices against the whole numbers of relations8_index.py, Goldstones without mass, V in 70 digits, no flat direction, the pull of three drawn coefficients against moving them, and the dilaton: with
another g_st the same zero, rescaled, solves F, and rho does not change.
Run: python FILE LABELS FIELDS CACHE
"""

import json
import sys

import mpmath as mp
import numpy as np
import relations8_zero as z

d = json.loads((z.DATA / "relations8_zeros.json").read_text())["point"]
q = z.Problem(*sys.argv[1:4], d["top"], d["seed"])
p, n = q.p, q.n
y = p.newton(np.array(d["y"]))
assert np.abs(y - np.array(d["y"])).max() < 1e-6
s, m, gap = q.heavy(y)
assert gap < 1e-12 and min(x.min() for x in m.values()) > 1e-4, "ranks as the whole numbers say"
assert p.flat(y)[0] == 0
V, _ = p.sharp(y)
assert V < mp.mpf(10) ** -80, V
print("ranks, gap", gap, "S", s, "V", mp.nstr(V, 3))
pull, _ = q.pull(y)
for ids in sorted(pull, key=lambda k: -abs(pull[k]))[:3]:
    val, t = p.val.copy(), 1e-5
    out = []
    for e in (t, -t):
        a = q.a[ids] + e * q.free[ids]
        p.val = np.array([a @ v if i == ids else x for (i, v), x in zip(q.f, val, strict=True)])
        old = q.mf
        q.mf = {k: (ix, ex, w + e * np.array([f if i == ids else 0 for i, f in zip(who, fr, strict=True)]), who, fr) for k, (ix, ex, w, who, fr) in old.items()}
        u = y
        for _ in range(4):
            f, j = p.every(u)
            u = u - np.linalg.pinv(j, rcond=1e-10) @ f
        out.append(q.heavy(u)[0])
        q.mf = old
    p.val = val
    num = (out[0] - out[1]) / 2 / t
    print(ids, "pull", pull[ids], "moved", num)
    assert abs(num - pull[ids]) < 1e-3 * abs(num) + 1e-4
rho, g = q.rho(y[:n])[0], 0.5
p.val = p.val * g ** (p.k - 3)                                              # g_st halved: every coefficient of degree k carries g_st^(k - 3)
u = y - np.r_[np.full(n, np.log(g)), np.zeros(n)]
f = p.every(u)[0]
q.rho.g += np.log(g)
assert np.abs(f[: 2 * p.ne]).max() < 1e-10 and abs(q.rho(u[:n])[0] - rho) < 1e-6
print("dilaton: rho", np.exp(rho), np.exp(q.rho(u[:n])[0]), "| passes")
