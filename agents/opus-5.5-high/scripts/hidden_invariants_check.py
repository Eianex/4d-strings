# ruff: noqa: E501
"""Two checks of task hidden-invariants on stored points of E62FC0CF2572 (character 18).

orders: masses and Yukawas of the two own degree-8 points counted by number of vevs (a term with k vevs and two matter fields is a term of W of degree k + 2, a Yukawa term k + 3).
frame:  points of e62f-check (other code): the ten doublets of the hidden SU(2) that is left on the 58 fields; the directions they take; the set of fields in the frame where these
        directions are the axes; terms of W on in that frame, and whether any exists at any order.
Run: python FILE orders LABELS.pkl TERMS.pkl POINTS.jsonl AMP.pkl RULE.json | python FILE frame LABELS.pkl TERMS.pkl CHECK.json AMP.pkl RULE.json
"""

import json
import sys
from collections import Counter

import numpy as np
from e62f_set_deep import closed
from e62f_set_full import Full
from e62f_set_rules import Half, guard
from e62f_set_search import Problem


def orders(p, half, points):
    c = p.c
    for line in open(points, encoding="utf8"):
        r = json.loads(line)
        if r["char"] != 18:
            continue
        x = np.zeros(p.n, complex)
        for k, (a, b) in r["x"].items():
            x[c.of[p.pos(k)]] = float(a) + 1j * float(b)
        on, full = x != 0, Full(p, 1.0, 100 + r["seed"])
        part = {}
        for k, z in {**p.blocks, **p.yuk}.items():
            a = np.zeros((9, *map(len, z)), complex)
            for i in np.ndindex(a.shape[1:]):
                f = tuple(b[j] for b, j in zip(z, i, strict=True))
                if sum(c.phase[j] for j in f) % 3:
                    continue
                for n in range(9):
                    t = c.terms(f, n)
                    t = half.keep(half.sign(f, t[0]), t) if len(t) else t
                    for y in t[on[t].all(1)] if n else t:
                        a[(n, *i)] += full.coef([*f, *(c.v[j] for j in y)]) * np.prod(x[y])
            part[k] = np.cumsum(a, 0)
        rank = lambda a: int((np.linalg.svd(a, compute_uv=False) > 1e-13 * max(np.abs(a).max(), 1e-300)).sum()) if a.any() else 0  # noqa: E731
        for total in (8, 9, 10, 99):
            m, y = min(total - 2, 8), min(total - 3, 8)
            u, _, vt = np.linalg.svd(part["HL"][m])
            hu, hd = u[:, 2].conj(), vt[2].conj()
            g = np.array([x[i] for i in p.part])
            e = part["lep"][y] @ hd
            e = e - np.outer(g, g.conj() @ e) / (np.abs(g) ** 2).sum()
            out = {k: f"{rank(part[k][m])} of {w}" for k, w in p.want.items()}
            out |= {"HL": f"{rank(part['HL'][m])} of 2", "up": rank(part["up"][y] @ hu), "down": rank(part["down"][y] @ hd), "leptons": f"{rank(np.vstack([e, part['e0'][m]]))} of 4", "|H_u|": np.abs(hu).round(3).tolist()}
            print("seed", r["seed"], "total degree", total if total < 99 else "8 vevs everywhere", "vevs in masses", m, "in Yukawas", y, out, flush=True)


def frame(p, half, points):
    c, full = p.c, Full(p, 1.0)
    e = full.roots[0]
    pairs = [(int(a), int(b), float(e[a, b])) for a, b in zip(*np.nonzero(e), strict=True)]
    data = json.load(open(points, encoding="utf-8-sig"))
    for name, r in data.items():
        if not name.startswith("point"):
            continue
        v, x = r["v"], np.zeros(p.n, complex)
        for k, z in v.items() if isinstance(v, dict) else v:
            x[c.of[p.pos(k)]] = complex(*map(float, z)) if isinstance(z, list) else complex(z)
        q = {}
        for a, b, _ in pairs:
            if x[a] or x[b]:
                q[c.name[c.v[a]]] = abs(x[a] / x[b]) if x[b] else np.inf
        kinds = []
        for z in q.values():
            if not any(np.isclose(z, w, rtol=1e-5) for w in kinds):
                kinds.append(z)
        b = np.abs(x) > 0
        s = np.uint64(sum(1 << int(i) for i in np.flatnonzero(b)))
        t = (p.wm & ~s) == 0
        res = {"fields on": int(b.sum()), "terms of W on to degree 8": int(t.sum()), "|ratio| of the doublets": {k: float(f"{z:.6g}") for k, z in q.items()}, "different": len(kinds)}
        if len(kinds) <= 2:  # doublets along the first direction keep the upper component, the others the lower one
            w = b.copy()
            for a, d, _ in pairs:
                k = c.name[c.v[a]]
                if k in q:
                    w[a], w[d] = np.isclose(q[k], kinds[0], rtol=1e-5), not np.isclose(q[k], kinds[0], rtol=1e-5)
            for flip in (False, True):
                y = w.copy()
                if flip:
                    for a, d, _ in pairs:
                        y[a], y[d] = w[d], w[a]
                s = np.uint64(sum(1 << int(i) for i in np.flatnonzero(y)))
                f = [c.v[i] for i in np.flatnonzero(y)]
                res["axes" + (" exchanged" if flip else "")] = {"fields": int(y.sum()), "terms to degree 8 on": int(((p.wm & ~s) == 0).sum()), "no term at any order": closed(c, half, f, p.a[:, y]), "missing": {k: str(z) for k, z in p.matter(s, y).items()}}
        print(name, json.dumps(res), flush=True)
        print("   multiplet products with one term on:", sum(z == 1 for z in Counter(tuple(sorted(c.comp[c.v[i]][0] for i in np.repeat(np.arange(p.n), h))) for h in p.ex[t].astype(int)).values()))


def main(what, labels, terms, points, amp, rule):
    guard()
    p = Problem(labels, terms, 18, 8)
    {"orders": orders, "frame": frame}[what](p, Half(p.c, amp, rule), points)


if __name__ == "__main__":
    main(*sys.argv[1:])
