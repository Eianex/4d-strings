# ruff: noqa: E501
"""Discrete symmetries (order 2 and 3) that a complete set of vevs may keep, for the contents of protected-f.

A character of the group of the neutral charges (Z^r x Z3) that is trivial on the vevs forbids every entry whose missing charge it sees.  For each character: the fields left on, the
largest matchings of all the matrices with those entries (upper bound: cone and protection of the Higgs not asked), and the class counts
    on = neutral fields with character 1,  eq = neutral fields whose F may exist (character of W),  on - eq = what the class count offers at best.
Run: python FILE CACHE.jsonl STARTS.jsonl OUT.jsonl [KEY,..] [2,3] [ONLY_R 1|0] [MOST] [ROOM]
"""

import itertools
import json
import sys
import time

import numpy as np
import zero_scan as zs


def coordinates(c):
    """Integer coordinates of the neutral group: function row -> vector, and the relations (torsion rows) in those coordinates."""
    base = c.base
    piv = [next(i for i, x in enumerate(b) if x) for b in base]

    def co(v):
        v, out = [int(x) for x in v], []
        for b, j in zip(base, piv, strict=True):
            k, z = divmod(v[j], b[j])
            if z:
                return None
            out.append(k)
            if k:
                v = [x - k * y for x, y in zip(v, b, strict=True)]
        return None if any(v) else out

    n = c.qi.shape[1]
    rel = [co([0] * n + [c.div[a] if a == b else 0 for b in range(len(c.div))]) for a in range(len(c.div))]
    return co, np.array(rel, dtype=np.int64).reshape(len(c.div), len(base))


def kernel(a, p):
    from generic_count_sets import null

    return null(np.array(a, dtype=np.int64) % p, p) if len(a) else np.eye(a.shape[1], dtype=np.int64)


def characters(c, h, p, only_r=False, room=None):
    """[(kept mask over c.vev, value on W, H_d list, on, eq)] of the characters of order p that leave every matrix complete for some H_d.  room: least on - eq kept."""
    co, rel = coordinates(c)
    ker = kernel(rel, p)
    z0 = [0] * c.qi.shape[1]
    val = lambda v: np.array(co(v), dtype=np.int64) @ ker.T % p  # noqa: E731
    neu = np.array([val([*c.qi[i], *c.co[i]]) for i in c.vev])
    w = val([*z0, *c.w])
    memo, common, tables = {}, [], {}
    for hd in c.st(zs.L):
        t = []
        for tag, (rows, cols, term, want) in c.matrices(h, hd).items():
            if want <= 0 or common and tag not in ("L", "down", "lepton"):
                continue
            idx = np.full((len(rows), len(cols)), -1)
            for a, x in enumerate(rows):
                for b, y in enumerate(cols):
                    f = term(x, y)
                    if f is None:
                        continue
                    k = tuple(sorted(f))
                    if not c.possible(k):
                        continue
                    if k not in memo:
                        ids = list(k)
                        memo[k] = len(memo), val([*(-c.qi[ids].sum(0)), *(c.w - c.co[ids].sum(0))])
                    idx[a, b] = memo[k][0]
            t.append((tag, idx, want))
        if not common:
            common = [x for x in t if x[0] not in ("L", "down", "lepton")]
            t = [x for x in t if x[0] in ("L", "down", "lepton")]
        tables[hd] = t
    ent = np.array([v for _, v in sorted(memo.values(), key=lambda z: z[0])])
    # equal charges once
    ent, inv = np.unique(ent, axis=0, return_inverse=True)
    inv = inv.ravel()
    fix = lambda ts: [(tag, np.where(idx >= 0, inv[idx], len(ent)), want) for tag, idx, want in ts]  # noqa: E731
    common, tables = fix(common), {k: fix(v) for k, v in tables.items()}
    k = len(ker)
    lo = np.array(list(itertools.product(range(p), repeat=min(k, 7))), dtype=np.int32)
    n1 = lo.shape[1]
    out, seen = [], set()
    el, eh, nl, nh = ent[:, :n1].T, ent[:, n1:].T, neu[:, :n1].T, neu[:, n1:].T
    base_e, base_n, base_w = lo @ el, lo @ nl, lo @ w[:n1]
    for hi in itertools.product(range(p), repeat=k - n1):
        hv = np.array(hi, dtype=np.int64)
        wv = (base_w + hv @ w[n1:]) % p
        use = np.flatnonzero(wv == 1) if only_r else np.arange(len(lo))
        nv = (base_n[use] + hv @ nh) % p
        on = nv == 0
        n_on, n_eq = on.sum(1), (nv == wv[use, None]).sum(1)
        ok = (n_on >= c.full) & (n_on < len(c.vev))
        if room is not None:
            ok &= n_on - n_eq >= room
        use, on, n_on, n_eq = use[ok], on[ok], n_on[ok], n_eq[ok]
        if not len(use):
            continue
        g = np.c_[(base_e[use] + hv @ eh) % p == 0, np.zeros(len(use), bool)]
        for ts in (common,):
            for _, idx, want in ts:
                t = g[:, idx]
                q = (t.any(2).sum(1) >= want) & (t.any(1).sum(1) >= want)
                g, use, on, n_on, n_eq = g[q], use[q], on[q], n_on[q], n_eq[q]
        for r in range(len(use)):
            m = on[r].tobytes()
            if m in seen:
                continue
            full = lambda ts: all((x := g[r][idx]).any(1).sum() >= want and (zs.matching(x)[0] >= 0).sum() >= want for _, idx, want in ts)  # noqa: B023, E731
            if not full(common):
                continue
            hds = [hd for hd, ts in tables.items() if full(ts)]
            if hds:
                seen.add(m)
                out.append((on[r], int(wv[use[r]]), hds, int(n_on[r]), int(n_eq[r])))
    return out


def main(cache, starts, out, keys="", orders="3", only_r="1", most="400", room="0"):
    rows = {}
    for s in map(json.loads, open(starts, encoding="utf8")):
        rows.setdefault(s["key"], s)
    for c in zs.cache(cache, set(k for k in keys.split(",") if k) or set(rows)):
        for h in sorted(h for h, k in c.top.items() if k == 1):
            for p in map(int, orders.split(",")):
                t0 = time.time()
                z = characters(c, h, p, p == 3 and only_r == "1", int(room) if p == 3 else None)
                z.sort(key=lambda x: x[4] - x[3])
                if z:
                    with open(out, "a", encoding="utf8") as f:
                        f.write(json.dumps({"key": c.key, "H_u": c.name[h], "order": p, "r": c.full, "neutral": len(c.vev), "complete": len(z), "list": [
                            {"W": x[1], "H_d": [c.name[i] for i in x[2]], "on": x[3], "eq": x[4], "names": [c.name[c.vev[i]] for i in np.flatnonzero(x[0])]} for x in z[: int(most)]]}) + "\n")  # fmt: skip
                print(c.key, c.name[h], "order", p, "r", c.full, "complete", len(z), "best (on, eq)", [(x[3], x[4]) for x in z[:6]], f"{time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
