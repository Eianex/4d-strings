"""Filter 2 of task z3xz6-search on every class of an invariant lattice reached with an extra shift
delta (task z3xz6-delta): gauge group, colour test on the nine models, then all hypercharges.

The rules are those of z3xz6_groups.py and z3xz6_search_y.py (its Spec, colour test, fingerprint and
search are used). Per h class the groups of all its s classes are found at once.
Output: OUT (lines: "h" progress with counts, "colour" one per model that passes, "Y" one per hit).
A run continues where the file stops.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE TYPE OUT [case=A] [part=i/n] [max=S]
  part=i/n  only the h classes i, i + n, ... of a seeded permutation (a sample unless all are done)
"""

import json
import os
import sys
import time
from collections import Counter

import numpy as np
import z3xz6_check_content as ct
import z3xz6_delta_fast as fa
import z3xz6_delta_model as dm
import z3xz6_index as zx
import z3xz6_search_y as sy
import z3xz6_sib_hyper as hy

hy.KMAX = 10 / 3 + 1e-5
NODES = 12000
PAIRS = 28 * (3**23 + 2 * 3**11)


def roots_of(tab, c, d):
    """(6 x coordinates of the charged vectors allowed by theta, S test: rows a, offsets) for
    h = c.b/3 + d.b/2."""
    fr, gm = tab.fr, tab.fr.g
    h = c / 3 + tab.two.rows[d] / 2
    zero = tab.orb.where[0]
    out = []
    for eps in (0, 1):
        y, fx = tab.get(True, zero, d if eps else None)
        if not len(y):
            continue
        qg = y @ gm / 6
        t = qg @ (4 * h) - 1.5 * eps * h @ gm @ (4 * h)
        ok = np.abs(t - np.round(t)) < 1e-4
        if not eps:
            nu = qg @ (3 * h)
            ok &= ~fx | (np.abs(nu - np.round(nu)) < 1e-4)
        ok &= (y != 0).any(1)
        out.append(np.column_stack([y, np.full(len(y), eps)])[ok])
    y = np.vstack(out) if out else np.zeros((0, 15), int)
    a = 3 * (y[:, :14] @ gm / 6 - 1.5 * y[:, 14:] * (h @ gm)) * 4 / 3  # 3 (q.S - offset) = a.x
    del fr
    return y[:, :14], a


def group(tab, y):
    """(name, [(numbers, coroots a, b, w in basis coordinates)]) of a set of roots 6 x."""
    y = np.unique(y, axis=0)
    e = y @ tab.fr.eb / 6
    f = ct.factors(e) if len(e) else []
    name = " ".join(f"{n}({k})" for n, k, _ in f)
    a2 = [(k, s) for n, k, s in f if n == "A2"]
    a1 = [(k, s) for n, k, s in f if n == "A1"]
    fr = []
    if any(k == 2 for k, _ in a2) and any(k == 2 for k, _ in a1):
        for i, (k, s) in enumerate(a2):
            for j, (m, t) in enumerate(a1):
                if k == m == 2:
                    a, b = ct.simple_roots(s)
                    fr.append(((i, j), [2 * x / (x @ x) for x in (a, b, t[0])]))
    return name, e, fr


def study(fam, lift, kappa, name, seen, stat, out, head):
    """Fingerprint and hypercharges of one model that passes the colour test."""
    h, s = fam.ambient(lift)
    m = dm.Model(fam.tab.fr, h, s, kappa)
    if m.gravitini(m.extra_susy()):
        stat["N > 1 (colour test)"] += 1
        return
    stat["colour test"] += 1
    v = sy.clean(m.vectors()[0], m.case)[0]
    net = m.net()
    assert zx.gs(m.case, *net) < 1e-6
    q, n = sy.fields(m)
    stat["3 x (vectors + 14) + 222"] += round(n.sum()) == 3 * len(v) + 264
    x = sy.Spec(q, n, v)
    fp = sy.fingerprint(x)
    row = {**head, "lift": lift, "kappa": kappa, "group": name, "fp": fp}
    out({"colour": row})
    if fp in seen:
        stat["repeated spectrum"] += 1
        return
    seen.add(fp)
    stat["different spectra"] += 1
    net = sy.clean(net[0], m.case)[0], net[1]
    for k, co in x.frames():
        if x.level(k[0], "A2") != 2 or x.level(k[1], "A1") != 2 or not sy.colour(net, co):
            continue
        e = hy.orient(x.entries(co))
        if e is None:
            continue
        stat["frames searched"] += 1
        z = hy.Search(e, x.trace, NODES)
        stat["not complete"] += not z.full
        if z.full and not z.found:
            continue
        ys = [
            {
                "kY": round(2 * y @ y, 5),
                "free": len(g),
                "y": (y @ x.u).tolist(),
                "dirs": (g @ x.u).tolist(),
            }
            for y, g in sorted(z.found, key=lambda t: t[0] @ t[0])
        ]
        stat["with a hypercharge"] += bool(ys)
        r = {
            **row,
            "frame": k,
            "co": [a.tolist() for a in co],
            "full": z.full,
            "nodes": z.nodes,
            "Y": ys,
            "vectors": len(v),
            "fields": int(n.sum()),
            "216 h": np.round(216 * h).astype(int).tolist(),
            "216 s": np.round(216 * s).astype(int).tolist(),
        }
        out({"Y": r})
        print("HIT", name, k, z.full, [(a["kY"], a["free"]) for a in ys][:5], flush=True)


def main(number, path, *more):
    opt = dict(x.split("=") for x in more)
    fr = dm.Frame(int(number), opt.get("case"))
    t0 = time.time()
    orb, two = fa.Orbits(fr), fa.TwoParts(fr)
    tab = fa.Tables(orb, two)
    hs = fa.h_classes(orb, two)
    order = np.random.default_rng(11).permutation(len(hs))
    i, n = map(int, opt.get("part", "0/1").split("/"))
    todo = order[i::n]
    done, seen, stat = set(), set(), Counter()
    if os.path.exists(path):
        for line in open(path, encoding="utf8"):
            r = json.loads(line)
            if "h" in r:
                done.add(r["h"])
                stat = Counter(r["stat"])
            elif "colour" in r:
                seen.add(r["colour"]["fp"])
    print(
        fr.name,
        fr.key,
        "outer",
        len(orb.outer),
        "h classes",
        len(hs),
        "done",
        len(done),
        round(time.time() - t0),
        "s",
        flush=True,
    )

    def out(r):
        with open(path, "a", encoding="utf8") as f:
            f.write(json.dumps(r) + "\n")

    for num, j in enumerate(todo.tolist()):
        if j in done:
            continue
        if time.time() - t0 > float(opt.get("max", 1e9)):
            break
        k, c, d, size, gen = hs[j]
        xs, cnt = fa.s_classes(orb, two, c, d, gen)
        stat["h"] += 1
        stat["classes"] += len(xs)
        stat["pairs"] += int(cnt.sum()) * size
        y, a = roots_of(tab, c, d)
        t = xs @ a.T
        u = np.round(t)
        assert np.abs(t - u).max(initial=0) < 1e-3
        bits = np.packbits(u.astype(int) % 3 == 0, axis=1)
        _, first, inv = np.unique(bits, axis=0, return_index=True, return_inverse=True)
        inv, cache = inv.ravel(), {}
        for g, f0 in enumerate(first.tolist()):
            name, _, frames = group(tab, y[u[f0].astype(int) % 3 == 0])
            if not frames:
                continue
            m = np.stack([c_ for _, co in frames for c_ in co], 1)
            m = fr.eb @ m / 6  # 6 x coordinates -> labels

            def pick(q, m=m):
                lab = np.round(q @ m).astype(int).reshape(len(q), -1, 3)
                w = []
                for t_ in ((1, 0, 1), (1, 0, 0)):
                    w.append((lab == t_).all(2).astype(int) - (lab == [-z for z in t_]).all(2))
                return np.concatenate(w, 1)

            for e in np.flatnonzero(inv == g).tolist():
                stat["classes with whole A2(2), A1(2)"] += 1
                fam = fa.Family(tab, c, d, xs[e], cache)
                got = fam.counts(pick)
                nf = len(frames)
                if got.shape[2] == 1:
                    continue
                nq, nt = np.round(got[:, :, :nf]), np.round(got[:, :, nf:])
                good = ((np.abs(nq) == 3) & (nt == -2 * nq)).any(2)
                head = {"type": fr.number, "h": j, "c": c.tolist(), "d": d, "x": xs[e].tolist()}
                for lift, kappa in np.argwhere(good).tolist():
                    study(fam, lift, kappa, name, seen, stat, out, head)
        stat["seconds"] = round(stat["seconds"] + time.time() - t0 - stat.pop("t", 0), 1)
        stat["t"] = time.time() - t0
        out({"h": j, "stat": {k_: v for k_, v in stat.items() if k_ != "t"}})
        if num % 10 == 0:
            print(num, len(todo), dict(stat), round(time.time() - t0), "s", flush=True)
    full = stat["pairs"] == PAIRS
    print(fr.name, "COMPLETE" if full else "partial", stat["pairs"] / PAIRS, dict(stat))


if __name__ == "__main__":
    main(*sys.argv[1:])
