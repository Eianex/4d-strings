# ruff: noqa: E501
r"""The stored zeros of wide2_chosen.py under the real W: exact cubic and quartic coefficients, exact zeros above, the rest drawn (task real-w).

Every mode takes first  MAP.pkl ZEROS.json LAW  (real_w_map.py build and zeros; LAW = A, the draw of the base, or B, modulus log-uniform in 1/3..3) and then:
carry LABELS TERMS CHAR SRC LINE,INDEX OUT.jsonl    the stored zero followed from the drawn W (same seed) to the real one in ten steps of the coefficients; certificate with 90
                                                    digits; if the path is lost, 60 perturbed restarts with the real W. Record in the format of wide2_chosen.zeros.
zeros | point | cont | mpzero ...                   wide2_chosen.py with the real W (same arguments)
checks ...                                          wide2_chosen_checks.main with the real W (matter entries of total degree 3 and 4 exact, the rest drawn with LAW)
neutrinos ...                                       wide2_chosen_neutrinos.main with the real W
blocks LABELS TERMS CHAR SRC LINE,INDEX DRAWS OUT.jsonl   mass blocks of the charged pairs with 50 digits: singular values, massless = below 1e-30 of the largest
Run in agents/opus-5.5-high: PYTHONPATH=../../src;scripts python scripts/FILE MODE MAP ZEROS LAW ...
"""

import copy
import json
import sys
import time

import goldstone as gs
import numpy as np
from e62f_set_rules import guard, memory

EX = {}


def patch(mapp, zf, law):
    """e62f_set_full.Full and e62f_set_point.Many replaced by the ones with the real coefficients; the originals are returned."""
    import e62f_set_full
    import e62f_set_point
    import real_w_map as rm

    old_full, old_many = e62f_set_full.Full, e62f_set_point.Many

    def ex(c):
        if id(c) not in EX:
            EX[id(c)] = rm.Exact(c, mapp, None if zf == "-" else zf)
        return EX[id(c)]

    def full(p, xi, seed=0):
        return rm.realfull(p, xi, seed, ex(p.c), law)

    def many(f):
        return rm.realmany(f, ex(f.c))

    e62f_set_full._orig_Full, e62f_set_point._orig_Many = old_full, old_many
    e62f_set_full.Full, e62f_set_point.Many = full, many
    return old_full, old_many


def start(r, idx, c, n):
    x = np.zeros(n, complex)
    z = r["zeros"][idx]["x"] if r.get("zeros") and len(r["zeros"]) > idx and "x" in r["zeros"][idx] else r["every zero in double precision"][idx]
    for k, (a, b) in z.items():
        x[c.of[c.name.index(k)]] = complex(float(a), float(b))
    return x


def carry(mapp, zf, law, labels, terms, char, src, where, out):
    import wide2_chosen as w
    from allorders_point import recount
    from e62f_set_search import Problem

    guard()
    t0 = time.time()
    old_full, _ = patch(mapp, zf, law)
    import e62f_set_full
    import e62f_set_point

    line, idx = (int(v) for v in where.split(","))
    r = [json.loads(s) for s in open(src, encoding="utf8")][line]
    deg = r["degree of W"]
    p = Problem(labels, terms, int(char), deg)
    c = p.c
    w.normalise(c)
    seed = r["seed of the coefficients"]
    old = old_full(p, w.XI, seed)
    new = e62f_set_full.Full(p, w.XI, seed)
    x0 = start(r, idx, c, p.n)
    so, sn = w.System(old), w.System(new)
    dco = np.abs(new.co - old.co)
    res = {"key": c.d["key"], "char": int(char), "seed of the coefficients": seed, "law of the drawn coefficients": law, "from": f"{src.split('/')[-1]} {where}", "degree of W": deg, "vevs of the old zero": int((np.abs(x0) > 0).sum()),
           "largest |x| of the old zero": float(np.abs(x0).max()), "monomials of W": len(new.co), "monomials whose coefficient changed, by degree": {int(k): int(v) for k, v in zip(*np.unique(new.ex.sum(1)[dco > 1e-12], return_counts=True), strict=True)},
           "monomials set to zero, by degree": {int(k): int(v) for k, v in zip(*np.unique(new.ex.sum(1)[(np.abs(new.co) < 1e-13) & (np.abs(old.co) > 1e-13)], return_counts=True), strict=True)},
           "V of the old zero with its own W (double precision)": float(so.res(x0) @ so.res(x0)), "V of the old zero with the real W": float(sn.res(x0) @ sn.res(x0)), "path": []}
    print(json.dumps({k: v for k, v in res.items() if k != "path"}), flush=True)
    x, lost = x0.copy(), None
    for t in np.linspace(0.1, 1.0, 10):
        ft = copy.copy(new)
        ft.co = (1 - t) * old.co + t * new.co
        st = w.System(ft)
        s = st.descend(x, True) or st.solve(x)
        if s is None:  # smaller steps once
            s = None
            xm = x
            for u in np.linspace(t - 0.1, t, 6)[1:]:
                fu = copy.copy(new)
                fu.co = (1 - u) * old.co + u * new.co
                su = w.System(fu)
                s = su.descend(xm, True) or su.solve(xm)
                if s is None:
                    break
                xm = s[0]
        if s is None:
            lost = float(t)
            res["path"].append([float(t), None])
            break
        x = s[0]
        res["path"].append([float(t), float(s[1]), int((np.abs(x) > 0).sum()), float(np.linalg.norm(x - x0) / np.linalg.norm(x0))])
        print("t", round(float(t), 2), res["path"][-1][1:], f"{time.time() - t0:.0f} s", flush=True)
    res["path lost at"] = lost
    cands = []
    if lost is None:
        cands.append(("followed", x))
    else:
        rng, found = np.random.default_rng(17), {}
        for k in range(60):
            y = x0 * (1 + 0.02 * (1 + k // 6) * (rng.normal(size=p.n) + 1j * rng.normal(size=p.n)))
            s = sn.solve(y)
            if s is not None:
                key = tuple(np.flatnonzero(np.abs(s[0]) > 0))
                if key not in found or np.linalg.norm(s[0] - x0) < np.linalg.norm(found[key] - x0):
                    found[key] = s[0]
        res["restarts: 60, different zeros found"] = len(found)
        cands += [("restart", y) for y in sorted(found.values(), key=lambda y: (not w.clean(p, y), np.linalg.norm(y - x0)))[:2]]
    res["zeros"] = []
    m = e62f_set_point.Many(new) if cands else None
    if m:
        w.exact_d(m)
    for how, y in cands:
        try:
            z, cert = w.certify(p, new, m, y)
            if not cert["true zero"]:
                z2, c2 = w.certify_once(p, new, m, y, w.refine_mp)
                if c2["true zero"] or c2["log10 V"] < cert["log10 V"]:
                    z, cert = z2, c2 | {"Newton": "mpmath"}
            xc = np.array([complex(a) for a in z])
            d = {"how": how, **w.describe(p, sn, xc), **cert, "exactly the Standard Model group": w.clean(p, xc), "relative distance to the old zero": float(np.linalg.norm(xc - x0) / np.linalg.norm(x0)),
                 "same support as the old zero": bool(((np.abs(xc) > 0) == (np.abs(x0) > 0)).all()), "vevs switched off": [c.name[c.v[i]] for i in np.flatnonzero((np.abs(x0) > 0) & (np.abs(xc) == 0))],
                 "vevs switched on": [c.name[c.v[i]] for i in np.flatnonzero((np.abs(x0) == 0) & (np.abs(xc) > 0))], "x": {c.name[c.v[i]]: [str(z[i].real)[:45], str(z[i].imag)[:45]] for i in range(p.n) if z[i] != 0}}
            if cert["true zero"]:
                d["recount at the degree of W"] = recount(p, new, xc, deg - 2, deg - 3)
                d["verdict"] = "survives" if d["same support as the old zero"] and d["relative distance to the old zero"] < 0.1 else "moves"
        except (ValueError, ZeroDivisionError, OverflowError, np.linalg.LinAlgError) as e:
            d = {"how": how, "true zero": False, "V": "refinement failed", "error": repr(e)[:200]}
        res["zeros"].append(d)
        print(json.dumps({k: v for k, v in d.items() if k not in ("x", "recount at the degree of W")}, default=float), flush=True)
    res["verdict"] = next((d["verdict"] for d in res["zeros"] if d.get("verdict")), "dies (not found from this point)")
    res["seconds"], res["MB"] = round(time.time() - t0), round(memory())
    with open(out, "a", encoding="utf8", newline="\n") as h:
        h.write(json.dumps(res, default=float) + "\n")
    print("verdict", res["verdict"], res["seconds"], "s", flush=True)


def blocks(mapp, zf, law, labels, terms, char, src, where, draws, out):
    """Mass blocks of the charged pairs in mpmath with 50 digits (entries with up to DEG - 2 vevs, eaten combinations projected out)."""
    import mpmath as mp
    import wide2_chosen as w
    from allorders_point import small
    from e62f_set_search import Problem

    guard()
    mp.mp.dps = 50
    t0 = time.time()
    patch(mapp, zf, law)
    import e62f_set_full
    import e62f_set_point

    line, idx = (int(v) for v in where.split(","))
    r = [json.loads(s) for s in open(src, encoding="utf8")][line]
    z0, deg = r["zeros"][idx], r["degree of W"]
    p = Problem(labels, terms, int(char), deg)
    c = p.c
    w.normalise(c)
    full = e62f_set_full.Full(p, w.XI, r["seed of the coefficients"])
    m = e62f_set_point.Many(full)
    x = {c.name.index(k): mp.mpc(mp.mpf(a), mp.mpf(b)) for k, (a, b) in z0["x"].items()}
    onl = sorted(x)
    z = small(c, onl)
    xs = [x[j] for j in onl]
    rows = {}
    for k, fields in p.blocks.items():
        for i in np.ndindex(tuple(map(len, fields))):
            f = tuple(b[j] for b, j in zip(fields, i, strict=True))
            rows[k, i] = [(f, y) for n in range(deg - 1) for y in z.terms(f, n)]
    cls = {}
    for a, b in __import__("e62f_set_rules").pairs(p.t["st"]):
        for ph in range(c.mod):
            name = "HL" if (a, b) == ("H", "L") and ph == c.char["phases"]["Hd"] % c.mod else f"{b}{ph}"
            if name in p.blocks:
                cls[name] = (a, -ph % c.mod), (b, ph)

    def eaten(cl):
        f = p.fields(cl)
        g = []
        for prs in p.eat.get(cl, {}).values():
            v = [mp.mpc(0)] * len(f)
            for i, j in prs:
                if c.v[j] in x:
                    v[f.index(i)] += x[c.v[j]]
            for u in g:
                dot = mp.fsum(mp.conj(a) * b for a, b in zip(u, v, strict=True))
                v = [b - dot * a for a, b in zip(u, v, strict=True)]
            nv = mp.sqrt(mp.fsum(abs(a) ** 2 for a in v))
            if nv > mp.mpf(10) ** -40:
                g.append([a / nv for a in v])
        return g

    keep = dict(full.r)
    res = {"key": c.d["key"], "char": int(char), "zero": where, "law": law, "digits": 50, "massless below": "1e-30 of the largest singular value of the block", "draws": []}
    for d in range(int(draws)):
        full.r = dict(keep)
        full.rng = np.random.default_rng(7000 + d)
        row = {}
        for k, (ra, cb) in cls.items():
            fields = p.blocks[k]
            a = mp.matrix(len(fields[0]), len(fields[1]))
            for i in np.ndindex(a.rows, a.cols):
                t = mp.mpc(0)
                for f, y in rows[k, i]:
                    co = m.coef([*f, *(onl[q] for q in y)])
                    for q in y:
                        co *= xs[q]
                    t += co
                a[i[0], i[1]] = t
            for g in eaten(ra):  # rows: the eaten combination of the row fields is taken out
                gr = mp.matrix([[g[i] for i in range(a.rows)]])
                a = a - (gr.T * (gr.conjugate() * a) if gs.old() else gr.H * (gr * a))
            for g in eaten(cb):
                gc = mp.matrix([[g[i] for i in range(a.cols)]])
                a = a - ((a * gc.H) * gc if gs.old() else (a * gc.T) * gc.conjugate())
            if not a.rows or not a.cols:
                continue
            sv = sorted(mp.svd_c(a if a.rows >= a.cols else a.T.copy(), compute_uv=False), reverse=True)
            want = p.hwant if k == "HL" else p.want.get(k, min(a.rows, a.cols) - max(len(p.eat.get(ra, {})), len(p.eat.get(cb, {}))))
            rank = sum(1 for s in sv if sv[0] and s > mp.mpf(10) ** -30 * sv[0])
            row[k] = {"shape": [a.rows, a.cols], "wanted rank": int(want), "rank with 50 digits": int(rank), "singular values": [mp.nstr(s, 5) for s in sv]}
        res["draws"].append(row)
        print("draw", d, json.dumps({k: [v["wanted rank"], v["rank with 50 digits"], v["singular values"]] for k, v in row.items()}), f"{time.time() - t0:.0f} s {memory():.0f} MB", flush=True)
    with open(out, "a", encoding="utf8", newline="\n") as h:
        h.write(json.dumps(res) + "\n")


if __name__ == "__main__":
    mode, args = sys.argv[1], sys.argv[2:]
    if mode == "carry":
        carry(*args)
    elif mode == "blocks":
        blocks(*args)
    else:
        patch(*args[:3])
        if mode in ("zeros", "point", "cont", "mpzero"):
            import wide2_chosen as w

            if mode == "mpzero":
                __import__("mpmath").mp.dps = 90
            getattr(w, mode)(*args[3:])
        elif mode == "checks":
            import wide2_chosen_checks as wc

            wc.main(*args[3:])
        elif mode == "neutrinos":
            import wide2_chosen_neutrinos as wn

            wn.main(*args[3:])
