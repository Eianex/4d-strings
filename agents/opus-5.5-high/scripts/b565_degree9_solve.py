# ruff: noqa: E501
"""Continuation of the degree-8 vacua of B565D9970A05, class 18, to degrees 9 and 10 (task b565-degree9, step 2).

Every equation is relative to the size of its own terms (b565_top_rule_true.system) and the unknowns are log v of the fields that are on; damped least squares (Levenberg-Marquardt),
so a point that cannot be a zero ends at the least misfit and says WHICH equations are left. A field that falls below 1e-13 is switched off exactly and its equation kept.
A zero counts only with relative residual < 1e-9 in every equation and V < 1e-50 in 113-bit numbers (b565_top_rule_true.certify).
Masses at consistent order: at a zero of degree k only mass terms of total degree <= k are used (two fields and k - 2 vevs, Yukawas with k - 3, four fields with k - 4).
Starts: the stored vacuum (its support), the same with the fields that were off put at a small value, and points moved along its flat directions of degree 8.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE cont TABLE.pkl VACUA.json OUT.jsonl K DRAWS STARTS [NAME]
     ... python FILE fresh TABLE.pkl SEED OUT.jsonl K HIGH SECONDS SETS.jsonl
"""

import json
import sys
import time

import a2cubed_28_joint_walk as wk
import a2cubed_alist_walk as aw
import a2cubed_b8_walk as bw
import b565_degree9_count as cn
import b565_top_rule_true as tz
import b565_walk as bk
import numpy as np

LEGS = {"M": 2, "y": 3, "A": 3, "B": 3, "F": 4, "R": 4}
GOAL = 1e-10


def system(m, v, k, extra=()):
    """b565_top_rule_true.system plus rows that ask sum_i c_i log v_i = target (complex) for each (fields, c, target) of `extra`."""
    r, j, lab, on = tz.system(m, v, k)
    if extra:
        at, n = {int(a): b for b, a in enumerate(on)}, len(on)
        rr, jj = [], []
        for ids, c, target in extra:
            z = sum(a * np.log(v[i]) for i, a in zip(ids, c, strict=True)) - target
            z = z.real + 1j * ((z.imag + np.pi) % (2 * np.pi) - np.pi)
            row = np.zeros(n)
            for i, a in zip(ids, c, strict=True):
                row[at[i]] += a
            rr += [z.real, z.imag]
            jj += [np.r_[row, np.zeros(n)], np.r_[np.zeros(n), row]]
        r, j = np.r_[r, rr], np.vstack([j, jj])
    return r, j, lab, on


def lm(m, v, k, steps=300, low=1e-13, seconds=60, extra=()):
    """(v, largest relative residual, labels of the equations above 1e-6) after damped least squares in log v."""
    if getattr(m, "xold", None) is not m.x:
        m.xold, m.xarr, m.carr = m.x, np.asarray(m.x, float), np.asarray(m.c)
        m.xsum = m.xarr.sum(1)
    v, lam, t0 = v.copy(), 1e-3, time.time()
    r, j, lab, on = system(m, v, k, extra)
    c = r @ r
    for _ in range(steps):
        if np.abs(r).max() < GOAL or time.time() - t0 > seconds:
            break
        g, h = j.T @ r, j.T @ j
        done = False
        for _ in range(12):
            try:
                d = -np.linalg.solve(h + lam * (np.diag(np.diag(h)) + 1e-12 * np.eye(len(h))), g)
            except np.linalg.LinAlgError:
                lam *= 10
                continue
            d = d * min(1, 1.0 / np.abs(d).max())
            n, x = len(on), v.copy()
            x[on] = x[on] * np.exp(d[:n] + 1j * d[n:])
            if np.abs(x).max() > 1.2:
                lam *= 10
                continue
            x[np.abs(x) < low] = 0
            r1, j1, lab1, on1 = system(m, x, k, extra)
            c1 = r1 @ r1
            if c1 < c or len(on1) != len(on):
                v, r, j, lab, on, c, lam, done = x, r1, j1, lab1, on1, c1, max(lam / 3, 1e-12), True
                break
            lam *= 4
        if not done:
            break
    nf = len(lab)
    f = np.abs(r[:nf] + 1j * r[nf:2 * nf])
    left = [(int(i), float(f"{z:.1e}")) for i, z in zip(lab, f, strict=True) if z > 1e-6]
    return v, float(np.abs(r).max()), left, float(np.abs(r[2 * nf:]).max(initial=0))


def common(m, v, k, i):
    """Fields that are a factor of every term of the equation of field i at degree <= k (the equation vanishes if one of them is switched off)."""
    x, on = np.asarray(m.x), v != 0
    out = x[:, ~on].sum(1)
    s = (x[:, i] > 0) & ((out == 0) if on[i] else ((out == 1) & (x[:, i] == 1))) & (x.sum(1) <= k)
    e = x[s].copy()
    e[:, i] -= 1
    return [int(a) for a in np.flatnonzero((e > 0).all(0)) if on[a]] if s.any() else []


def reduce(m, v, k, rounds=10, log=None):
    """Least squares; while an equation is left, the smallest field that is a factor of all its terms is switched off: (v, misfit, fields switched off, equations left)."""
    off = []
    for _ in range(rounds):
        x, e, left, _ = lm(m, v, k)
        if e < 1e-8 or not left:
            return x, e, off, left
        i = max(left, key=lambda z: z[1])[0]
        f = common(m, x, k, i)
        if log:
            log(f"      equation {i} left at {max(left, key=lambda z: z[1])[1]:.1e}, factors of all its terms {f} with |v| {[float(f'{abs(x[a]):.1e}') for a in f]}")
        if not f:
            return x, e, off, left
        a = min(f, key=lambda a: abs(x[a]))
        v = x.copy()
        v[a] = 0
        off.append(a)
    return x, e, off, left


def cut(p, d, k):
    """Coefficients of the tensors of total degree above k set to zero: masses at the same order as F = 0."""
    legs = np.array([LEGS[t[0]] for t in d["names"][1:]])
    deg = np.r_[0, legs][d["ten"]] + (d["pos"] < d["n"]).sum(1)
    p.c = np.where((d["ten"] > 0) & (deg > k), 0, p.c)


def numbers(d, m, p, v, k, V, seeds=range(100, 106)):
    """Medians and counts at consistent order (k) and with every term of the table."""
    out = {}
    for name, kk in (("consistent", k), ("all terms", 99)):
        rows = []
        for s in seeds:
            p.draw(np.random.default_rng(s))
            cut(p, d, kk)
            r = p.numbers(v, True)
            r["least"] = max(1e-12, 10 * np.sqrt(V))
            rows.append({a: (b.tolist() if isinstance(b, np.ndarray) else b) for a, b in r.items()} | {"points": bk.points(r)})
        low = {t: int(np.median([(np.array(r[t]) < r["least"]).sum() for r in rows])) for t in p.kinds}
        out[name] = bk.med(rows) | {"massless": {t: z for t, z in low.items() if z}, "points of the first draw": rows[0]["points"]}
    return out


def finish(d, m, p, x, k, tag, h, extra):
    """Certify in quadruple precision and write."""
    y, V, e = tz.certify(m, x, k)
    a, b = m.broken(y)
    rank = int(np.linalg.matrix_rank(m.Q[np.abs(y) > aw.TINY], 1e-6))
    rec = {"tag": tag, "degree": k, "V": V, "relative residual": e, "on": int((y != 0).sum()), "generators": [a, b], "U(1) rank": rank, "largest vev": float(np.abs(y).max()), "least vev": float(np.abs(y[y != 0]).min()),
           "solved": bool(V < 1e-50 and e < 1e-9), **extra}
    if rec["solved"]:
        rec["numbers"] = numbers(d, m, p, y, k, V)
        rec["v"] = [[z.real, z.imag] for z in y.tolist()]
    h.write(json.dumps(rec, default=lambda z: z.tolist() if hasattr(z, "tolist") else float(z)) + "\n")
    h.flush()
    c = rec.get("numbers", {}).get("consistent", {})
    print("   ", tag, f"V {V:.0e} rel {e:.0e} on {rec['on']} gen {a}/{b} U1 {rank}", "SOLVED" if rec["solved"] else "not a zero", {t: c.get(t) for t in ("massless", "y_t", "top weight", "mu GeV", "forces", "up/top", "log rate over limit, dim 6")}, flush=True)
    return rec


def cont(path, file, out, k, draws=3, starts=12, name=""):
    k, draws, starts = int(k), int(draws), int(starts)
    q = json.loads(open(file, encoding="utf8").read())
    with open(out, "a", encoding="utf8") as h:
        for nm, r in q.items():
            if name not in nm:
                continue
            v0 = np.array([complex(*z) for z in r["certified"]["v"]])
            d, m8, _ = cn.setup(path, 8, r["seed"])
            for hs in range(draws):
                d, m, p = cn.setup(path, k, r["seed"], 1000 + hs)
                rng = np.random.default_rng(7000 + hs)
                print(nm, "to degree", k, "draw", hs, flush=True)
                for s in range(starts):
                    v = v0.copy()
                    if s >= 2:                                           # a point of the flat set of degree 8, away from the stored one
                        base = wk.flat(m8, v0, 8)
                        z = wk.real(v0) + 10 ** rng.uniform(-2.5, -0.5) * (base.T @ (base @ (np.tile(np.abs(v0) + 1e-3, 2) * rng.normal(size=2 * m8.n))))
                        v = z[: m8.n] + 1j * z[m8.n:]
                        v[v0 == 0] = 0
                        v, e8 = tz.newton(m8, v, 8, 60)
                        if e8 > 1e-9:
                            continue
                    if s % 2:                                            # the fields that are off, put on
                        off = v == 0
                        v[off] = 10 ** rng.uniform(-4, -2, off.sum()) * np.exp(2j * np.pi * rng.random(off.sum()))
                    x, e, left, dd = lm(m, v, k)
                    kind = ("stored" if s < 2 else "moved") + (", all fields on" if s % 2 else ", same support")
                    print("  start", s, kind, f"misfit {e:.1e} D {dd:.1e} on {(x != 0).sum()} moved {np.abs(np.abs(x) - np.abs(v)).max():.2g} least {np.abs(x[x != 0]).min():.1e}", "left", left[:8], flush=True)
                    if e < 1e-8:
                        finish(d, m, p, x, k, f"{nm} | draw {hs} start {s} {kind}", h, {"vacuum": nm, "draw": hs, "start": s, "kind": kind})
                    else:
                        h.write(json.dumps({"tag": f"{nm} | draw {hs} start {s} {kind}", "degree": k, "solved": False, "misfit": e, "left": left, "on": int((x != 0).sum()), "vacuum": nm, "draw": hs, "start": s, "kind": kind}) + "\n")
                        h.flush()


def fresh(path, seed, out, k, high, seconds, sets):
    """Zeros of degree k from the D-flat sets of b565_top_rule_sets.py and from random D-flat points, without any stored vacuum."""
    k, t0 = int(k), time.time()
    d, m, p = cn.setup(path, k, int(seed), int(high))
    rng = np.random.default_rng(int(high) + 31)
    rows = [r for r in map(json.loads, open(sets, encoding="utf8")) if r["class"] == d["line"] and (r.get("F", r)).get("on")]
    n = hits = 0
    with open(out, "a", encoding="utf8") as h:
        while time.time() - t0 < float(seconds):
            n += 1
            if rows and n % 3:
                r = rows[rng.integers(len(rows))]
                r = r.get("F", r)
                on = np.array(r["on"])
                y = bw.flat_point(m.Q[on], m.xi, np.maximum(np.array(r["|v|^2"]), 1e-4) * np.exp(rng.normal(size=len(on))))
                if y is None or y.max() > 0.3:
                    continue
                v = np.zeros(m.n, complex)
                v[on] = np.sqrt(y) * np.exp(2j * np.pi * rng.random(len(on)))
            else:
                y = bw.flat_point(m.Q, m.xi, 0.01 * np.exp(rng.choice([1, 2, 3]) * rng.normal(size=m.n)))
                if y is None or y.max() > 0.25:
                    continue
                v = np.sqrt(y) * np.exp(2j * np.pi * rng.random(m.n))
            x, e, left, dd = lm(m, v, k, 200, seconds=30)
            if e < 1e-8 and np.abs(x).max() < 0.6:
                hits += 1
                finish(d, m, p, x, k, f"fresh seed {seed} high {high} start {n}", h, {"draw": int(high), "start": n, "kind": "fresh"})
    print("fresh", "starts", n, "zeros in double precision", hits, flush=True)


if __name__ == "__main__":
    {"cont": cont, "fresh": fresh}[sys.argv[1]](*sys.argv[2:])
