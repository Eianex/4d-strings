# ruff: noqa: E501
"""551D40AD725A, character 39 (the point of R7326): zeros of F and D with the exact cubic and quartic coefficients, from degree 6 to degree 10 (task 551d-chosen).

The table is b565_walk.py `table` on data/chosen_551d_class.json with b565_top_rule_walk.exact reading data/chosen_551d_quartic.json (chosen_551d_couplings.py).
One draw of the coefficients of degree 5 and more (hidden invariance kept) is made at degree 10, so a zero of degree k uses the terms of degree <= k of the same W.
`six`   the stored point of data/a2cubed_filters_walks2.json (found with ALL coefficients random, the cubic ones too, so it is not a zero of this W) as a start at
        degree 6, for several draws and several widths around it (`zero`), then 113-bit numbers (sharp + fine): a zero has V < 1e-50 and every relative residual below 1e-9.
`cont`  each zero of degree 6 followed 7, 8, 9, 10; the terms above degree 6 are drawn again for every `high` draw. Starts: the zero, the zero with the fields that
        are off put at 1e-5 to 1e-3, and points moved along the flat set of degree 6.
Masses at consistent order (b565_degree9_solve.numbers). Distances are the largest change of |v| from the start.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE six TABLE.pkl OUT.jsonl SEEDS(a-b) [STARTS] | python FILE cont TABLE.pkl SIX.jsonl OUT.jsonl DRAWS STARTS [KTOP] [BASE SEED]
"""

import json
import sys

import a2cubed_28_joint_walk as wk
import a2cubed_51_check_rules as ru
import b565_degree9_solve as so
import b565_top_rule_true as tz
import b565_top_rule_walk as tw
import numpy as np
from scipy.optimize import least_squares

STORED, NAME, LOW = ru.DATA / "a2cubed_filters_walks2.json", "551D40AD725A matter parity 39 K6 s1", 6
tw.FILE = ru.DATA / "chosen_551d_quartic.json"


def setup(path, seed, high=None, k=10):
    """Potential of degree k: the draw `seed`, and above degree LOW the draw `high` if given."""
    d, m, p = tw.setup(path, k)
    m.draw(np.random.default_rng(seed))
    if high is not None:
        old = {tuple(a): b for a, b in zip(m.x.tolist(), m.c, strict=True) if sum(a) <= LOW}
        m.draw(np.random.default_rng(high))
        m.c = np.array([old.get(tuple(a), b) for a, b in zip(m.x.tolist(), m.c, strict=True)])
    m.seen = m.xold = None
    m.charges = d["charges"]
    plain = p.numbers

    def numbers(v, full=False):                                          # this content has no vector that eats an e: b565_walk.med takes a minimum of that list
        r = plain(v, full)
        if not len(r["vector"]):
            r["vector"] = np.array([np.nan])
        for t in ("yu", "yd", "ye"):                                     # a Yukawa that is exactly zero: b565_walk.med divides by it
            r[t] = np.maximum(r[t], 1e-300)
        return r

    p.numbers = numbers
    return d, m, p


def stored(d):
    r = json.loads(STORED.read_text())[NAME]
    at = {tuple(k): i for i, k in enumerate(map(tuple, d["keys"]))}
    v = np.zeros(d["n"], complex)
    for k, (a, b) in zip(r["on"], r["v"], strict=True):
        v[at[tuple(k)]] = a + 1j * b
    return np.where(np.abs(v) > 1e-9, v, 0)                              # ten of the 52 stored fields are at 1e-22: they are off


def zero(m, v, k, rng=None, log=None):
    """A zero of degree k from v: least squares in log v on the relative equations if v is close; otherwise plain least squares on (F, D) and then Newton on the
    relative equations with the fields below 1e-9, 1e-6 or 1e-4 switched off exactly. (v, misfit, fields switched off, fields switched on, equations left)."""
    so.lm(m, v, k, steps=0)
    x, e, off, put, left = so.reduce(m, v, k, rng=rng, log=log)
    if e < 1e-8:
        return x, e, off, put, left
    q = least_squares(lambda z: m.residual(z, k)[0] * 1e3, wk.real(v), jac=lambda z: m.residual(z, k)[1] * 1e3, max_nfev=400, xtol=1e-15, ftol=1e-15, gtol=1e-15).x
    y = q[: m.n] + 1j * q[m.n:]
    if (m.residual(q, k)[0] ** 2).sum() < 1e-16:
        for low in (1e-9, 1e-6, 1e-4):
            z, e2 = tz.newton(m, np.where(np.abs(y) > low, y, 0), k)
            if e2 < 1e-9:
                return z, e2, [int(i) for i in np.flatnonzero((v != 0) & (z == 0))], [int(i) for i in np.flatnonzero((v == 0) & (z != 0))], []
    return x, e, off, put, left


def six(path, out, seeds, starts=3):
    a, b = map(int, seeds.split("-"))
    with open(out, "a", encoding="utf8") as h:
        for seed in range(a, b + 1):
            d, m, p = setup(path, seed)
            v0 = stored(d)
            keys = [str(z) for z in d["keys"]]
            rng = np.random.default_rng(seed)
            for s in range(int(starts)):
                v = v0.copy()
                if s:                                                    # wider and wider around the stored point; from the fourth on, the fields that are off are put on
                    w = 0.1 * (1 + s % 6)
                    v = v * np.exp(w * rng.normal(size=m.n) + 3j * w * rng.normal(size=m.n))
                    off = v == 0
                    if s > 3:
                        v[off] = 10 ** rng.uniform(-4, -1.5, off.sum()) * np.exp(2j * np.pi * rng.random(off.sum()))
                x, e, off, put, left = zero(m, v, LOW, rng)
                tag = f"seed {seed} start {s}"
                extra = {"seed": seed, "start": s, "switched off": [keys[i] for i in off], "switched on": [keys[i] for i in put], "moved from the stored point": float(np.abs(np.abs(x) - np.abs(v0)).max())}
                print(tag, f"misfit {e:.1e} on {(x != 0).sum()} moved {extra['moved from the stored point']:.3f} off {extra['switched off']} left {left[:6]}", flush=True)
                if e < 1e-8 and np.abs(x).max() < 0.6:
                    so.finish_quad(d, m, p, x, LOW, tag, h, extra)
                else:
                    h.write(json.dumps({"tag": tag, "degree": LOW, "solved": False, "misfit": e, "left": left, "on": int((x != 0).sum()), **extra}) + "\n")
                    h.flush()


def cont(path, file, out, draws=3, starts=6, ktop=10, base=None, which=0):
    draws, starts, ktop = int(draws), int(starts), int(ktop)
    rows = [r for r in map(json.loads, open(file, encoding="utf8")) if r.get("solved") and r["degree"] == LOW and (base is None or r["seed"] == int(base))]
    rows = rows[int(which): int(which) + 1]
    with open(out, "a", encoding="utf8") as h:
        for r in rows:
            v0 = np.array([complex(*z) for z in r["v"]])
            d, m6, _ = setup(path, r["seed"])
            keys = [str(z) for z in d["keys"]]
            rng, pts = np.random.default_rng(7000 + r["seed"]), [v0]
            fl = wk.flat(m6, v0, LOW)
            for _ in range(8 * starts):
                if len(pts) >= max(1, (starts - 1) // 2 + 1):
                    break
                z = wk.real(v0) + 10 ** rng.uniform(-2.5, -1) * (fl.T @ (fl @ (np.tile(np.abs(v0) + 1e-3, 2) * rng.normal(size=2 * m6.n))))
                v = z[: m6.n] + 1j * z[m6.n:]
                v[v0 == 0] = 0
                v, e6, _, _ = so.lm(m6, v, LOW, 200, seconds=20)
                if e6 < 1e-9:
                    pts.append(v)
            print(r["tag"], "flat directions of degree 6 (gauge ones included)", len(fl), "points of the flat set:", len(pts), "moved", [float(f"{np.abs(np.abs(z) - np.abs(v0)).max():.2g}") for z in pts], flush=True)
            for hs in range(draws):
                d, m, p = setup(path, r["seed"], 1000 + hs)
                for s in range(starts):
                    v = pts[(s // 2) % len(pts)].copy()
                    if s % 2:
                        off = v == 0
                        v[off] = 10 ** rng.uniform(-5, -3, off.sum()) * np.exp(2j * np.pi * rng.random(off.sum()))
                    kind = ("zero of degree 6" if s < 2 else f"moved {(s // 2) % len(pts)}") + (", off fields on" if s % 2 else ", same support")
                    x = v
                    for k in range(LOW + 1, ktop + 1):
                        x, e, off, put, left = zero(m, x, k, rng)
                        tag = f"{r['tag']} | high {hs} start {s} {kind} | degree {k}"
                        extra = {"seed": r["seed"], "high": 1000 + hs, "start": s, "kind": kind, "switched off": [keys[i] for i in off], "switched on": [keys[i] for i in put],
                                 "moved from the zero of degree 6": float(np.abs(np.abs(x) - np.abs(v0)).max()), "support changed (fields above 1e-3 on one side only)": int(((np.abs(x) > 1e-3) != (np.abs(v0) > 1e-3)).sum())}
                        print("  ", tag, f"misfit {e:.1e} on {(x != 0).sum()} moved {extra['moved from the zero of degree 6']:.3f} off {extra['switched off']} on {extra['switched on']} left {left[:6]}", flush=True)
                        if not (e < 1e-8 and np.abs(x).max() < 0.6):
                            h.write(json.dumps({"tag": tag, "degree": k, "solved": False, "misfit": e, "left": left, "on": int((x != 0).sum()), **extra}) + "\n")
                            h.flush()
                            break
                        rec = so.finish_quad(d, m, p, x, k, tag, h, extra)
                        if not rec["solved"]:
                            break
                        x = np.array([complex(*z) for z in rec["v"]])


if __name__ == "__main__":
    {"six": six, "cont": cont}[sys.argv[1]](*sys.argv[2:])
