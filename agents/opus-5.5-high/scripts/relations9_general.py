# ruff: noqa: E501
r"""Runs relations9_general.cpp on the stored characters with the Higgs protected and checks what it finds at any degree (task relations-9).

check(): D = 0 with every |v|^2 > 0 (linear programme), no neutral product (a charge y > 0 on S), rank of the masses by integer programmes, F: products of any degree, felt equations against |S| - rank, and Rado's
condition for generic coefficients (rank of one random combination of the differences of exponents of each equation = number of equations).
Run: python FILE CACHE SETS BINARY OUT.jsonl SECONDS MOST DEG_F DEG_M [KEY,..]
"""

import json
import subprocess
import sys
import time

import numpy as np
from relations9_full import Full, another, wall
from relations9_lib import Case, Content, W, contents
from relations9_vertex import pick
from scipy.optimize import linprog


def mask(sup):
    v = sum(1 << int(k) for k in sup)
    return f"{v >> 64} {v & (2**64 - 1)}"


def text(q, g, mass):
    n, r = q.C.shape
    out = [f"{r} {n}", *(" ".join(map(str, v)) for v in q.C.tolist()), " ".join(map(str, (-q.T).tolist())), str(len(g.loops)), *map(mask, g.loops), str(len(g.F))]
    for X, ms in g.F.items():
        out += [f"{g.many[X]} {len(ms)}", *(f"{mask(np.flatnonzero(m))} {np.count_nonzero(m)} " + " ".join(f"{k} {m[k]}" for k in np.flatnonzero(m)) for m in ms)]
    out.append(str(sum(len(b[2]) * len(b[3]) for b in q.blocks)))
    for b, (_, _, A, B, _) in enumerate(q.blocks):
        for i, x in enumerate(A):
            for j, y in enumerate(B):
                out += [f"{b} {i} {j} {len(mass[b, x, y])}", *(mask(m) for m in mass[b, x, y])]
    return "\n".join([*out, str(len(q.blocks)), *(f"{b[4]} {W.get(b[0], 0)}" for b in q.blocks)]) + "\n"


def case(q, deg_f, deg_m):
    g = Full(q, deg_f)
    return g, (g.mass if deg_m <= deg_f else Full(q, deg_m, only="mass").mass)


def run(q, g, mass, binary, seconds, seed=1, want=20):
    return json.loads(subprocess.run([binary, str(seconds), str(seed), str(want)], input=text(q, g, mass), capture_output=True, text=True, check=True).stdout)


def check(q, g, S, rng=None):
    """Everything about S at any degree."""
    rng, C, S = rng or np.random.default_rng(1), q.C[S].astype(float), list(S)
    n, r = C.shape
    z = linprog(np.r_[np.zeros(n), -1], A_eq=np.c_[C.T, np.zeros(r)], b_eq=-q.T / (48 * np.pi**2), A_ub=np.c_[-np.eye(n), np.ones(n)], b_ub=np.zeros(n), bounds=[(0, None)] * (n + 1), method="highs")
    y = linprog(np.zeros(r), A_ub=-C, b_ub=-np.ones(n), bounds=[(None, None)] * r, method="highs")
    o = {"S": len(S), "rank": int(np.linalg.matrix_rank(C)), "least |v|^2 at best": float(z.x[-1]) if z.status == 0 else None, "neutral products": y.status != 0, "masses short": [m for m in q.ranks(S) if m[2] < m[3]]}
    if o["neutral products"]:
        return o
    rows, felt, lonely = [], 0, []
    big = Full.products(q, S, 8)
    for X in g.F:
        h = -q.f[X]
        if wall(q.C, S, h.astype(float)) is not None:
            continue
        ms = big(h, 2)
        if not len(ms):
            a = q.product(h, S)
            if a is None or a.sum() < 2:
                continue
            ms = a[None]
        felt += g.many[X]
        if len(ms) == 1 and not another(q.C[S], h, ms[0]):
            lonely.append(q.c.neu.index(X))
        for _ in range(g.many[X]):
            rows.append(rng.normal(size=len(ms) - 1) @ (ms[1:] - ms[0]) if len(ms) > 1 else np.zeros(n))
    rk = int(np.linalg.matrix_rank(np.array(rows), 1e-8)) if rows else 0
    return o | {"F felt": felt, "neutral combinations": n - o["rank"], "alone": lonely, "rank of the F": rk, "F solvable": not lonely and rk == felt}


def circuits(q, S, rng, tries=30):
    """Supports of neutral products inside S (real multipliers, vertices for random costs)."""
    C, out = q.C[S].astype(float), set()
    n, r = C.shape
    for _ in range(tries):
        z = linprog(rng.random(n), A_eq=np.r_[C.T, np.ones((1, n))], b_eq=np.r_[np.zeros(r), 1], bounds=[(0, None)] * n, method="highs-ds")
        if z.status:
            break
        out.add(tuple(k for k, v in zip(S, z.x, strict=True) if v > 1e-9))
    return out


def hunt(q, g, mass, binary, seconds, step=None, log=False):
    """run() with the neutral products and long F products that its solutions break fed back, until a solution stands or time is over."""
    step = step or max(8.0, seconds / 5)
    t0, rng, k, loops = time.time(), np.random.default_rng(3), 0, set(map(tuple, g.loops))
    while True:
        k += 1
        o = run(q, g, mass, binary, step, k, 6)
        good, left = [], seconds - (time.time() - t0)
        o["rounds"] = k
        tests = o["solutions"] or [o["S"]]
        new = 0
        for S in tests:
            if not S:
                continue
            c = circuits(q, S, rng)
            new += len(c - loops)
            loops |= c
            if c:
                continue
            v = check(q, g, S)
            v["set"] = S
            if v["least |v|^2 at best"] is None or v["least |v|^2 at best"] < 1e-9:
                continue
            good.append(v)
            for X in g.F:                                                       # longer products that S has and the list does not
                a = None if wall(q.C, S, -q.f[X].astype(float)) is not None else q.product(-q.f[X], S)
                if a is not None and a.sum() > g.deg and a.sum() < 40:
                    e = np.zeros(len(q.zero), int)
                    e[S] = a
                    if not len(g.F[X]) or not (g.F[X] == e).all(1).any():
                        g.F[X] = np.vstack([g.F[X], e])
                        new += 1
        g.loops = sorted(loops, key=len)
        if log:
            print("   round", k, "missing", o["least missing, F solvable"], "solutions", len(o["solutions"]), "stand", [(v["S"], v["masses short"], v["F felt"], v["neutral combinations"], v["F solvable"]) for v in good][:3], "loops", len(loops), "new", new, round(time.time() - t0, 1), flush=True)
        whole = [v for v in good if v["F solvable"] and not v["masses short"]]
        o["stand"] = sorted(good, key=lambda v: (not v["F solvable"], sum(m[3] - m[2] for m in v["masses short"])))[:3]
        if whole or left < step:
            return o


def main(cache, sets, binary, out, seconds, most, deg_f, deg_m, keys=""):
    cs, sets = contents(cache), json.load(open(sets))
    with open(out, "a") as f:
        for key in keys.split(",") if keys else sets:
            c = Content(cs[key])
            for z in pick(sets[key], int(most)):
                q = Case(c, z["x"])
                g, mass = case(q, int(deg_f), int(deg_m))
                o = {"key": key, "x": z["x"], "light": z["p"], "U(1)s": len(c.free), "n0, nt": [len(q.zero), len(q.tee)], "hidden steps": len(cs[key]["hidden"])} | hunt(q, g, mass, binary, float(seconds), log=float(seconds) > 50)
                f.write(json.dumps(o) + "\n")
                f.flush()
                print(key, z["p"], len(c.free), o["n0, nt"], "pairs", o["heavy pairs"], "missing", o["least missing, F solvable"], "excess", o["least excess of F, all masses"], "rounds", o["rounds"], [(v["S"], v["masses short"], v["F felt"], v["neutral combinations"], v["F solvable"]) for v in o["stand"]], flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
