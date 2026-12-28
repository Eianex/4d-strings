# ruff: noqa: E501, E741
r"""Scalars of the survivors of nosusy_confine_filter: Higgs doublets, coloured scalars, slope along flat directions, exotic masses  (task nosusy-confine).

Masses: estimate m^2 = 1.36 S + 10.8 + q.T (rms error 23, T exact) or, with MASSES.json, the integrated ones of nosusy_e6_masses.
Vevs that keep SM x H: fields neutral under both.  Vevs that keep the Standard Model and every integer charge: SM-neutral fields.  Without vevs and with either set turned on, the fermions that no mass term
allowed by the remaining charges can pair, each half apart: neutral under H beyond the three families (45 weights), and charged under H.
Run: python FILE FILTERED.json [MASSES.json]
"""
import json
import sys

import numpy as np
from nosusy_confine_filter import unpaired
from nosusy_e6_engine import Left
from nosusy_e6_masses import M6, fi, fields
from nosusy_e6_scan import orient
from nosusy_e6_vacuum import lowest
from nosusy_z3_class import algebra
from nosusy_z3_stable import sums
from nosusy_z3_vacuum import orbit
from scipy.optimize import linprog


def span(x):
    if not len(x):
        return x
    s = np.linalg.svd(x)
    return s[2][:(s[1] > 1e-5).sum()]


def cubic(W, on):
    """Charge-allowed cubic terms with two of the fields that are on: without them |dW|^2 vanishes at this order along the direction."""
    return sum(int((np.abs(W + a + b).max(1) < 1e-4).sum()) for i, a in enumerate(on) for b in on[i:])


def left_over(p, half, neu, blocks, Y, vevs):
    """Unpaired weights (H-neutral beyond 45, H-charged) when the fields `vevs` are on: only charges orthogonal to them survive."""
    n = p.shape[1]
    B = np.linalg.svd(np.vstack([span(vevs), np.zeros((1, n))]))[2][len(span(vevs)):]
    B = np.vstack([*blocks, B])
    a = b = 0
    for t in (0, 1):
        for k, w in ((neu & (half == t), 0), (~neu & (half == t), 1)):
            u = int(unpaired(p[k], [B], Y).sum())
            a, b = a + (u if w == 0 else 0), b + (u if w else 0)
    return a - 45, b


if __name__ == "__main__":
    L = Left("E6E6E6A2A2")
    exact = json.loads(open(sys.argv[2]).read()) if len(sys.argv) > 2 else None
    todo = [x for x in json.loads(open(sys.argv[1]).read()) if x["masses"] and x["extra"] == 0 and x["gap"][0] < .4]
    for x in todo:
        V = tuple(x["V"])
        if exact and exact["V"] != ",".join(map(str, V)):
            continue
        fl, st = fields(M6(L, V))
        q = np.array([f[1] for f in fl])
        if exact:
            assert np.abs(q - np.array([r["q"] for r in exact["rows"]])).max() < 1e-5
            mass, err = np.array([r["smooth"] + r["pole"] for r in exact["rows"]]), np.array([r["error"] for r in exact["rows"]])
        else:
            mass, err = 1.36 * sums(st, q, np.array([f[2] for f in fl])) + 10.8 + q @ fi(st), np.full(len(q), 23.)
        W, F = [], []
        for i, y in enumerate(q):
            o = orbit(y, st["roots"])
            W, F = W + o, F + [i] * len(o)
        W, F = np.array(W), np.array(F)
        al, k = algebra(st["roots"]), st["fe"][2][:, 0] > 0
        p, half = st["fe"][1][k], st["fe"][0][k][:, 1]
        a, Y = al[x["w"]][1], np.array(x["Y"])
        c, _ = orient(p, al[x["c"]][1], a)
        H = np.vstack([al[f][1] for f in x["H"]])
        col, wk, y, h = np.abs(W @ c.T).max(1) > .5, np.abs(W @ a[0]) > .5, W @ Y, np.abs(W @ H.T).max(1) > .5
        sm = ~col & ~wk & (np.abs(y) < 1e-3)
        sets = {"every weight": np.ones(len(W), bool), "neutral under the SM": sm, "neutral under SM x H": sm & ~h}
        print("\nV", V, "".join(x["algebra"]), "N_b - N_f", st["n"], "H", x["HN"], x["H"], "k_Y", x["kY"], "scalar multiplets", len(q), "anomalous part", bool(np.abs(q @ fi(st)).max() > 1e-6))
        kind = {i: "".join(t for t, m in (("3", col), ("2", wk), ("H", h)) if m[F == i].any()) + f" Y={sorted(set(np.round(y[F == i], 2).tolist()))[-1]}" for i in range(len(q))}
        neg = [(i, kind[i], round(float(mass[i]), 1)) for i in np.argsort(mass) if mass[i] < 0]
        print("   negative at the origin:", neg)
        for n, s in (("Higgs doublets", ~col & wk & (np.abs(np.abs(y) - .5) < 1e-3) & ~h), ("coloured", col), ("neutral under SM x H", sm & ~h), ("fractional or bound to H", h & ~sm)):
            i = sorted(set(F[s].tolist()), key=lambda i: mass[i])
            print("  ", n, len(i), [(j, round(float(mass[j]), 1), round(float(err[j]), 1)) for j in i][:12])
        for n, s in sets.items():
            r = linprog(mass[F][s], A_eq=np.vstack([W[s].T, np.ones(s.sum())]), b_eq=np.r_[np.zeros(W.shape[1]), 1.], method="highs") if s.any() else None
            r = None if r is None or r.status else r
            on = [] if r is None else sorted(set(F[s][r.x > 1e-8].tolist()))
            print("   slope,", n + ":", "no direction with D = 0" if r is None else (round(float(r.fun), 1), "+-", round(float(err[F][s] @ r.x), 1), on, "cubic terms of W with two of them", cubic(W, W[s][r.x > 1e-8])))
        for n, s in sets.items():                                       # lowest point near the origin with these fields only, then every mass around it
            if s.any():
                t = lowest(W[s], mass[F][s])
                m2 = mass[F] + W @ (W[s].T @ t)
                rest = np.ones(len(W), bool)
                rest[np.flatnonzero(s)[t > 1e-3]] = False
                j = np.argsort(np.where(rest, m2, 1e9))[:6]
                print("   lowest point,", n + ":", "V", round(float(mass[F][s] @ t / 2), 1), "sum |phi|^2", round(float(t.sum()), 1), "on", sorted({(int(i), kind[i]) for i in F[s][t > 1e-3]}), "| lightest others", [(int(F[i]), kind[F[i]], round(float(m2[i]), 1)) for i in j])
        neu = np.abs(p @ H.T).max(1) < .5
        for n, v in (("no vev", W[:0]), ("SM x H neutral fields on", W[sets["neutral under SM x H"]]), ("SM neutral fields on", W[sm])):
            blocks = [c, a] + ([H] if n != "SM neutral fields on" else [])
            print("   weights without partner,", n + ":", left_over(p, half, neu, blocks, Y, v))
