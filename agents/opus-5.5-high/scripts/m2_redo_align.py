# ruff: noqa: E501
"""The stored vacuum of 0D0A9B9832EE moved to a = <66 75> = 0 and b = <52 53> = 0 on the same support, where W of degree 9 vanishes with its first derivatives (task m2-redo, section 2).

With every field on, W starts at degree 9: 13 34 43 72 73 (alpha a^2 + beta a b + gamma b^2), a and b the hidden invariants of two doublets of the second SU(2).
LABELS TERMS MAP ZEROS POINTS.jsonl LINE OUT.jsonl      F (to degree 8), D, a and b solved together; rank of all of them; the certificate in the format of m2_redo_point.py
Run in agents/opus-5.5-high: PYTHONPATH=../../src:scripts python scripts/FILE ...
"""

import json
import sys
import time

import mpmath as mp
import numpy as np


def main(labels, terms, mapp, zf, points, line, out):
    import m2_redo_point as mq
    import m2_redo_w as mw
    import real_w_map as rm
    import wide2_chosen as w

    mp.mp.dps = 90
    t0 = time.time()
    p, ex = mw.setup(labels, terms, mapp, zf)
    c = p.c
    r = [json.loads(s) for s in open(points)][int(line)]
    full = mq.full(p, ex, w.XI, r["seed"], r["law"], dict(zip(mq.KNOWN, r["signs of the known products"], strict=True)))
    x0 = np.zeros(p.n, complex)
    for k, (a, b) in r["x"].items():
        x0[c.of[c.name.index(k)]] = complex(float(a), float(b))
    on = np.flatnonzero(np.abs(x0) > 0)
    ex_ = lambda q: json.dumps(q, default=float)  # noqa: E731

    # the two invariants, from the components that the monomials of degree 9 show: 66.0 75.1 - 66.1 75.0 and 52.1 53.1 (+-) 52.2 53.0; the signs from the raising matrices
    def invariant(i, k):
        ms = [(a, b) for a in range(len(c.d["mult"][i]["high"])) for b in range(len(c.d["mult"][k]["high"])) if c.at[i, a] in c.of and c.at[k, b] in c.of]
        ra, rb = c.raising(i), c.raising(k)
        rows = {}
        for q in range(len(ra)):
            if all(np.abs(ra[q][a]).max() < 1e-9 and np.abs(rb[q][b]).max() < 1e-9 for a, b in ms):
                continue
            for n, (a, b) in enumerate(ms):
                for a2 in np.flatnonzero(np.abs(ra[q][a]) > 1e-9):
                    rows.setdefault((q, int(a2), b), {}).setdefault(n, 0)
                    rows[q, int(a2), b][n] += ra[q][a, a2]
                for b2 in np.flatnonzero(np.abs(rb[q][b]) > 1e-9):
                    rows.setdefault((q, a, int(b2)), {}).setdefault(n, 0)
                    rows[q, a, int(b2)][n] += rb[q][b, b2]
        # only the root that connects components that are on
        best = []
        for q in range(len(ra)):
            m = np.array([[z.get(n, 0) for n in range(len(ms))] for key, z in rows.items() if key[0] == q and len(z) == 2])
            if len(m):
                best.append(m[0])
        return ms, best

    inv = {}
    for i, k in ((66, 75), (52, 53)):
        ms, eq = invariant(i, k)
        inv[i, k] = ms, eq
        print(i, k, [(c.name[c.at[i, a]], c.name[c.at[k, b]]) for a, b in ms], [e.tolist() for e in eq], flush=True)
    sa = {}
    for (i, k), (ms, eq) in inv.items():
        e = eq[0]
        n1, n2 = np.flatnonzero(e)
        sa[i, k] = [(c.of[c.at[i, ms[n1][0]]], c.of[c.at[k, ms[n1][1]]], 1), (c.of[c.at[i, ms[n2][0]]], c.of[c.at[k, ms[n2][1]]], -int(round(e[n1] / e[n2])))]
    print({k: [(c.name[c.v[a]], c.name[c.v[b]], s) for a, b, s in v] for k, v in sa.items()}, flush=True)

    def ab(x):
        return [sum(s * x[a] * x[b] for a, b, s in v) for v in sa.values()]

    print("a, b at the start", [complex(z) for z in ab(x0)])
    sy = w.System(full)

    def res(x):
        z = ab(x)
        return np.r_[sy.res(x), [z[0].real, z[0].imag, z[1].real, z[1].imag]]

    def jac(x):
        h, col = 1e-5, []
        for a in on:
            for u in (1, 1j):
                d = np.zeros(p.n, complex)
                d[a] = h * u
                col.append((res(x + d) - res(x - d)) / (2 * h))
        return np.array(col).T

    x = x0.copy()
    for k in range(200):
        q = res(x)
        n = np.linalg.norm(q)
        if k % 10 == 0:
            print(k, n, np.linalg.norm(x - x0) / np.linalg.norm(x0), flush=True)
        if n < 1e-14:
            break
        s = np.linalg.lstsq(jac(x), -q, rcond=1e-7)[0]
        s = s[::2] + 1j * s[1::2]
        t = min(1, 0.1 * np.linalg.norm(x) / np.linalg.norm(s))
        while t > 1e-6:
            y = x.copy()
            y[on] += t * s
            if np.linalg.norm(res(y)) < n:
                break
            t /= 2
        x = y
    j = jac(x)
    sv = np.linalg.svd(j, compute_uv=False)
    print("residual", np.linalg.norm(res(x)), "distance", np.linalg.norm(x - x0) / np.linalg.norm(x0), "small vevs", {c.name[c.v[i]]: float(abs(x[i])) for i in on if abs(x[i]) < 0.02}, "sv", (sv / sv[0])[(sv > 1e-9 * sv[0])][-3:], (sv > 1e-7 * sv[0]).sum(), flush=True)
    # the constraint switches fields off; what is left is a zero of F and D alone on the smaller support
    x[np.abs(x) < 1e-8] = 0
    m = rm.realmany(full, ex)
    w.exact_d(m)
    x = sy.descend(x, True)[0]
    z, cert = w.certify_once(p, full, m, x, w.refine_mp)
    xc = np.array([complex(v) for v in z])
    o = {"line": r["line"], "law": r["law"], "seed": r["seed"], "signs of the known products": r["signs of the known products"], "constraint": "<66 75> = <52 53> = 0", **w.describe(p, sy, xc), **cert, "|a|, |b|": [float(abs(complex(q))) for q in ab(z)],
         "real rank of (F, D, a, b), of (F, D) at the limit": [int((sv > 1e-7 * sv[0]).sum()), int((lambda t: (t > 1e-7 * t[0]).sum())(np.linalg.svd(j[:-4], compute_uv=False)))], "exactly the Standard Model group": bool(w.clean(p, xc)), "relative distance": float(np.linalg.norm(xc - x0) / np.linalg.norm(x0)),
         "switched off": [c.name[c.v[i]] for i in on if z[i] == 0], "x": {c.name[c.v[i]]: [mp.nstr(mp.re(z[i]), 75), mp.nstr(mp.im(z[i]), 75)] for i in on if z[i] != 0}, "seconds": round(time.time() - t0)}
    with open(out, "a") as h:
        h.write(ex_(o) + "\n")
    print(ex_({k: v for k, v in o.items() if k != "x"}))
    print({k: round(abs(complex(float(a), float(b))), 4) for k, (a, b) in o["x"].items()})


if __name__ == "__main__":
    main(*sys.argv[1:])
