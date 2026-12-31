# ruff: noqa: E501
r"""core-ratio62: do the two shortest mass products of the light doublet pair of M62 (8F71D8187AE6) cancel?  (report core-ratio62.md, R15900 to R15919)

Product k = 22.0 96.0 1.1 10.3 11.1 41.0 43.0 109.0 112.0 120.0 times 28.1 82.0 (k = 1) or 26.1 91.0 (k = 2).  Two twist fields (41.0 and 28.1 or 26.1) at the ends, 120.0 at w = 1, nine points integrated.
Numbers are d^12 W / Lambda^9 (g_st out), signs of the vertex algebra of higher_couplings_algebra.py; there F(40) has -0.8909 (28.1 82) + 0.8909 (26.1 91), so the pair stays massless if c1 = -c2.
exact    : F(40); fractional exponents of both integrals and all renamings of the points; pictures (ten fields at w = 1: same integrand point by point); convergence margin; doublet components
tables   : WORK/t{product}{0 or 1}.txt for core_ratio62.cpp (1: twist fields exchanged)
control  : stored coefficients of six and seven fields with two twist fields through the same tables and the same C++ program (WORK/cr62)
summary  : ../data/core_ratio62.json, averages and verdict
WORK = scratch folder with 8F71D8187AE6.pkl (allorders_labels.py) and M62.f.pkl (real_w.py fields).
Run: WORK=... CORE_DATA=.../data PYTHONPATH=../../../src:.:core_pairtest_build python core_ratio62.py <command>     (each about a minute or less)
"""
import itertools
import json
import os
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

REST = "1.1 10.3 11.1 43.0 109.0 112.0 120.0".split()
TWIST, LAST = {1: ["41.0", "28.1"], 2: ["41.0", "26.1"]}, {1: "82.0", 2: "91.0"}
DATA = Path(os.environ.get("CORE_DATA", Path(__file__).resolve().parents[1] / "data"))


class Model:
    def __init__(s):
        import higher_couplings_mc as mc
        from st import cached
        s.mc, s.st = mc, cached()
        s.A, s.al, s.ix = s.st.amp, s.st.amp.al, s.st.IX

    def product(s, k, leg=0, first="120.0", swap=False):
        """(names, fields): twist fields first, then the field at w = 1; LEG: component of the two doublets with total charge zero"""
        c = s.st.c
        at, ch = {n: i for i, n in enumerate(c.name)}, defaultdict(list)
        for i, x in enumerate(s.st.F):
            if i in s.st.new:
                ch[tuple(map(int, x[1]))].append(s.st.new[i])
        goal = -np.sum([c.q[at[n]] for n in TWIST[k] + REST + [LAST[k]]], 0)
        a, b = [(a, b) for a in c.legs[at["22.0"]] for b in c.legs[at["96.0"]] if (np.add(a, b) == goal).all()][leg]
        nn = ["22", "96", *REST, LAST[k]]
        ev = [ch[tuple(int(v) for v in a)][0], ch[tuple(int(v) for v in b)][0], *(s.ix[n] for n in nn[2:])]
        j, tw = nn.index(first), [s.ix[n] for n in TWIST[k]]
        return nn[j:] + nn[:j], [*(tw[::-1] if swap else tw), *ev[j:], *ev[:j]]

    def table(s, o):
        return {k: w for k, w in s.mc.pieces(s.A, o)[0].items() if abs(w) > 1e-12}


class Average:
    """sum of pieces |C| exp(M log|x| + i D arg x + i a), averaged over the sheets w -> -w of the points moved by the half turn (all together: no change)"""
    def __init__(s, m, o):
        acc = m.table(o)
        keys, s.n = list(acc), len(o) - 3
        C, nm = np.array([acc[k] for k in keys]), [x[0] for x in keys[0]]
        L, r = (np.array([[x[i] for x in k] for k in keys]) for i in (1, 2))
        q = np.flatnonzero((abs(L) + abs(r)).max(0) > 1e-9)
        nm, L, r = [nm[i] for i in q], L[:, q], r[:, q]
        s.c, s.a, D = np.log(abs(C)), np.angle(C), np.round(L - r)
        assert abs(L - r - D).max() < 1e-6
        mv = [i for i in range(1, s.n + 1) if m.A.moved(o[2 + i])]
        if m.A.moved(o[2]):
            mv = [-1, *mv]                                     # the point at 1 is moved as well: no sheet of the others may be left out
        s.nm = list(dict.fromkeys(nm + [(a[0], a[1], "+" if a[2] == "-" else "-") for a in nm if a[1] != "0"]))
        at, k = {a: i for i, a in enumerate(s.nm)}, len(nm)
        s.fix = [i for i, a in enumerate(s.nm) if not {a[0], a[1]} & set(mv)]
        s.M, s.D, s.sheets = np.zeros((len(C), len(s.nm))), np.zeros((len(C), len(s.nm))), []
        s.M[:, :k], s.D[:, :k] = L + r, D
        rest = [i for i in range(len(s.nm)) if i not in s.fix]
        for sg in itertools.product((1, -1), repeat=max(len(mv) - 1, 0)):
            e, M, E, ph = dict(zip(mv[1:], sg, strict=False)), np.zeros_like(s.M), np.zeros_like(s.D), np.zeros(len(C))
            for a, i in at.items():
                g = e.get(a[0], 1)
                t = a if a[1] == "0" or g * e.get(a[1], 1) == 1 else (a[0], a[1], "+" if a[2] == "-" else "-")
                M[:, at[t]] += s.M[:, i]
                E[:, at[t]] += s.D[:, i]
                ph += np.pi * s.D[:, i] * (g < 0)
            s.sheets.append((rest, M[:, rest], E[:, rest], ph % (2 * np.pi)))

    def __call__(s, w):
        p = [np.ones_like(w[0]), *w]
        x = np.array([p[a[0]] if a[1] == "0" else p[a[0]] - p[a[1]] if a[2] == "-" else p[a[0]] + p[a[1]] for a in s.nm])
        lg, t = np.log(abs(x)), np.angle(x)
        m, u = s.M[:, s.fix] @ lg[s.fix] + s.c[:, None], s.D[:, s.fix] @ t[s.fix] + s.a[:, None]
        return sum((np.exp(m + M @ lg[q]) * np.cos(u + ph[:, None] + D @ t[q])).sum(0) for q, M, D, ph in s.sheets) / len(s.sheets)

    def write(s, path):
        def row(M):
            return " ".join(repr(float(v)) for v in np.asarray(M).ravel())
        out = [f"{s.n} {len(s.c)} {len(s.nm)} {len(s.sheets)}", *(f"{a[0]} {-1 if a[1] == '0' else a[1]} {0 if a[1] == '0' else 1 if a[2] == '-' else -1}" for a in s.nm), row(s.c), row(s.a)]
        out += [" ".join(map(str, [len(s.fix), *s.fix])), row(s.M[:, s.fix].T), row(s.D[:, s.fix].T)]
        for q, M, D, ph in s.sheets:
            k = np.flatnonzero((abs(M) + abs(D)).max(0) > 1e-9)
            out += [" ".join(map(str, [len(k), *(q[i] for i in k)])), row(M[:, k].T), row(D[:, k].T), row(ph)]
        Path(path).write_text("\n".join(out) + "\n")


def exponents(m, o):
    """left exponents of all pairs of the N points on the z plane modulo 1, in sixths; points: w = 1, integrated ones, infinity, 0"""
    n, got = len(o) - 3, set()
    for key in m.table(o):
        M, e = np.zeros((n + 3, n + 3)), {x[0]: x[1] for x in key}
        for i, j in itertools.combinations(range(n + 1), 2):
            M[i, j] = M[j, i] = e[i, j, "-"]
        for i in range(1, n + 1):
            M[i, n + 2] = M[n + 2, i] = (e[i, "0"] - 1) / 2
        s = -2 - M.sum(1)
        M[1:n + 1, n + 1] = M[n + 1, 1:n + 1] = s[1:n + 1]
        a, b, c = s[0], s[n + 2], -2 - M[n + 1].sum()
        for i, j, v in ((0, n + 2, a + b - c), (0, n + 1, a + c - b), (n + 1, n + 2, b + c - a)):
            M[i, j] = M[j, i] = v / 2
        assert abs(6 * M - np.round(6 * M)).max() < 1e-6
        got.add((np.round(6 * M).astype(int) % 6).tobytes())
    assert len(got) == 1
    return np.frombuffer(got.pop(), int).reshape(n + 3, n + 3)


def collisions(acc, names):
    """{fields that meet: power margin of the worst piece, over the relative signs}: two or more fields at one place, the one at w = 1 included"""
    keys = list(acc)
    nm, T = [x[0] for x in keys[0]], np.array([[x[1] + x[2] for x in k] for k in keys])
    n = len(names)
    g = np.array([v for v in itertools.product((0, 1, -1), repeat=n) if sum(map(abs, v)) > 1 and next(x for x in v if x) == 1])
    C = np.zeros((len(g), len(nm)))
    for q, a in enumerate(nm):
        if a[1] != "0":
            C[:, q] = g[:, a[0]] * g[:, a[1]] == (1 if a[2] == "-" else -1)
    u, out = (C.astype(np.float32) @ T.T.astype(np.float32)).min(1) + 2 * (abs(g).sum(1) - 1), {}
    for v, x in zip(g, u, strict=True):
        f = frozenset(names[i] for i in np.flatnonzero(v))
        out[f] = min(out.get(f, 9.), float(x))
    return out


def exact():
    import coefficient_rule_pictures as cp
    m = Model()
    for k in (1, 2):
        print("F(40), coefficient of", TWIST[k][1], LAST[k], round(complex(m.A.cubic([m.ix[x] for x in ("40.0", TWIST[k][1], LAST[k])])).real, 6))
    E = {k: exponents(m, m.product(k)[1]) for k in (1, 2)}
    print("renaming of the twelve points that takes the exponents (mod 1) of product 1 to product 2:", bool(cp.group(E[1], 1, E[2])), "| to the conjugate:", bool(cp.group(E[1], 1, (-E[2]) % 6)), "| 1 to itself (control):", bool(cp.group(E[1], 1, E[1])))
    rng = np.random.default_rng(1)
    w = np.vstack([np.ones(4), rng.normal(size=(9, 4)) + 1j * rng.normal(size=(9, 4))])
    for k in (1, 2):
        names, _ = m.product(k)
        val, worst, single = [], {}, -9.
        for f in names:
            nn, o = m.product(k, first=f)
            j = names.index(f)
            u = np.vstack([w[j:], w[:j]])[1:] / w[j]
            val.append(Average(m, o)(u) * np.exp(2 * np.log(abs(u)).sum(0)))      # measure prod d2w / |w|^2 does not change
            here = collisions(m.table(o), nn)
            single = max(single, min(here.values()))
            for c, x in here.items():
                worst[c] = max(worst.get(c, -9.), x)
        a, b = Average(m, m.product(k)[1])(w[1:]), Average(m, m.product(k, leg=1)[1])(w[1:])
        print(f"product {k}: ten fields at w = 1, largest relative difference of the integrand {np.max(abs(np.array(val) / val[0] - 1)):.0e} | smallest margin over {len(worst)} collisions away from the twist fields, best picture for each {min(worst.values()):.2f}, in one picture {single:.2f} | other component of the doublets / this one", np.round(b / a, 9).tolist())


def tables():
    m = Model()
    for k, s in itertools.product((1, 2), (0, 1)):
        Average(m, m.product(k, swap=bool(s))[1]).write(Path(os.environ["WORK"]) / f"t{k}{s}.txt")


def control(first=0, last=99, secs=5):
    m, W = Model(), Path(os.environ["WORK"])
    d = json.loads((DATA / "core_pairtest.json").read_text())["integrals"]["values"]
    todo = [k.split() for k in d if all(a in m.ix for a in k.split()) and sum(bool(m.al.tw[m.ix[a]]) for a in k.split()) == 2]
    for nn in todo[int(first):int(last)]:
        tw, ev = [m.ix[a] for a in nn if m.al.tw[m.ix[a]]], [a for a in nn if not m.al.tw[m.ix[a]]]
        best = None
        for j in range(len(ev)):
            o = tw + [m.ix[a] for a in ev[j:] + ev[:j]]
            acc = m.table(o)
            x = m.mc.margin(acc, len(o) - 3, True) if acc else None
            if x is not None and (best is None or x > best[0] + 1e-9):
                best = x, o
        Average(m, best[1]).write(W / "c.txt")
        subprocess.run([W / "cr62", W / "c.txt", W / "c", "train", str(secs), "1", "10"], capture_output=True, check=True)
        r = json.loads(subprocess.run([W / "cr62", W / "c.txt", W / "c", "run", str(secs), "2"], capture_output=True, text=True, check=True).stdout)
        print(" ".join(nn), "| stored", d[" ".join(nn)], f"| here {r['mean']:+.4f} +- {r['err']:.4f}", flush=True)


def mean(q):
    n, m, e = (np.array([a[i] for a in q]) for i in ("n", "mean", "err"))
    a = (n * m).sum() / n.sum()
    return a, np.sqrt((n**2 * e**2).sum()) / n.sum(), (((m - a) / e)**2).sum(), len(q)


def summary():
    d = json.loads((DATA / "core_ratio62.json").read_text())
    G = {}
    for b in ("first", "second"):
        for t in sorted({a["table"] for a in d[b]}):
            G[b, t] = mean([a for a in d[b] if a["table"] == t])
            print(b, t, "{:+.4f} +- {:.4f} chi2 {:.1f} runs {}".format(*G[b, t]))
    a, b = G["second", "t10"], G["second", "t20"]
    s, e = a[0] + b[0], np.hypot(a[1], b[1])
    print(f"second batch: c1 + c2 = {s:+.4f} +- {e:.4f}, {s / e:.1f} errors from zero ->", "HEAVY" if abs(s) > 5 * e else "NOT DECIDED")
    c = {}
    for k in "12":
        x = np.array([v[:2] for (_, t), v in G.items() if t[1] == k])
        w = x[:, 1]**-2.
        c[k] = (w * x[:, 0]).sum() / w.sum(), w.sum()**-.5
        print(f"c{k}, everything: {c[k][0]:+.4f} +- {c[k][1]:.4f}")
    s, e = c["1"][0] + c["2"][0], np.hypot(c["1"][1], c["2"][1])
    top = abs(s) + 2 * e
    print(f"c1 + c2, everything: {s:+.4f} +- {e:.4f}; |c1 + c2| below {top:.4f} (two errors)")
    print("mass from the two products, GeV at the points 0 to 7, below:", " ".join(f"{top * v:.0e}" for v in d["mass with coefficient one, GeV"]))


if __name__ == "__main__":
    {"exact": exact, "tables": tables, "control": control, "summary": summary}[sys.argv[1]](*sys.argv[2:])
