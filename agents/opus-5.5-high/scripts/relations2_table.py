# ruff: noqa: E501
r"""Table by the order of t (class of W under what the vevs leave exact): which of masses, light Higgs, neutrino masses and proton operators can go together (task relations-2).

One class for each of Q, u, d, L, e: this is not assumed, it follows from the measured mixing (every entry of both mixing matrices is non-zero, two different neutrino splittings).
All masses of quarks and charged leptons from W, every extra pair massive from W, one universal axion, no fractional charge:
  E1  mu = 4 t        E2  3 (3 q + l) = 8 t - 4 mu      (exact in the group: see flux() for the reason why E1 holds for discrete charges too)
A rotation by hypercharge puts q = 0.  Every solution in Z_N is listed for N = 2^a 3^b up to 72 and put in the row of the order of t.
A cyclic group is enough: a set of forbidden or allowed products is seen by characters, and each statement of the table is one equation in the subgroup that one character sees; `text` gives the proof by hand.
flux(): the number of zero modes in the magnetic background v on S2 x S2 is sum (w.v)^2; for two v of the same length the axion turns by the same angle.  v3 = (1,-1,0|0,0), v = (0,0,1|-1,0): the difference
is E1, with whole numbers: it holds modulo N, for the five orders of arXiv:1102.3595 too.
Run: python FILE [OUT.json]
"""

import itertools
import json
import sys
from collections import defaultdict
from math import gcd

import numpy as np

OPS = ("QQQL", "uude", "udd", "QdL", "LHu")


def solutions(n):
    """Arrays of every solution (l, hu, hd, t) in Z_n."""
    r = np.arange(n)
    hu, hd = (x.ravel() for x in np.meshgrid(r, r, indexing="ij"))
    out = []
    for t in range(n):
        ok = (hu + hd - 4 * t) % n == 0
        a, b = hu[ok], hd[ok]
        for l in range(n):  # noqa: E741
            if (3 * l - 8 * t + 4 * 4 * t) % n == 0:
                out.append(np.stack([np.full(len(a), l), a, b, np.full(len(a), t)], 1))
    return np.vstack(out)


def read(s, n):
    l, hu, hd, t = s.T  # noqa: E741
    u, d, e = t - hu, t - hd, t - l - hd
    on = lambda x: (x - t) % n == 0  # noqa: E731
    return {"mu neutral": (hu + hd) % n == 0, "mu in W": on(hu + hd), "LLHuHu": on(2 * l + 2 * hu), "QQQL": on(l), "uude": on(2 * u + d + e), "udd": on(u + 2 * d), "QdL": on(d + l), "LHu": on(l + hu)}


def table(nmax=72):
    rows = defaultdict(lambda: defaultdict(set))
    for n in range(1, nmax + 1):
        m = n
        for p in (2, 3):
            while m % p == 0:
                m //= p
        if m > 1:
            continue
        s = solutions(n)
        z = read(s, n)
        order = np.array([n // gcd(n, int(t)) if t % n else 1 for t in s[:, 3]])
        for o in sorted(set(order.tolist())):
            k = order == o
            for w in (False, True):
                k2 = k & (z["LLHuHu"] == w)
                for c in {tuple(bool(z[x][i]) for x in ("mu neutral", "mu in W", *OPS)) for i in np.flatnonzero(k2)}:
                    rows[o][w].add(c)
    out = {}
    for o, v in sorted(rows.items()):
        out[o] = {}
        for w, cs in v.items():
            out[o]["neutrino operator allowed" if w else "neutrino operator forbidden"] = {
                "mu": sorted({"neutral" if c[0] and not c[1] else "in W" if c[1] and not c[0] else "both" if c[0] else "none" for c in cs}),
                "can be allowed": [x for i, x in enumerate(OPS) if any(c[2 + i] for c in cs)],
                "always allowed": [x for i, x in enumerate(OPS) if all(c[2 + i] for c in cs)],
                "sets of operators": sorted("+".join(x for i, x in enumerate(OPS) if c[2 + i]) or "none" for c in {(0, 0, *c[2:]) for c in cs})}
    return out


def light(kind, n):
    """One extra pair of the given kind stays light: its mass is in K, not in W.  Classes in Z_n with t of order 3 and mu neutral; sets of allowed operators, neutrino operator allowed.
    For d the exchange of the light triplet is listed too: a = class of the one like d, - a = its partner; 'exchange' means that two couplings that together destroy the proton are both in W."""
    c1 = {"Q": 1, "u": 0, "d": 1, "L": -1, "e": -1, "8": 4, "W": -1}[kind]            # E1: mu = (4 - c1) t
    c2 = {"Q": 1, "u": -1, "d": -1, "L": 1, "e": 0, "8": -3, "W": 2}[kind]            # E2: 3 (3 q + l) = 8 t - 4 mu + c2 t
    t, r, out = n // 3, np.arange(n), set()
    mu = (4 - c1) * t
    if mu % n:
        return "mu not neutral"
    for l, hu in itertools.product(r, r):  # noqa: E741
        if (3 * l - 8 * t + 4 * mu - c2 * t) % n == 0:
            z = {k: bool(v[0]) for k, v in read(np.array([[l, hu, mu - hu, t]]), n).items()}
            if not z["LLHuHu"]:
                continue
            ops = [k for k in OPS if z[k]]
            u, d, e = t - hu, t - (mu - hu), t - l - (mu - hu)
            on = lambda x: (x - t) % n == 0  # noqa: E731
            for a in r if kind == "d" else ():
                qq, ue, ql, ud = on(-a), on(u + e - a), on(l + a), on(u + d + a)
                if (qq or ud) and (ue or ql):
                    ops = [*ops, "exchange"] if "exchange" not in ops else ops
            if (u + e) % n == 0:
                ops.append("dimension 6 in K")
            out.add("+".join(ops) or "none")
    return sorted(out) or "no solution"


W5 = [tuple(int(i == j) for i in range(5)) for j in range(5)]


def flux(v, q10, q5, hu, hd, qth=1):
    """sum over fermions of charge x (w.v)^2 for three families, two Higgs doublets and gauginos."""
    dot = lambda w: sum(a * b for a, b in zip(w, v, strict=True))  # noqa: E731
    ten = sum((dot(a) + dot(b)) ** 2 for a, b in itertools.combinations(W5, 2))
    five = sum(dot(a) ** 2 for a in W5)
    h = sum(dot(a) ** 2 for a in W5[3:])
    adj = sum((dot(a) - dot(b)) ** 2 for g in (W5[:3], W5[3:]) for a, b in itertools.permutations(g, 2))
    return 3 * ten * (q10 - qth) + 3 * five * (q5 - qth) + h * (hu + hd - 2 * qth) + adj * qth


LEE = {4: (1, 1, 0, 0), 6: (5, 3, 4, 0), 8: (1, 5, 0, 4), 12: (5, 9, 4, 0), 24: (5, 9, 16, 12)}                  # M: q10, q5, Hu, Hd of table 2.1 of arXiv:1102.3595


def main(out=None):
    t = table()
    for o, v in t.items():
        for w, r in v.items():
            print(o, w, r)
    f = {}
    for m, (a, b, u, d) in LEE.items():
        weak = (flux((0, 0, 0, 1, -1), a, b, u, d) - flux((1, -1, 0, 0, 0), a, b, u, d)) % m
        mix = (flux((0, 0, 1, -1, 0), a, b, u, d) - flux((1, -1, 0, 0, 0), a, b, u, d)) % m
        assert (mix - (u + d - 8)) % m == 0
        f[m] = {"weak - colour": weak, "mixed - colour": mix}
    print("magnetic backgrounds, difference modulo M:", f)
    g = {f"one light {k} pair, classes in Z_{n}": light(k, n) for n in (3, 9) for k in ("Q", "u", "d", "L", "e", "8", "W")}
    for k, v in g.items():
        print(k, v)
    if out:
        json.dump({"t of order 3 with one light pair": g, "by order of t": t, "flux test of the five orders": f}, open(out, "w"), indent=1)
    return t, f


if __name__ == "__main__":
    main(*sys.argv[1:])
