# ruff: noqa: E501, E741
r"""Multiples of three, the proton and the forces in one statement (task origin-8, part B).

residues(): which numbers of families n keep QQQL, uude, udd, QdL and LHu out of W for a class t of order 2^a 3^b (rows of relations2_families.NEED).
poles(n, susy): energy where the first of the three forces becomes strong, one loop, n families from MS on.
reflection(): order 3 models with two Wilson lines, exactly N families and an exact symmetry that changes the sign of W (order 2), so that mu = 4 t is neutral.  Bounded draw of models.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE
"""

import json
import sys
from collections import Counter
from math import exp, gcd, log, pi

import numpy as np
import origin3_quarks as qk
import origin8_twist as tw
from relations2_families import NEED

MZ, INV = 91.19, np.array([59.01, 29.59, 1 / 0.118])        # 1/alpha at MZ, hypercharge with 3/5
SM = np.array([41 / 10, -19 / 6, -7.0])


def residues(top=12):
    out = {}
    for n in range(1, top + 1):
        def bad(p, n=n):
            return [k for k, f in NEED.items() if f(n) % p == 0]
        out[n] = {"t of order 2^a": bad(2), "t of order 3^b": bad(3), "safe for 2^a 3^b": all(gcd(f(n), 6) == 1 for f in NEED.values())}
    return out


def poles(n, susy=True, ms=3e3):
    """(energy of the first pole in GeV or None below 1e19, 1/alpha at 5e17 GeV)."""
    a = INV - SM / (2 * pi) * log(ms / MZ)
    b = np.array([3 / 5, -5.0, -9.0]) + 2 * n if susy else SM + (n - 3) * 4 / 3
    first = min((ms * exp(2 * pi * x / y) for x, y in zip(a, b, strict=True) if y > 0), default=float("inf"))
    return (first if first < 1e19 else None), (a - b / (2 * pi) * log(5e17 / ms)).round(1).tolist()


def orthogonal(un, rng):
    out = []
    while len(un):
        a = un[rng.integers(len(un))]
        out.append(a)
        un = un[np.rint(un @ a) == 0]
    return np.array(out)


def point(w, f):
    """Massless twisted weights at the fixed point f, with multiplicity."""
    t = qk.table()
    s = w[0] + np.array(f) @ w[1:]
    (a, na), (b, nb) = t[int(qk.label(s[:8]))], t[int(qk.label(s[8:]))]
    n = na[:, None] + nb[None]
    P, M = [], []
    for level, mult in ((12, 1), (6, 3)):
        i, j = np.nonzero(n == level)
        P.append(np.c_[a[i], b[j]] / 3)
        M.append(np.full(len(i), mult))
    return np.concatenate(P), np.concatenate(M)


def nets(p, m, fr, y):
    """Net Q, u, d, L, e and the full list of net highest weights with some Standard Model charge."""
    a, b, c = fr
    lab = np.rint(np.c_[p @ a, p @ b, p @ c, 6 * p @ y] * 1000).astype(int)
    k = (lab[:, :3] >= 0).all(1)
    tot = Counter()
    for r, mm in zip(lab[k].tolist(), m[k], strict=True):
        con = (r[1], r[0], r[2], -r[3])
        if con in tot:
            tot[con] -= mm
        else:
            tot[tuple(r)] += mm
    tot = {k: round(v) for k, v in tot.items() if abs(v) > 0.1 and any(k)}
    out = {}
    for f, h in HW.items():
        h = tuple(1000 * x for x in h)
        out[f] = tot.get(h, 0) - tot.get((h[1], h[0], h[2], -h[3]), 0)
    return out, len(tot)


HW = {"Q": (1, 0, 1, 1), "u": (0, 1, 0, -4), "d": (0, 1, 0, 2), "L": (0, 0, 1, -3), "e": (0, 0, 0, 6)}


def is_symmetry(w, flips):
    """The reflection in the roots `flips` takes V to V and each line to minus itself modulo 3 E8, and the massless twisted weights at f to those at -f."""
    def ref(x):
        return x - (x @ flips.T) @ flips
    ok = qk.fam.in3((ref(w[0]) - w[0])[:8]) and qk.fam.in3((ref(w[0]) - w[0])[8:])
    for a in w[1:]:
        ok &= qk.fam.in3((ref(a) + a)[:8]) and qk.fam.in3((ref(a) + a)[8:])
    for f in np.ndindex(3, 3, 3):
        p, q = point(w, f)[0], point(w, [-x % 3 for x in f])[0]
        ok &= sorted(map(tuple, np.rint(6 * ref(p)).astype(int).tolist())) == sorted(map(tuple, np.rint(6 * q).astype(int).tolist()))
    return bool(ok)


def reflection(draws=420, seed=1):
    """Order 3 models with two lines a1, a2 that are sums of orthogonal roots left alone by V.  Half turn of the three planes with the reflection in those roots: an exact symmetry, W -> -W.
    Colour, weak force and hypercharge (5/3, inside E8) are taken orthogonal to those roots, so the symmetry commutes with them.  Returns counts and the models whose only net charged matter is N families."""
    r = qk.fam.e8_roots()
    rng = np.random.default_rng(seed)
    els = tw.kac(3)
    pairs = [(i, j) for i in range(5) for j in range(5) if round(els[i] @ els[i] + els[j] @ els[j]) % 6 == 0 and i + j]
    found, ex, dbl, full = Counter(), {}, Counter(), 0
    for k in range(draws):
        i, j = pairs[k % len(pairs)]
        V = np.r_[els[i], els[j]]
        fl = orthogonal(r[np.rint(r @ V).astype(int) % 3 == 0], rng)
        for _ in range(100):
            c = rng.integers(0, 3, (2, len(fl))) - 1
            if not ((c @ c.T) % 3).any():
                break
        else:
            continue
        used = fl[(c != 0).any(0)]
        w = np.array([V, c[0] @ fl, c[1] @ fl, np.zeros(16)])
        roots, p, m, err = qk.states(w)
        assert err < 1e-9
        rs = roots[(np.rint(roots @ used.T) == 0).all(1)] if len(used) else roots
        un = np.abs((p**2).sum(1) - 2) < 1e-6
        done, seen = set(), set()
        for _ in range(8):
            fr = qk.pick(rs, rng) if len(rs) else None
            if fr is None:
                break
            a, b, c0 = fr
            seen.add(abs(round(qk.count(p, m, fr)[0])))
            for d in r[(np.rint(r @ a) == 0) & (np.rint(r @ b) == -1) & (np.rint(r @ c0) == -1)]:
                B = np.array([a, b, d, c0])
                y = np.linalg.solve(B @ B.T, np.array([0, 0, -5 / 6, 0])) @ B
                if len(used) and np.abs(used @ y).max() > 1e-9:
                    continue
                n, kinds = nets(p, m, fr, y)
                if kinds != 5 or len(set(n.values())) != 1 or not n["Q"]:
                    continue
                nu = nets(p[un], m[un], fr, y)[0]
                s = 1 if n["Q"] > 0 else -1
                key = (abs(n["Q"]), tuple(s * nu[f] for f in "QudLe"), len(used))
                if key not in done:
                    done.add(key)
                    found[key] += 1
                    ex.setdefault(key, {"w": w.tolist(), "colour, weak": [x.tolist() for x in fr], "Y": y.tolist(), "flips": used.tolist(), "roots": len(roots)})
        dbl.update(seen)
        full += bool(done)
    return found, ex, {**dict(sorted(dbl.items())), "models with exactly N families": full}


if __name__ == "__main__":
    for n, r in residues().items():
        print(n, r, "| SUSY: first pole, 1/alpha at 5e17:", poles(n), "| no SUSY:", poles(n, False))
    found, ex, dbl = reflection()
    print("net quark doublets in this class: models", dbl)
    print("(N, untwisted net Q u d L e, reflections used): models")
    for k in sorted(found):
        e = ex[k]
        print("  ", k, found[k], "symmetry checked:", not e["flips"] or is_symmetry(np.array(e["w"]), np.array(e["flips"])), flush=True)
    if len(sys.argv) > 1:
        json.dump([{"N, untwisted, reflections": k, **e} for k, e in ex.items()], open(sys.argv[1], "w"))
