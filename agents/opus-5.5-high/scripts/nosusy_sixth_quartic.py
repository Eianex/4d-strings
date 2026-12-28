# ruff: noqa: E501, E741
r"""Tree energy of the strings of turn-theorem whose scalars come from sectors that keep different supersymmetries  (task nosusy-sixth, steps 1 and 3).

There are no cubic couplings (nosusy_sixth_right).  Quartic: method of nosusy_quarter_fall.contact, with the exact supercurrent of E6: the four-point amplitude of 1 1* 2 2* is sum_f |c_f|^2 I(w1.w2, k1.(k2 + f)) minus the same picture term,
and its constant part C gives V = lam_12 |1|^2 |2|^2, lam_12 = -C, lam_11 = -C / 2.  Averaged over the phases V = (1/2) t.lam.t with t = |phi|^2 >= 0.  A negative value for some t is a fall at tree level; a non-negative average decides nothing by itself.
A pair falls alone when lam_12 < -1 (lam_11 = 1 for every field).
Run: python FILE KIND LIST.json OUT.json [pairs | CENSUS.json | I J M]     KIND = six, z6i, e6four;  pairs: only the least lam_12, strings with net three Q or 10;  CENSUS: the strings with three complete families there, full descent
"""
import json
import sys
from collections import Counter

import mpmath as mp
import numpy as np
from nosusy_sixth_census import load
from nosusy_sixth_right import Current
from turn_theorem_spectrum import LX, TOL

mp.mp.dps = 40
MEMO = {}
DEN = 36


def one(W, n, n0):
    """(constant part, residual) for one piece of the supercurrent; everything is linear in the pieces."""
    key = round(DEN * W), round(DEN * n), round(DEN * n0)
    if key not in MEMO:
        W, n, n0 = (mp.mpf(x) / DEN for x in key)

        def whole_plane(a, b, t):
            return mp.gamma(1 + a) * mp.gamma(t - 1) * mp.gamma(1 - b - t) * mp.rgamma(-b) * mp.rgamma(2 - t) * mp.rgamma(a + t)
        if not hasattr(one, "M"):
            one.pts = [(mp.mpf(x) * mp.mpf("1e-9"), mp.mpf(y) * mp.mpf("1e-9")) for x, y in ((3, 1), (1, 2), (-2, 5), (4, -1), (2, 7), (-3, 1), (5, 3))]
            M = mp.matrix(len(one.pts), 4)
            for i, (t, m) in enumerate(one.pts):
                s = -t - m
                M[i, 0], M[i, 1], M[i, 2], M[i, 3] = 1, (s - m) / t, (t - m) / s, (t - s) / m
            one.M = M
        b = mp.matrix(len(one.pts), 1)
        for i, (t, m) in enumerate(one.pts):
            b[i] = whole_plane(m - W, m - n, t) - t * whole_plane(m - W, m - n0, t)
        x = mp.lu_solve(one.M, b)
        MEMO[key] = x[0], one.M * x - b
    return MEMO[key]


def quartic(w, K, cur):
    """(lam, worst residual, asymmetry) of the complex fields (w_i; K_i)."""
    n = len(w)
    W, K0 = w @ w.T, K @ K.T
    lam, worst, memo = np.zeros((n, n)), 0., {}
    for j in range(n):
        p = {}
        for k, a in cur.raise_(K[j]):                                      # merge pieces with the same products
            p[tuple(np.round(k, 6))] = p.get(tuple(np.round(k, 6)), 0) + abs(a)**2
        N = K @ np.array(list(p)).T
        a = np.array(list(p.values()))
        for i in range(n):
            h = Counter()
            for x, y in zip(np.round(DEN * N[i]).astype(int).tolist(), a.tolist(), strict=True):
                h[x] += y
            key = round(DEN * W[i, j]), round(DEN * K0[i, j]), tuple((x, round(y, 6)) for x, y in sorted(h.items()))
            if key not in memo:
                c, r = mp.mpf(0), mp.matrix(7, 1)
                for x, y in h.items():
                    u, v = one(W[i, j], x / DEN, K0[i, j])
                    c, r = c + mp.mpf(y) * u, r + mp.mpf(y) * v
                memo[key] = -float(c), float(mp.norm(r))
            lam[i, j] = memo[key][0]
            worst = max(worst, memo[key][1])
    lam[np.diag_indices(n)] /= 2
    return (lam + lam.T) / 2, worst, float(np.abs(lam - lam.T).max())


def lowest(lam, tries=40, seed=0):
    """Smallest t.lam.t with t >= 0, sum t = 1 found by projected descent from bounded starts (all single pairs and `tries` random points)."""
    n = len(lam)
    best = (float(np.diag(lam).min()), np.eye(n)[int(np.diag(lam).argmin())])
    d = np.diag(lam)
    a = lam - d[:, None]
    b = d[None] - lam
    den = a + b                                                           # pair (i, j): t = (x, 1 - x)
    with np.errstate(divide="ignore", invalid="ignore"):
        x = np.clip(np.where(np.abs(den) > 1e-12, b / den, .5), 0, 1)
    v = x**2 * d[:, None] + 2 * x * (1 - x) * lam + (1 - x)**2 * d[None]
    order = np.argsort(v, None)[:10]
    rng = np.random.default_rng(seed)
    starts = []
    for q in order:
        i, j = divmod(int(q), n)
        t = np.zeros(n)
        t[i] += x[i, j]
        t[j] += 1 - x[i, j]
        starts.append(.98 * t + .02 / n)
    starts += [rng.dirichlet(np.full(n, .3)) for _ in range(tries)]
    s = np.abs(lam).max() + 1e-9
    for t in starts:
        for _ in range(3000):                                              # multiplicative descent keeps t >= 0
            g = lam @ t
            t = t * np.exp(-.5 * (g - t @ g) / s)
            t /= t.sum()
        e = float(t @ lam @ t)
        if e < best[0]:
            best = e, t
    return best


CUR = {}


def fields(kind, r):
    """Complex fields: weights, K0, sector labels."""
    *_, sca, _J = load(kind, r)
    w, K, lab = [], [], []
    for a, b, p, k in sca:
        z = np.r_[p, k]
        z = z[np.abs(z) > 1e-6]
        if z[0] > 0:                                                       # one of each particle-antiparticle pair
            w.append(p)
            K.append(k)
            lab.append((a, b))
    return np.array(w), np.array(K), lab


def study(kind, r, tries=40):
    w, K, lab = fields(kind, r)
    if "c" not in CUR:
        CUR["c"] = Current(LX["E6"].rho / 6, (1 / 6, 1 / 6, -1 / 3), 6)
    lam, res, asym = quartic(w, K, CUR["c"])
    v, t = lowest(lam, tries)
    c = Counter()
    for q in np.flatnonzero(t > 1e-4):
        c[f"{lab[q][0]}{lab[q][1]}"] += float(t[q])
    return {"fields": len(w), "residual": res, "asymmetry": asym, "least": v, "single least": float(np.diag(lam).min()), "pair least": float(lam.min()), "support": {k: round(x, 3) for k, x in sorted(c.items())}, "sectors": dict(Counter(f"{a}{b}" for a, b in lab))}, (w, K, lab, lam)


PAIR = {}


def pairs(kind, r):
    """Least lam_12 between an odd scalar and any other: the right states are the same few in every string, so lam is a stored function of (K_1, K_2, w_1.w_2)."""
    w, K, lab = fields(kind, r)
    if "c" not in CUR:
        CUR["c"] = Current(LX["E6"].rho / 6, (1 / 6, 1 / 6, -1 / 3), 6)
    odd = np.array([b for _, b in lab], bool)
    if not odd.any():
        return {"fields": len(w), "odd": 0, "least pair": 0.}
    W = np.round(DEN * w[odd] @ w.T).astype(int)
    u, ix = np.unique(np.round(K, 5) + 0., axis=0, return_inverse=True)
    ix, oi = ix.ravel(), np.flatnonzero(odd)
    best = (0., None)
    for x in np.unique(ix[odd]):
        for y in np.unique(ix):
            s, m = np.flatnonzero(ix[odd] == x), np.flatnonzero(ix == y)
            z = W[np.ix_(s, m)]
            for v in np.unique(z):
                key = tuple(u[x]), tuple(u[y]), int(v)
                if key not in PAIR:
                    p, c = Counter(), mp.mpf(0)
                    for k, a in CUR["c"].raise_(u[y]):
                        p[round(DEN * float(u[x] @ k))] += abs(a)**2
                    for n, a in p.items():
                        c += mp.mpf(a) * one(v / DEN, n / DEN, float(u[x] @ u[y]))[0]
                    PAIR[key] = -float(c)
                if PAIR[key] < best[0] - 1e-9:
                    q = np.argwhere(z == v)
                    q = [(oi[s[a]], m[b]) for a, b in q if oi[s[a]] != m[b]]
                    if q:
                        best = PAIR[key], q[0]
    out = {"fields": len(w), "odd": int(odd.sum()), "least pair": best[0]}
    if best[1]:
        a, b = best[1]
        out |= {"sectors": sorted([f"{lab[a][0]}{lab[a][1]}", f"{lab[b][0]}{lab[b][1]}"]), "w1.w2": round(abs(float(w[a] @ w[b])), 4)}
    return out


if __name__ == "__main__":
    kind, rows = sys.argv[1], json.load(open(sys.argv[2]))["rows"]
    rows = [r for r in rows if any(x == 3 for y in r["families"].values() for x in y)]
    run = study
    if len(sys.argv) == 7:
        rows = [r for r in rows if r["i"] == [int(x) for x in sys.argv[4:7]]]
    elif sys.argv[4] == "pairs":
        run = pairs
    else:
        ok = [s["i"] for s in json.load(open(sys.argv[4]))["rows"] if any(y["content"] for z in s["sols"] for y in z["Y"])]
        rows = [r for r in rows if r.get("i", r.get("V")) in ok]
    out = []
    for n, r in enumerate(rows):
        s = run(kind, r)
        s = s[0] if run is study else s
        s |= {"i": r.get("i", r.get("V")), "group": r["group"]}
        out.append(s)
        if n % (1 if run is study else 50) == 0:
            print(n, json.dumps(s), flush=True)
        json.dump(out, open(sys.argv[3], "w"))
    if run is study:
        print("fall", sum(s["least"] < -TOL for s in out), "of", len(out))
    else:
        print("a pair falls", sum(s["least pair"] < -1 - TOL for s in out), "of", len(out), "with odd scalars", sum(s.get("odd", 0) > 0 for s in out), Counter((*s.get("sectors", []), s.get("w1.w2"), round(s["least pair"], 4)) for s in out).most_common(12))
