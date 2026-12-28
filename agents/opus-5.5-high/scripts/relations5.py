# ruff: noqa: E501, E741, N803, N806
r"""Forces, masses and proton without superpartners when one ratio x sets every mass (task relations-5).

Notation.  A term with charge p under the symmetry of the vev phi (charge -1) costs n = |p| powers of x = |phi| / M_s; in Z_N, n = min(p, N - p).  k, l: integers of R8446; b = (b3, b2, bY) of a pair, kappa = k_Y / k_2, equal levels for colour and weak force.
identity    signed charges, for fermion spectra whose anomalies are those of one axion (or zero):  sum_pairs k p = N_e - N_d,  sum_pairs l p = N_u + N_d - sum (3 q + l_i),  N_f = charge of det Y_f.  No Higgs term: without superpartners the Higgs doublet has no fermion.
            for any kappa: (kappa - 5/3) N_u + (kappa + 1/3) N_d - 2 N_e + sum ((1 + kappa) b3 - b2 - bY) p = 0
one_sign    what the forces ask for if every mass uses the same sign of the vev, so that n = p
window      Lam / K that the forces ask for, with errors
signs       contents with one common mass: signs of p that satisfy the first identity
rows        the Z6-I spectra of e6_z6i_forces.json with their stored orders, one x: forces, then also the nine masses; exact chance
cyclic      Z_N with one x: nine family masses and three forces for contents of at most five pairs
charges     explicit charges for Z_6
partners    the same identity with superpartners
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE  (output data/relations5.json)
"""

import itertools
import json
import sys
from collections import Counter
from fractions import Fraction as Fr
from math import exp, log, pi
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

sys.path.insert(0, str(Path(__file__).resolve().parent))
import no_partners as npa  # noqa: E402
import triangle as tr  # noqa: E402

DATA = Path(__file__).resolve().parents[1] / "data"
B = {t: np.array([float(z) for z in npa.slope(v)]) for t, v in npa.TYPES.items()}
KL = {t: tuple(int(z) for z in v) for t, v in npa.KL.items()}
ROW = {"(2, 0, 1, -2)": "S'"}
XG = np.arange(6, 25, 0.1)                                                     # inverse string coupling
FAMILY = {"Q": (0, 1, 2, 1), "u": (1, 0, 1, -4), "d": (1, 0, 1, 2), "L": (0, 0, 2, -3), "e": (0, 0, 1, 6)}


# ---------------------------------------------------------------- the identities
def identity(charges, pairs, kappa=Fr(5, 3)):
    """(first, second) anomaly combination minus the combination of determinants: zero for any charges, before any anomaly condition is imposed.
    charges {Q: [three], u: .., d: .., L: .., e: .., 'h': Higgs}; pairs [(type, signed charge)]."""
    A = [Fr(0)] * 3
    for t, qs in charges.items():
        if t != "h":
            b = npa.slope(FAMILY[t])
            for q in qs:
                A = [a + z * q for a, z in zip(A, b, strict=True)]             # a pair with charges q_R + q_Rbar = p carries b p
    for t, p in pairs:
        A = [a + z * p for a, z in zip(A, npa.slope(npa.TYPES[t]), strict=True)]
    s, h = {t: sum(v) for t, v in charges.items() if t != "h"}, charges["h"]
    Nu, Nd, Ne = s["Q"] + s["u"] + 3 * h, s["Q"] + s["d"] - 3 * h, s["L"] + s["e"] - 3 * h
    first = (kappa - Fr(5, 3)) * Nu + (kappa + Fr(1, 3)) * Nd - 2 * Ne
    second = Nu + Nd - 3 * s["Q"] - s["L"]
    for t, p in pairs:
        b = npa.slope(npa.TYPES[t])
        first += ((1 + kappa) * b[0] - b[1] - b[2]) * p
        second -= (b[1] - b[0]) * p
    return (1 + kappa) * A[0] - A[1] - A[2] - first, A[0] - A[1] - second


# ---------------------------------------------------------------- measured numbers
_M = None


def measured(big=3.85e17):
    """Logarithms L = -ln y of the nine Yukawa couplings at the scale big: two loops for the top, one for the rest; masses at M_Z in GeV (usual values, no source opened for u, d, e)."""
    global _M
    if _M is None:
        from e6_high_scale import standard
        from scipy.integrate import quad
        sol = standard(172.6, 125.13, 0.118)
        g = lambda t: np.array(sol(t)[:4]) ** 2  # noqa: E731
        lo, hi = log(173.), log(big)
        run = lambda c: exp(quad(lambda t: float(np.dot(c, g(t))), lo, hi)[0] / 16 / pi**2)  # noqa: E731
        up, down, lep = run([-17 / 20, -9 / 4, -8, 3]), run([-1 / 4, -9 / 4, -8, 3]), run([-9 / 4, -9 / 4, 0, 3])
        m = {"c": (0.62, up), "u": (1.3e-3, up), "b": (2.8, down * run([0, 0, 0, -1.5])), "s": (0.054, down), "d": (2.8e-3, down), "tau": (1.746, lep), "mu": (0.1027, lep), "e": (4.87e-4, lep)}
        _M = {"t": -log(sol(hi)[3])} | {k: -log(v * r / 174.1) for k, (v, r) in m.items()}
    return _M


def dets():
    m = measured()
    return m["t"] + m["c"] + m["u"], m["b"] + m["s"] + m["d"], m["tau"] + m["mu"] + m["e"]


# ---------------------------------------------------------------- forces
_R = {}


def rest(loops=2):
    """1/alpha of the Standard Model at M_s minus the levels times the string coupling, by coupling."""
    if loops not in _R:
        _R[loops] = np.array([npa.light(tr.string_mass(x), loops) - npa.LEVEL * x for x in XG])
    return _R[loops]


def missed(total):
    """Least largest error of the three 1/alpha over the string coupling for arrays total[..., 3] = sum over fermion pairs of b ln(M_s / m)."""
    r = rest()
    total = np.asarray(total)
    e = np.abs(r.reshape(len(XG), *(1,) * (total.ndim - 1), 3) - total * 4 / 6 / 2 / pi).max(-1)
    return e.min(0), XG[e.argmin(0)]


def slack_miss(fields, lx, factor, floor=1e3):
    """The same with pairs [(type, n)] of mass M_s x^n c, each c free between 1/factor and factor, no mass above M_s nor below floor (GeV); lx = ln(1/x)."""
    s, best = log(factor), (99., None)
    a = np.array([B[t] * 4 / 6 / 2 / pi for t, _ in fields]).T
    A = np.block([[a, npa.LEVEL[:, None], -np.ones((3, 1))], [-a, -npa.LEVEL[:, None], -np.ones((3, 1))]])
    for x, r in zip(XG[5::10], rest()[5::10], strict=True):                    # the coupling moves by half a unit around each point, M_s being kept
        top = log(tr.string_mass(x) / floor)
        b = [(max(0., n * lx - s), min(top, n * lx + s)) for _, n in fields]
        if any(lo > hi for lo, hi in b):
            continue
        q = linprog(np.r_[np.zeros(len(fields) + 1), 1], A_ub=A, b_ub=np.r_[r, -r], bounds=[*b, (-.5, .5), (0, None)], method="highs")
        if q.fun < best[0]:
            best = float(q.fun), float(x)
    return best


def window(eps=0.4):
    """T1, T2, T2 / T1 by string coupling, loops and value of alpha_3, and the range of the ratio with an error eps in each 1/alpha."""
    out = []
    for loops, x in itertools.product((1, 2), (8, 12, 16, 20)):
        a, b = npa.target(tr.string_mass(x), loops)
        e1, e2 = pi * (2 + 8 / 3) * eps, 2 * pi * 2 * eps
        c = [(b + i * e2) / (a + j * e1) for i in (-1, 1) for j in (-1, 1)]
        out.append({"loops": loops, "1/g": x, "T1": round(float(a), 1), "T2": round(float(b), 1), "T2/T1": round(float(b / a), 3), "with errors": [round(float(min(c)), 2), round(float(max(c)), 2)], "K / n_max at least": round(float(1.5 * a / log(tr.string_mass(x) / 1e3)), 2)})
    return out


def one_sign(kappas=(Fr(5, 3), Fr(3, 2), Fr(4, 3), Fr(5, 4), Fr(11, 9)), x=16):
    """For each kappa: what the sum over extra pairs of beta L must be for the forces and what the identity gives if n = p; beta = (1 + kappa) b3 - b2 - bY.  Also the kappa where both agree."""
    U, D, E = dets()
    r = {n: npa.light(tr.string_mass(x), n) for n in (1, 2)}
    need = lambda k, n=2: float(-(r[n][1] + r[n][2] - (1 + k) * r[n][0]) * 2 * pi * 1.5)  # noqa: E731
    give = lambda k: float(-((k - 5 / 3) * U + (k + 1 / 3) * D - 2 * E))  # noqa: E731
    from scipy.optimize import brentq
    return {"U, D, E": [round(z, 1) for z in (U, D, E)], "kappa: forces, one sign": {str(k): (round(need(float(k)), 1), round(give(float(k)), 1)) for k in kappas},
            "kappa where they agree, one and two loops": [round(brentq(lambda k, n=n: need(k, n) - give(k), 1, 2), 3) for n in (1, 2)],
            "kappa of the Standard Model alone": [round(brentq(lambda k, n=n: need(k, n), 1, 2), 3) for n in (1, 2)]}


# ---------------------------------------------------------------- one common mass
def signs(content, gap=0):
    """Choices of sign for pairs of one common |p| = 1 with |sum k p| <= gap: [(sum k p, sum l p, pairs with minus)]."""
    out = set()
    items = sorted(content.items())
    for c in itertools.product(*(range(n + 1) for _, n in items)):
        s = [sum((n - 2 * m) * KL[t][i] for (t, n), m in zip(items, c, strict=True)) for i in (0, 1)]
        if abs(s[0]) <= gap:
            out.add((*s, " ".join(f"{m}{t}" for (t, _), m in zip(items, c, strict=True) if m)))
    return sorted(out)


def common(most=8, kinds="QudLeTO", ratio=(-0.21, -0.07)):
    """Contents of at most `most` pairs whose integers fit the forces at one common mass, before and after asking for signs with sum k p = 0."""
    out = {}
    for n in range(1, most + 1):
        tried = fit = even = good = 0
        for c in itertools.combinations_with_replacement(kinds, n):
            tried += 1
            K, Lam = (sum(KL[t][i] for t in c) for i in (0, 1))
            if K >= 3.5 and ratio[0] <= Lam / K <= ratio[1]:
                fit += 1
                even += K % 2 == 0
                good += bool(signs(Counter(c)))
        out[n] = {"contents": tried, "forces": fit, "K even": even, "signs exist": good}
    return out


# ---------------------------------------------------------------- the stored spectra
def rows():
    f = json.loads((DATA / "e6_z6i_forces.json").read_text())["spectra"]
    y = {str(m["n"]): m for m in json.loads((DATA / "e6_z6i_yukawa_orders.json").read_text())["models"]}
    out = {}
    for n, r in f.items():
        c = [(ROW.get(t, t), k) for t, o in r["mass orders"].items() for k in o]
        d = [z for q in y[n]["readings"] if q["pass"] for z in q["doublets that pass"]]
        out[n] = {"pairs": c, "doublets": d, "closes": r["missing (fermions only, with scalars)"][0] < 1e-3, "uude": min((q["detail"]["uude"][0] if q["detail"]["uude"][0] != "> 2" else 3) for q in y[n]["readings"] if q["pass"])}
    return out


GRID = np.arange(0.05, 9.25, 0.05)                                             # ln(1/x)


def family(d, lx, factor):
    """Whether the nine masses of a doublet lie within the factor; an order 3 means 3 or more."""
    m, s = measured(), log(factor)
    for side, names in (("up", "tcu"), ("down", "bsd"), ("lepton", ("tau", "mu", "e"))):
        for n, k in zip(sorted(d[side]), names, strict=True):
            if n * lx > m[k] + s or (n < 3 and n * lx < m[k] - s):
                return False
    return True


def ladder(d):
    """Least factor within which one x gives the nine masses of a doublet, and that ln(1/x)."""
    m, best = measured(), (99., 0)
    for lx in GRID:
        e = 0.
        for side, names in (("up", "tcu"), ("down", "bsd"), ("lepton", ("tau", "mu", "e"))):
            for n, k in zip(sorted(d[side]), names, strict=True):
                e = max(e, n * lx - m[k], 0 if n >= 3 else m[k] - n * lx)
        best = min(best, (e, float(lx)))
    return best


def study(rs):
    out = {}
    for n, r in rs.items():
        c = r["pairs"]
        v = sum(B[t] * k for t, k in c)
        K, Lam = (sum(KL[t][i] * k for t, k in c) for i in (0, 1))
        top = max(k for _, k in c)
        e, _ = missed(v * GRID[:, None])
        ok = GRID * top < 33.7
        i = int(np.where(ok, e, 99).argmin())
        res = {"closes with free masses": r["closes"], "K": K, "Lam": Lam, "K / n_max": round(K / top, 2), "Lam / K": round(Lam / K, 2) if K else None, "least miss": round(float(e[i]), 1), "at x": round(exp(-GRID[i]), 4)}
        for f in (3, 10):
            z = [(slack_miss(c, lx, f)[0], lx) for lx in GRID[9::10]]
            m = min(z)
            res[f"factor {f}: least miss"] = round(m[0], 2)
            res[f"factor {f}: ln(1/x) that pass"] = [round(float(lx), 2) for q, lx in z if q <= 0.4]
            res[f"factor {f}: and families"] = [round(float(lx), 2) for q, lx in z if q <= 0.4 and any(family(d, lx, f) for d in r["doublets"])]
        lad = min(ladder(d) for d in r["doublets"])
        res["families alone: least factor, ln(1/x)"] = round(exp(lad[0]), 1), round(lad[1], 2)
        res["forces miss at that x, factors 1 and 3"] = round(float(missed(v * lad[1])[0]), 1), round(slack_miss(c, lad[1], 3)[0], 1)
        res["chance"] = chance(c)
        out[n] = res
        print(n, res, flush=True)
    return out


def chance(c):
    """Probability that K / n_max >= 3.5 and -0.21 <= Lam / K <= -0.07 when each pair takes its order from the histogram of the row: exact, by convolution."""
    h = Counter(k for _, k in c)
    tot = sum(h.values())
    dist = {(0, 0, 0): 1.}
    for t, _ in c:
        new = Counter()
        for (K, L, m), p in dist.items():
            for k, w in h.items():
                new[K + KL[t][0] * k, L + KL[t][1] * k, max(m, k)] += p * w / tot
        dist = new
    return float(f"{sum(p for (K, L, m), p in dist.items() if K >= 3.5 * m and -0.21 * K <= L <= -0.07 * K):.1e}")


# ---------------------------------------------------------------- Z_N
def cyclic(top=18, factor=3., most=4, tol=0.4):
    """For each N: values of ln(1/x) where the nine masses lie within the factor with orders up to N // 2, and the contents of at most `most` pairs whose forces close there (coefficients one, error tol), before and after asking for signs that satisfy the first identity modulo N."""
    m, s = measured(), log(factor)
    names, out = list(m), {}
    for N in range(2, top + 1):
        h, good, tried, hits = N // 2, [], 0, {}
        for lx in GRID[::2]:
            o = [[n for n in range(h + 1) if abs(n * lx - v) <= s] for v in m.values()]
            if all(o):
                good.append((float(lx), o, signed(o, names, N)))
        for c in small(most) if good else ():
            n = np.array(list(orders(c, h)))
            tried += len(n)
            K, Lam = (n @ np.array([KL[t][i] for t in c]) for i in (0, 1))
            some = (K > 0) & (Lam <= 0) & (Lam >= -0.25 * K)
            n, v = n[some], n[some] @ np.array([B[t] for t in c])
            for lx, _, fam in good if len(n) else ():
                e, _ = missed(v * lx)
                for i in np.flatnonzero((e <= tol) & (n.max(1) * lx < 33.7)):
                    ks = {sum(KL[t][0] * p * z for t, p, z in zip(c, n[i].tolist(), q, strict=True)) % N for q in itertools.product((1, -1), repeat=len(c))}
                    key = "".join(c) + " " + "".join(map(str, n[i]))
                    hits[key] = hits.get(key, False) or bool(ks & fam)
        out[N] = {"ln(1/x)": [round(good[0][0], 2), round(good[-1][0], 2)] if good else None, "contents with orders": tried, "closing the forces": len(hits), "and the identity": sum(hits.values()), "smallest": sorted((k for k, v in hits.items() if v), key=lambda k: (len(k), k))[:6]}
        print(N, factor, out[N], flush=True)
    return out


def signed(o, names, N):
    """Values of N_e - N_d modulo N when each of the six orders may have either sign."""
    s = {0}
    for k, w in (("tau", 1), ("mu", 1), ("e", 1), ("b", -1), ("s", -1), ("d", -1)):
        s = {(a + w * z * n) % N for a in s for n in o[names.index(k)] for z in (1, -1)}
    return s


def small(most, kinds="QudLeTO"):
    for n in range(2, most + 1):
        for c in itertools.combinations_with_replacement(kinds, n):
            if "Q" in c and ("O" in c or "T" in c or c.count("Q") > 1):       # R8842: without these the forces never close
                yield c


def orders(c, h):
    """Orders 0..h of the pairs, increasing among equal types."""
    parts = [list(itertools.combinations_with_replacement(range(h + 1), n)) for _, n in sorted(Counter(c).items(), key=lambda z: "QudLeTO".index(z[0]))]
    for p in itertools.product(*parts):
        yield tuple(z for q in p for z in q)


# ---------------------------------------------------------------- with superpartners
def partners():
    """One loop.  Superpartners and mu at m_S, one sign for every mass: the pair of higgsinos counts as one more L pair, so the extra pairs give sum k L = ln(M_s / mu) + E - D (E, D: minus the logarithm of the determinants) and sum l L = U + D - 4 ln(M_s / mu) - S.
    Rows: m_S, x, what the forces ask for (T1, T2), what the identity gives for the first, the gap, and S = sum over families of the logarithm of the QQQL charge (negative: the term is not holomorphic)."""
    U, D, E = dets()
    out = []
    for ms, x in itertools.product((1e3, 3e3, 1e5, 1e9, 1e13), (8,)):
        big = tr.string_mass(x)
        a, b = tr.target(big, ms)
        mu = log(big / ms)
        out.append({"m_S": ms, "1/g": x, "T1": round(float(a), 1), "one sign gives": round(mu + E - D, 1), "gap": round(float(a) - mu - E + D, 1), "T2": round(float(b), 1), "S": round(U + D - 4 * mu - float(b), 1)})
    return out


# ---------------------------------------------------------------- the hypothesis in string spectra
def strings(names):
    """Largest entry of A3, of A3 - A2 and of A2 + A_Y - (8/3) A3 over the charges of the stored spectra without superpartners: left-handed massless fermions."""
    import e6_z6i_rank as rk
    import e6_z6i_states as st
    data = {str(r["n"]): r for r in json.loads((DATA / "e6_z6i_yukawa_orders.json").read_text())["models"]}
    out = {}
    for n in names:
        m = st.Model(data[n])
        q = m.s["q"][np.round(2 * m.s["r"][:, 0]).astype(int) == 1]
        a, b, w, f = rk.frames(m, rk.roots_of(m))[0][0]
        y = f - (4 * a + 2 * b) / 3 - w
        A = [(q * (q @ z)[:, None] ** 2).sum(0) for z in (a, w, y)]
        out[n] = [float(f"{np.abs(v).max():.1e}") for v in (A[0], A[0] - A[1], A[1] + A[2] - 8 / 3 * A[0])]
    return out


def main():
    res = {"note": __doc__, "minus ln of the couplings at M_s": {k: round(v, 2) for k, v in measured().items()}, "window": window(), "one sign": one_sign(), "one common mass": common(), "with superpartners": partners()}
    print(json.dumps({k: v for k, v in res.items() if k != "note"}, indent=1))
    res["signs of the three contents of R8843"] = {k: {g: signs(Counter(c), g) for g in (0, 1)} for k, c in {"3Q d O": "QQQdO", "3Q u O": "QQQuO", "Q 2T 2O": "QTTOO"}.items()}
    print(res["signs of the three contents of R8843"])
    res["A3, A3 - A2, A2 + A_Y - 8/3 A3 in the spectra"] = strings([n for n, r in rows().items() if r["closes"]])
    print(res["A3, A3 - A2, A2 + A_Y - 8/3 A3 in the spectra"])
    res["rows"] = study(rows())
    (DATA / "relations5.json").write_text(json.dumps(res, indent=0))


if __name__ == "__main__":
    main()
