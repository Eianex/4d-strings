# ruff: noqa: E501, E741, E701, E702
r"""Exactly flat pairs (w; K), (-w; K) of scalars with the same right state: do they always end in a tree tachyon?  (task nosusy-flipped, step 3)

With the pair on, size x, a state of charge p.w and right momentum R along the pair changes as  E_R -> E_R + ((R ch x - L sh x)^2 - R^2) / 2,  L = p.w / sqrt 2,  M^2 = 4 E_R M_s^2.
So an odd state becomes tachyonic at some x only if R^2 > 2 E_R and L > sqrt(R^2 - 2 E_R)...; here every odd boson with M^2 <= 8/3 M_s^2 is tried.
tachyon: pairs of a string by the charges of the lightest odd states, first x for three right angles.   energy: exact one-loop energy (method of m27_higgs_energy) and its curvature against the two-point mass.
Run: python FILE EVEN.json tachyon | energy      (M27 comes from data/nosusy_sixth.json)
"""
import json
import sys
from collections import Counter

import numpy as np
from m27_higgs_energy import DATA, I14, PI, Ad, Energy2, Loc, Plane2, full, ray, threshold
from nosusy_sixth_quartic import fields
from nosusy_sixth_right import Current
from nosusy_sixth_torus import Torus
from turn_theorem_sixh import Six
from turn_theorem_spectrum import L8, TOL, reduce4, right_fermions

TOP = 2 / 3                                                                # largest E_R


def odd_states(M):
    """[(power, oscillators, left weights, K, E)] of the odd bosons with E_L = E_R = E <= TOP."""
    out, cache = [], {}
    for a in range(M.order):
        for r in right_fermions(reduce4(a * M.S0 + M.F), True, 1 + 2 * TOP):
            for c, cl in enumerate(M.p.classes):
                for k in M.p.near(cl + a * M.x, 1 + 2 * TOP):
                    E = (k @ k + r @ r) / 2 - .5; pv, pu = -(k @ M.x) - r @ M.S0, -(r @ M.F)
                    if E > TOP + TOL: continue
                    for N in range(2):
                        top = 2 + 2 * E - 2 * N; key = a, c, round(top, 5)
                        if top < -TOL: break
                        if key not in cache:
                            A, B = (L8.near(a * M.v[i] + M.u[i], top) for i in (0, 1)); C = M.p.near(cl + a * M.v[2] + M.u[2], top); na, nb, nc = ((t * t).sum(1) for t in (A, B, C)); i, j = np.nonzero(na[:, None] + nb <= top + TOL); P = np.zeros((0, 24))
                            if len(i) and len(C): m, n = np.nonzero(np.abs((na[i] + nb[j])[:, None] + nc - top) < 1e-5); P = np.c_[A[i[m]], B[j[m]], C[n]]
                            cache[key] = P, P @ M.V - (a * M.VV + M.VU) / 2, P @ M.U - (a * M.VU + M.UU) / 2
                        P, qv, qu = cache[key]; y, t = qv + pv, qu + pu; ok = (np.abs(y - np.round(y)) < 1e-5) & (np.abs(t - np.round(t)) < 1e-5)
                        if ok.any(): out.append((a, N, P[ok], np.r_[k, r[1:]], E))
    return out


def plane(M, K, cur):
    """(two simple roots of the right plane of the pair, defect of [A, A*] = 0, roots of the right algebra)."""
    L = Loc(cur, [K]); A = L.raised(cur, K); ad = Ad(L, list(A)); a, s = ad.vec(A), ad.vec(L.star(A))
    return np.array([ad.S[0], ad.S[int(np.flatnonzero(ad.IP[0] == -1)[0])]]), float(np.abs(ad.mat(a) @ s).max()), ad.N


def first(st, w, al, psi):
    """(x, M^2 at the origin, power, p.w) of the first odd state that becomes a tachyon, or None."""
    e = al[0] / 2**.5; f = al[1] - (al[1] @ e) * e; n = np.cos(psi) * e + np.sin(psi) * f / np.linalg.norm(f); best = None
    for a, _, P, K, E in st:
        R = abs(K @ n)
        if R * R < 2 * E + 1e-9: continue
        for q in np.unique(np.round(np.abs(P @ w), 4)):                    # states and antiparticles: both signs are present
            x = np.linspace(0, 3, 6001); h = np.flatnonzero(R * np.cosh(x) - q / 2**.5 * np.sinh(x) < np.sqrt(R * R - 2 * E))
            if len(h) and (best is None or x[h[0]] < best[0]): best = round(float(x[h[0]]), 4), round(4 * E, 4), a, float(q)
    return best


def oriented(r):
    w, K, lab = fields("six", r); g = np.sign(np.round(K[:, 9:].sum(1), 4))[:, None]
    return w * g, np.delete(K * g, 8, 1), np.array([a for a, _ in lab])


def strings(even):
    r = {tuple(x["i"]): x for x in json.load(open(even))["rows"]}
    return {"M27": next(x for x in DATA["shifts"] if x["i"] == I14), **{n: r[i] for n, i in (("A", (5, 157, 9, 1)), ("B", (8, 162, 29, 1)), ("C", (75, 157, 23, 0)), ("D", (75, 180, 76, 1)), ("E", (162, 243, 66, 0)))}}


def pairs(r):
    """One pair of each kind: [(i, j, same right state)]."""
    w, K, a = oriented(r); out = []
    for i in range(len(w)):
        for j in np.flatnonzero(np.abs(w + w[i]).max(1) < 1e-5):
            if j > i: out.append((i, int(j), bool(np.abs(K[i] - K[j]).max() < 1e-5)))
    return w, K, a, out


def tachyons(name, r):
    M = Six([np.array(x) for x in r["v"]], [np.array(x) for x in r["u"]]); w, K, a, pp = pairs(r); print(name, "pairs with opposite weights:", Counter((int(a[i]), int(a[j]), "same right state" if s else "different") for i, j, s in pp), flush=True)
    if not pp: return []
    st, cur, seen, out = odd_states(M), Current(M.x, M.S0[1:], M.order), Counter(), {}
    for i, _, s in pp:
        if not s: continue
        ch = tuple(sorted(Counter(np.round(np.abs(np.concatenate([z[2] for z in st if z[4] < .2]) @ w[i]), 2).tolist()).items())); seen[ch] += 1
        if ch not in out: al, com, n = plane(M, K[i], cur); out[ch] = com, n, [first(st, w[i], np.array([x for x in al]), np.radians(t)) for t in (0, 15, 30)]
    for ch, z in out.items(): print("  ", seen[ch], "pairs | lightest odd states by |p.w|", dict(ch), "| [A, A*]", f"{z[0]:.0e}", "right roots", z[1], "| first tachyon (x, M^2, power, p.w) at 0, 15, 30 degrees", z[2], flush=True)
    return out


def energy(name, r, power, ref, pick):
    """Exact energy of the pair number `pick`(list of charges) along r1; r2 = another weight with the same right state."""
    M = Six([np.array(x) for x in r["v"]], [np.array(x) for x in r["u"]]); w, K, a, pp = pairs(r); same = sorted({q for i, j, s in pp if s and a[i] == power for q in (i, j)}); i = next(q for q in same if pick(w[q])); j = next(q for q in same if abs(w[i] @ w[q]) < 1e-6 and np.abs(K[i] - K[q]).max() < 1e-5)
    al = plane(M, K[i], Current(M.x, M.S0[1:], M.order))[0]; E = Energy2(Plane2(w[[i, j]], np.array([full(x) for x in al]), M), Torus(M)); A, B = (E.dv(ray(x)) / np.sinh(x)**2 * 48 * PI**2 for x in (.01, .02))
    out = {"string": name, "integer defect": float(E.err[:144, :144].max()), "m2 from the curvature": float((4 * A - B) / 3), "two-point m2": ref, "rays": {}}; print(out, flush=True)
    for psi in (0, 30):
        t = threshold(E, 0, np.radians(psi)); out["rays"][psi] = {"tachyon": t, "energy": [(x, float(E.dv(ray(x, 0, np.radians(psi))))) for x in (.1, .2, .3, .4, .5, .6, .8, 1., 1.2) if t is None or x < t]}; print(psi, out["rays"][psi], flush=True)
    return out


if __name__ == "__main__":
    R = strings(sys.argv[1])
    if sys.argv[2] == "tachyon":
        for n, r in R.items(): tachyons(n, r)
    else:
        from m27_higgs_energy import model
        f = model()[1]; S = f["w"][(f["a"] == 3) & (np.abs(f["m2"] - 101.73) < .1)]
        energy("B", R["B"], 3, -8.022, lambda p: True); energy("M27, singlets", R["M27"], 3, 101.727, lambda p: np.abs(S - p).max(1).min() < 1e-5)
