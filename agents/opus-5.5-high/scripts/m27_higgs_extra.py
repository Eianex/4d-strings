# ruff: noqa: E501, E741, E701, E702, B023
"""Small pieces of m27-higgs.   python FILE minimum ENERGY.pkl   free minimum over the 2 x 2 matrix at fixed size (2 min)
python FILE tachyon   charges of the first tree tachyons   |   python FILE su5 even.json c_even.json   content of the eight SU(5) strings (json files of nosusy-sixth)."""
import json
import sys
from collections import Counter

import numpy as np
from m27_higgs_energy import PI, frame, load_energy, model, ray
from nosusy_sixth_census import load
from origin22_half import factors
from scipy.optimize import minimize
from turn_theorem_spectrum import L8, TOL, reduce4, right_fermions


def level(M, E):
    """Bosons with E_L = E_R = E, momentum only: (power, left weight, right momentum)."""
    out = []; P6 = M.p; top = 2 + 2*E
    for a in range(6):
        for b in range(2):
            for r in right_fermions(reduce4(a*M.S0 + b*M.F), True, 1 + 2*E):
                for c, cl in enumerate(P6.classes):
                    for k in P6.near(cl + a*M.x, 1 + 2*E):
                        if abs((k@k + r@r)/2 - .5 - E) > 1e-5:
                            continue
                        pv, pu = -(k@M.x) - r@M.S0, -(r@M.F); A, B = (L8.near(a*M.v[i] + b*M.u[i], top) for i in (0, 1)); C = P6.near(P6.classes[c] + a*M.v[2] + b*M.u[2], top)
                        na, nb, nc = ((t*t).sum(1) for t in (A, B, C)); i, j = np.nonzero(na[:, None] + nb <= top + TOL)
                        if not (len(i) and len(C)):
                            continue
                        m, n = np.nonzero(np.abs((na[i] + nb[j])[:, None] + nc - top) < 1e-5); P = np.c_[A[i[m]], B[j[m]], C[n]]
                        y, t = P@M.V - (a*M.VV + b*M.VU)/2 + pv, P@M.U - (a*M.VU + b*M.UU)/2 + pu; ok = (np.abs(y - np.round(y)) < 1e-5) & (np.abs(t - np.round(t)) < 1e-5)
                        out += [(a, q, np.r_[k, r]) for q in P[ok]]
    return out


def tachyon():
    M, f = model(); _, _, i, j, ad, _ = frame(); r1, r2 = f["w"][i], f["w"][j]; st = level(M, 1/6)
    for name, z in (("rank one", 1), ("neutral", 0)):
        N = Counter()
        for _, p, K in st:
            if abs(((np.delete(K, 8)@ad.v.T)**2).sum() - 1) < 1e-3 and abs(round(p@r1)) == 1 and abs(round(p@r2)) == z:
                l = [(s, tuple(np.round(t@p).astype(int).tolist())) for s, t in f["fac"]]
                N["colour" if np.abs(f["c"]@p).max() > 1e-6 else "-", abs(round(float(f["q"]@p), 3)), " ".join(s + str(x) for s, x in l if min(x) >= 0 and max(x) > 0 and len(x) > 3)] += 1
        print(name, *N.items(), sep="\n   ")


def minimum(path):
    E = load_energy(path); rng = np.random.default_rng(1)
    for R in (.1, .2, .25):
        for _ in range(3):
            r = minimize(lambda v: E.dv((v/np.linalg.norm(v)*R).reshape(2, 2))*1e3, rng.normal(size=4), method="Nelder-Mead", options={"xatol": 1e-2, "fatol": 1e-5, "maxiter": 110})
            print(R, "V", round(r.fun/1e3, 7), "singular values", np.linalg.svd((r.x/np.linalg.norm(r.x)).reshape(2, 2))[1].round(3), "rank one, 45 and 30 degrees", round(E.dv(ray(R, PI/4, PI/6)), 7), flush=True)


def su5(even, census):
    rows = {tuple(x["i"]): x for x in json.load(open(even))["rows"]}
    for x in json.load(open(census))["rows"]:
        if x.get("su5"):
            r = rows[tuple(x["i"])]; fer, R, sca, _ = load("six", r); print(x["i"], r["group"])
            for s, c in factors(R):
                if s == "A4":
                    F, S = (Counter("".join(map(str, l)) for l in (np.round(c@p).astype(int) for p in ps) if min(l) >= 0) for ps in ([z[-1] for z in fer], [z[2] for z in sca]))
                    print("   fermions", dict(F), "scalars", dict(S))


if __name__ == "__main__":
    {"minimum": minimum, "tachyon": tachyon, "su5": su5}[sys.argv[1]](*sys.argv[2:])
