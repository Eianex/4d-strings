# ruff: noqa: E501, E741
r"""core-stop: does the pair 289, 297 open a fifth direction at the working point of M56 (28 values), or does something stop it?  (report core-stop.md, R12440 to R12459)

terms : by hand first: the terms of W with 289 or 297 to six fields that are not exactly zero, and those that touch the 28 values
mass  : second derivatives of W at the 28-value point: rank, the 15 free directions, how much of each closed class of core-close they contain, mass of the pure pair
long  : longer terms at the 28 values; W: terms with 289 or 297 to eight fields that fields 186 and 161 do not absorb
push  : count of couplings of the pair for the one-loop sign, all taken equal to g
walk  : the pair is made larger in steps, D = 0 of the whole hidden group and F = 0 to four fields solved again at each size; which values go to zero, masses, forces left
Run: PYTHONPATH=../../../src:. CORE_DATA=<folder with the stored data> CORE_TMP=<scratch> python core_stop.py terms | mass | walk | long 4 6 | long W 0 60 | push
"""
import json
import os
import sys
import warnings
from collections import Counter
from functools import lru_cache
from pathlib import Path

import numpy as np

PAIR = (289, 297)
F1 = np.sqrt(4 * np.pi / 24) / (2 * np.pi)                                 # one more value costs this times sqrt(X), times lambda / (2 pi)


@lru_cache(None)
def start():
    """Case, exact coefficients, parity, the 50 even fields and the stored 28-value solution"""
    from core_charm56 import Exact
    from core_point56 import base
    p = Path(__file__).resolve().parents[1] / "data" / "core_point56.json"
    d = json.loads((p if p.exists() else Path(os.environ["CORE_DATA"]) / p.name).read_text())
    C, *_, o = base()
    q = d["solution of D = F = 0, sizes0"]
    on = sorted(map(int, q["X"]))
    return C, Exact(C.M), o, [int(i) for i in C.free if not o[i]], on, np.array([complex(*q["v"][str(i)]) for i in on]), d["superpotential of the 50 even neutral fields to six fields: every term that is not zero"]


def terms():
    C, W, o, E, on, x, w = start()
    X = dict(zip(on, (abs(x)**2).tolist(), strict=True))
    print("28 values:", {k: round(v, 2) for k, v in X.items()}, "| the pair is already on:", {i: round(X[i], 2) for i in PAIR})
    for t in w:
        if set(t) & set(PAIR):
            off = [i for i in t if i not in X]
            print("  term", t, "fields off", off, "| coefficient / 2 pi", round(abs(W(*t)) / 2 / np.pi, 4) if len(t) < 5 else "?", "| effect:", {0: "energy", 1: f"F equation of {off}", 2: f"mass for {off}"}.get(len(off), "none at this order"))
    print("  the other terms of the F equation of 186:", [t for t in w if 186 in t and not set(t) & set(PAIR)])
    P = C.M.P
    q = {i: round(float(P[i] @ P[289]), 3) for i in E}
    print("charge along the pair, fields that are on:", {i: q[i] for i in on if q[i]}, "| off:", {i: q[i] for i in E if q[i] and i not in on})
    print("the same for the matter with our charges, number of fields by charge:", {n: dict(sorted(Counter(round(float(P[i] @ P[289]), 2) for i in C.a[n]).items())) for n in ("Q+", "u", "d", "e", "L-", "Hu-")})
    T = C.terms(o, on, 7)
    from core_point56 import vanishes
    r = [(n + 1, m, "exactly zero" if vanishes((110, *m), 6) else "not found zero") for n, ms in T.coupled((110,), lo=1, top=7).items() for m in ms if 289 not in m]
    print("terms of W with 110 and without 289, to eight fields, all on:", r)
    for f in (161, 93):
        print("terms with", f, "and without 297, others on:", [(n + 1, m) for n, ms in T.coupled((f,), lo=1, top=6).items() for m in ms if 297 not in m and not vanishes((f, *m), 6)])


def push():
    """one-loop count of core-grow for the pair: gamma / g^2 = number of three-field couplings (each taken equal to g) minus 2 C"""
    C, *_ = start()
    T, out, known = C.terms(np.zeros(len(C.M.P), bool), list(range(len(C.M.P))), 2), {}, {}
    for f in PAIR:
        m = [x for ms in T.coupled((f,), lo=2, top=2).values() for x in ms]
        out[f], known[f] = len(m), sum(any(C.M.K[i] == 0 for i in x) for x in m)
        print(f, "couplings", len(m), "by sectors", dict(Counter(tuple(sorted(int(C.M.K[i]) for i in x)) for x in m)), "| charge squared", round(float(C.M.P[f] @ C.M.P[f]), 3), "| roots that move it", int((np.abs(C.M.g @ C.M.P[f]) > .5).sum()))
    cas = [2 + int((np.round(C.M.g @ C.M.P[f], 5) == -1).sum()) for f in PAIR]          # 2 C of core-grow
    for nm, n in (("all couplings equal to g", list(out.values())), ("only those with a sector 0 field, which are known to be g", [known[f] for f in PAIR])):
        a = [x - y for x, y in zip(n, cas, strict=True)]
        print(nm, "| gamma / g^2:", a, "| mean m^2 / gravitino^2 = 1 - 12 gamma L / 16 pi^2 at 1e8 GeV, 1/alpha 17.5:", round(1 - sum(a) / 2 * 4 * np.pi / 17.5 / .575, 2))


def second(p, E, z):
    """matrix W'' over the fields E at the values z (dict)"""
    from core_charm56 import ETA
    H = np.zeros((len(E), len(E)), complex)
    for i, a in enumerate(E):
        for j, b in enumerate(E[i:], i):
            for ms in p.T.coupled((a, b), lo=1, top=2).values():
                for m in ms:
                    H[i, j] += p.W(a, b, *m) * ETA**(len(m) - 1) * np.prod([z[k] for k in m])
            H[j, i] = H[i, j]
    return H


def free(p, E, z):
    """(W'', basis of its massless directions orthogonal to the hidden group, singular values, number of gauge directions)"""
    H = second(p, E, z)
    _, s, V = np.linalg.svd(H)
    N = V[s < 1e-8 * s[0]].conj()
    N = np.vstack([N, V[len(s):].conj()])
    U = p.C.G.U @ p.C.M.P[E].T * np.array([z.get(a, 0) for a in E])         # directions of the hidden group on the values
    q = np.linalg.svd(U, full_matrices=False)
    q = q[2][q[1] > 1e-6]
    assert np.abs(H @ q.T).max() < 1e-8 * s[0]
    A = N - (N @ q.conj().T) @ q
    r = np.linalg.svd(A, full_matrices=False)
    return H, r[2][r[1] > 1e-6], s, len(q)


def mass():
    from core_charm56 import Point
    C, W, o, E, on, x, _ = start()
    p, z, at = Point(C, W, o, on, E, E), dict(zip(on, x, strict=True)), {a: i for i, a in enumerate(E)}
    H, B, s, g = free(p, E, z)
    print("fields", len(E), "| with mass", int((s > 1e-8 * s[0]).sum()), "| hidden group", g, "| free directions", len(B), "| masses of W'' / largest", np.round(s[s > 1e-8 * s[0]] / s[0], 4).tolist())
    d = np.zeros(len(E), complex)
    for i in PAIR:
        d[at[i]] = 1 / z[i].conjugate()
    d /= np.linalg.norm(d)
    print("pure pair direction: mass / largest", round(float(np.linalg.norm(H @ d) / s[0]), 4), "| part of it inside the free directions", round(float(np.linalg.norm(B.conj() @ d)**2), 4), "| fields it pairs with", {E[i]: round(float(abs(v) / s[0]), 4) for i, v in enumerate(H @ d) if abs(v) > 1e-9})
    e = np.zeros(len(E), complex)
    for i in PAIR:
        e[at[i]] = 1 / z[i]
    y = B @ e
    v = y.conj() @ B / np.linalg.norm(y)
    print("rate of 289 x 297 over the free directions (0 = fixed):", round(float(np.linalg.norm(y)), 4), "| the direction that moves it, weight by field", {E[i]: round(float(abs(q)**2), 3) for i, q in enumerate(v) if abs(q)**2 > .005})
    for n, l in {"25 trios": (2, 3, 4, 25, 26, 27, 28), "sector 2 trios": (120, 121, 122, 123, 247, 248, 249, 196, 197, 246), "pair 293 306": (293, 306), "pair 294 301": (294, 301), "pair 295 302": (295, 302), "pair 289 297": PAIR}.items():
        print("  ", n, {i: ("odd" if o[i] else "not in the list" if i not in at else ("on" if i in z else "off") + f", weight {np.linalg.norm(B[:, at[i]])**2:.3f}") for i in l})


def long(lo="4", hi="6", limit="50"):
    """longer terms at the 28 values: F equations of the even fields that are off with `lo` to `hi` values, and W with the whole pair to eight fields; a term is dropped if some order of its fields cancels every piece"""
    import time

    from core_point56 import vanishes
    C, W, o, E, on, *_ = start()
    T, t0 = C.terms(o, on, 7), time.time()
    if lo == "W":                                                          # eight fields: 110 x 289 is left out (field 186 absorbs it) and so is 75 x 297 (field 161)
        seen = {}
        for f in [None, *[f for f in E if f not in on and f not in (75, 161, 93, 197)]]:
            for a in PAIR:
                for ms in T.coupled((a,) if f is None else (f, a), lo=1, top=8 - (1 if f is None else 2)).values():
                    for m in ms:
                        t = tuple(sorted((a, *m) if f is None else (f, a, *m)))
                        if not (289 in t and 110 in t):
                            seen.setdefault(len(t), set()).add(t)
        print("terms with 289 or 297, one field off at most, not absorbed, by number of fields:", {n: len(v) for n, v in sorted(seen.items())}, flush=True)
        for n, v in sorted(seen.items()):
            for t in sorted(v):
                print("  ", n, t, "off", [i for i in t if i not in on], "time over" if time.time() - t0 > float(limit) else "exactly zero" if vanishes(t, 6) else "not found zero", flush=True)
        return
    for f in E:
        for n, ms in T.coupled((f,), lo=int(lo), top=int(hi)).items():
            r = [m for m in ms if time.time() - t0 > float(limit) or not vanishes((f, *m), 6)]
            if r:
                print("F of", f, "with", n, "values, allowed", len(ms), "not found zero", len(r), "| with 289, 297 or both:", [m for m in r if set(m) & set(PAIR)], "| without:", [m for m in r if not set(m) & set(PAIR)][:6], "| time over" if time.time() - t0 > float(limit) else "", flush=True)


def sizes(q, on, G):
    """sigma = ln(size / size at the start) if the common part v of the pair is a circle: canonical field 2 v = M_P sigma, |field|^2 = X g^2 M_P^2 / 16 pi^2"""
    return 2 * np.sqrt(4 * np.pi / 19 * min(q[on.index(i)] for i in PAIR)) / (4 * np.pi)


def walk(steps="1 1.5 2 3 4 6 8 12 20 40 100 300", keep="1"):
    """S = sqrt(X289 X297) is asked for; the other values move as little as possible (weights lowered to zero), first solution from the one before"""
    from core_charm56 import Point
    from scipy.optimize import least_squares
    C, W, o, E, on, x, _ = start()
    p, k, i, j = Point(C, W, o, on, E, E), len(on), *(on.index(f) for f in PAIR)
    v, S0 = np.r_[x.real, x.imag], float(abs(x[i] * x[j]))
    other = [n for n in range(k) if n not in (i, j)]
    for m in map(float, steps.split()):
        L = np.log(np.maximum(v[:k]**2 + v[k:]**2, 1e-12))

        def res(u, w, L=L, m=m):
            q = np.log(np.maximum(u[:k]**2 + u[k:]**2, 1e-30))
            return np.r_[p.res(u), (q[i] + q[j]) / 2 - np.log(m * S0), w * (q - L)[other]]
        u = v.copy()
        for n in (i, j):
            u[[n, n + k]] *= np.sqrt(m * S0 / float(np.sqrt((v[i]**2 + v[i + k]**2) * (v[j]**2 + v[j + k]**2))))
        for w in (.1, .01, 1e-3, 0):
            u = least_squares(res, u, args=(w,), x_scale=np.r_[np.ones(k), np.ones(k)] if w else 1., max_nfev=400, xtol=1e-15, ftol=1e-15, gtol=1e-15).x
        q, z = u[:k]**2 + u[k:]**2, np.zeros(len(C.M.P), complex)
        z[on] = u[:k] + 1j * u[k:]
        bad = float(np.abs(res(u, 0)).max())
        D = max(np.abs(C.G.U @ (C.M.P.T @ abs(z)**2) + C.G.U @ C.G.anom / 12).max(), max(abs(z.conj() @ g @ z) for g in C.G.E.values()))
        d = dict(zip(on, u[:k] + 1j * u[k:], strict=True))
        _, B, s, g = free(p, E, d)
        print(f"S x {m:g}: error {bad:.0e}, D {D:.0e} | X289 {q[i]:.2f}, X297 {q[j]:.2f}, X110 {q[on.index(110)]:.4f} | others: least {on[min(other, key=lambda n: q[n])]} {min(q[other]):.4f}, largest {max(q[other]):.2f} | factor of one value of the pair {.29 * np.sqrt(max(q[i], q[j])):.2f} | sigma {sizes(q, on, C):.2f}, size x {np.exp(sizes(q, on, C)):.2f} | hidden group broken {g}, forces left {int(C.G.left(z)[0])}, free directions {len(B)}", flush=True)
        if bad > 1e-9:
            print("   no solution found from here")
            break
        v = u
    print("   last point:", {f: round(float(a), 3) for f, a in zip(on, q, strict=True)})


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    globals()[sys.argv[1]](*sys.argv[2:])
