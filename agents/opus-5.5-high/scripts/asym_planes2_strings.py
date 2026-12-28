# ruff: noqa: E501, E731, E741
r"""Origins and exact leading tensors of every mass in the parity vacua of the 276 strings  (task asym-planes-2, part 4)

Right selection rule for U^m T^n:  n_0 = n_1 = n_2 = m (mod 3), n_g = number of points of class g.  So the couplings have 3 fields (UUU, TTT of one class), 4 (U T T T of three classes), none with 5, then 6, 7 ...
Every coupling with 3 or 4 fields has ONE tensor (asym_planes2_tensors.py).  The quartic coefficient never vanishes: with products a, b, c of the charge of U with the three points (a + b + c = -2, each in -5/3, -2/3, 1/3, 4/3)
it is proportional to G(1+a) G(1+b) G(1+c), that is 1 : -1/2 : 1 for (-2/3, -2/3, -2/3), (1/3, -2/3, -5/3), (4/3, -5/3, -5/3).
For each vacuum (D = 0, matter parity) the mass matrices with one or two vevs are written with these tensors and generic directions of the vevs; the rank then no longer trusts the charges alone.
Run: python FILE SCAN.json OUT.json [case kind kY]   (without them: the vacua stored in asym_planes.json)
"""
import itertools
import json
import pathlib
import sys
from collections import Counter

import numpy as np
from asym_planes2_tensors import EPS, C
from asym_planes_all import second
from asym_planes_confined import confining
from asym_planes_flat import flat
from asym_planes_lattice import NIEMEIER, code, states
from asym_planes_scan import basis, colour
from asym_planes_turn import species

DATA = pathlib.Path(__file__).parents[1] / "data" / "asym_planes.json"
MIRROR = (("u", "~u"), ("d", "~d"), ("e", "~e"), ("L or H_d", "H_u"))


def functional(name, i2, dim):
    """A vector a of L* that is not in L: 3 a.p mod 3 is the class of p in L*/L."""
    o = sum(9 if t == "E6" else int(t[1:]) + (t[0] == "A") for t in NIEMEIER[name][0][:i2])
    v = np.zeros(dim)                                                  # a root of N with one leg in the A2, projected away from it
    v[o + 2], v[o + 3] = 1, -1
    v[o:o + 3] = v[o:o + 3].mean()
    assert code(name)
    return v


class String:
    def __init__(self, case, x, w):
        name = case.split()[0]
        i2 = second(case)
        x = [np.array(v) for v in x]
        r, k, T = states(name, i2, x)
        w = np.array(w)
        c, w2 = colour(name)
        P = np.vstack([r[k == 1], T])
        B = basis(np.vstack([P, c, w2[None]]))
        D = np.linalg.pinv(B)
        S = np.vstack([c, w2])
        off = np.eye(S.shape[1]) - np.linalg.pinv(S) @ S
        a, V = functional(name, i2, P.shape[1]), np.concatenate(x) / 3
        g = 3 * (T - V) @ a
        assert np.abs(g - np.round(g)).max() < 1e-6
        g = [-1] * int((k == 1).sum()) + (np.round(g).astype(int) % 3).tolist()
        self.st = {}
        for s, p, u in zip(species(P, c, w2, w), P, g, strict=True):
            if s:
                self.st.setdefault(s, []).append((np.round(-p @ D).astype(int), -p @ off, u, -p))
        self.A = -3 * (r[k == 1].sum(0) + T.sum(0))
        q = np.vstack([r, T]) @ w
        H = np.zeros((0, len(w)))
        self.confine = ""
        if np.abs(q - np.round(q)).max() > 1e-3:
            good, f = confining((r, k, T), c, w2, w)
            if good:
                H = np.vstack([f[i][1] for i in good[0]])
                self.confine = "+".join(f[i][0] for i in good[0])
            else:
                self.confine = "none"
        self.N = [t for t in self.st["N"] if not len(H) or np.abs(H @ t[1]).max() < 1e-6]


def rule(cl):
    """Does the right selection rule allow the fields of these classes (-1 = plane)?"""
    m, n = sum(c < 0 for c in cl), Counter(c for c in cl if c >= 0)
    return all((n[g] - m) % 3 == 0 for g in range(3))


def tensor(cl):
    """The exact tensor of 3 or 4 fields in the order given, or None."""
    if not rule(cl):
        return None
    if len(cl) == 3:
        return EPS if len(set(cl)) == 1 else None
    if len(cl) == 4:
        i = cl.index(-1)
        o = [i, *[cl.index(g) for g in range(3)]]
        return np.moveaxis(C, range(4), o)
    return None


def terms(on, r, n):
    """Sets of n vevs (indices, with repetition) whose charges cancel r."""
    q = np.array([v[1] for v in on])
    if n == 1:
        return [(int(i),) for i in np.flatnonzero(np.abs(q + r).max(1) < 1e-6)]
    s = {}
    for i, v in enumerate(q):
        s.setdefault(tuple(np.round(v, 4) + 0.), []).append(i)
    return [(i, j) for i in range(len(q)) for j in s.get(tuple(np.round(-r - q[i], 4) + 0.), []) if j >= i]


def matrix(st, on, vev, a, b, top=2, scale=1., extra=None):
    """Mass matrix of the kinds a x b (three copies each) with up to `top` vevs; returns it with the list of terms."""
    X, Y = st[a], st[b]
    M, T = np.zeros((3 * len(X), 3 * len(Y)), complex), {}
    for i, x in enumerate(X):
        for j, y in enumerate(Y):
            r = x[1] + y[1] + (0 if extra is None else extra[1])
            for n in range(1, top + 1):
                for t in terms(on, r, n):
                    cl = [x[2], y[2], *([] if extra is None else [extra[2]]), *[on[k][2] for k in t]]
                    F = tensor(cl)
                    assert (F is not None) == (len(cl) in (3, 4)), ("charges and the right rule disagree", cl)
                    if F is None:
                        continue
                    T.setdefault((i, j), []).append(t)
                    co = float(np.cos(17.3 * i + 5.1 * j + 2.9 * sum(t) + n)) + 1.5 if extra is None else 1.
                    for k in reversed(t):
                        F = F @ vev[k]
                    if extra is None:
                        M[3 * i:3 * i + 3, 3 * j:3 * j + 3] += scale**n * co * F
    return M, T


def vacuum(s, chi, N=2):
    on = [v for v in s.N if v[0] @ chi % N == 0]
    if not on:
        return None
    q = np.array([v[1] for v in on])
    yes, sup = flat(q, s.A) if np.abs(s.A).max() > 1e-6 else (True, range(len(q)))
    if not yes:
        return None
    on = [on[i] for i in sup]
    rng = np.random.default_rng(1)
    return on, rng.normal(size=(len(on), 3)) + 1j * rng.normal(size=(len(on), 3))


NAME = {-1: "U", 0: "T0", 1: "T1", 2: "T2"}


def study(s, chi, N, h, l):
    """Ranks by charges and with exact tensors, separated by the class of the parity."""
    v = vacuum(s, np.array(chi), N)
    if v is None:
        return None
    on, vev = v
    out = {"on": len(on), "rank": int(np.linalg.matrix_rank(np.array([x[1] for x in on]), tol=1e-6)), "kinds": {a: [NAME[x[2]] + f":{x[0] @ chi % N}" for x in t] for a, t in s.st.items() if a != "N"}}
    want = {"u": 3, "d": 3, "e": 3, "L or H_d": 4}
    for a, b in MIRROR:
        if a in s.st and b in s.st:
            res = []
            for top in (1, 2):
                M, T = matrix(s.st, on, vev, a, b, top)
                res.append(int(np.linalg.matrix_rank(M, tol=1e-7)))
            na, nb = 3 * len(s.st[a]), 3 * len(s.st[b])
            out[a] = {"numbers": [na, nb], "rank with 1 vev, with 1 or 2": res, "light pairs beyond the families": [nb - r for r in res], "terms": {f"{i},{j}": [[NAME[on[k][2]] for k in t] for t in v] for (i, j), v in T.items()}}
    del want
    for nm, a, hh in (("up", "u", "H_u"), ("down", "d", "L or H_d")):
        o = Counter()
        for x, y in itertools.product(s.st[a], s.st.get(hh, [])):
            if (x[0] + y[0]) @ chi % N:
                continue
            r = s.st["Q"][0][1] + x[1] + y[1]
            if np.abs(r).max() < 1e-6:
                o["0 vevs " + NAME[x[2]] + NAME[y[2]]] += 1
            o["1 vev " + NAME[x[2]] + NAME[y[2]]] += len(terms(on, r, 1))
        out[nm] = {k: v for k, v in o.items() if v}
    return out


if __name__ == "__main__":
    scan = json.loads(open(sys.argv[1]).read())
    pats = {"Z2 (h, l) = (1, 0)": (2, 1, 0), "Z3 (1, 1)": (3, 1, 1), "Z3 (1, 2)": (3, 1, 2), "Z3 (1, 0)": (3, 1, 0), "Z4 (1, 2)": (4, 1, 2), "Z4 (1, 3)": (4, 1, 3), "Z4 (2, 1)": (4, 2, 1)}
    res = []
    for p in json.loads(open(sys.argv[3]).read()) if len(sys.argv) > 3 else json.loads(DATA.read_text())["matter parities"]:
        s = String(p["case"], scan[p["case"]][p["kind"]]["x"], p["w"])
        for a, v in p["patterns"].items():
            best = v.get("best") if isinstance(v, dict) else None
            chi = best[2] if best else v.get("delta")
            if chi is None or best and best[0]:
                continue
            key = next(k for k in pats if a.startswith(k))
            o = study(s, chi, *pats[key])
            if o:
                res.append({"case": p["case"], "kind": p["kind"], "kY": p["kY"], "w": p["w"], "confining": s.confine, "pattern": key, "delta": chi, **o})
                print(p["case"], p["kind"], p["kY"], key, s.confine, {k: o[k]["light pairs beyond the families"] if "light pairs beyond the families" in o[k] else o[k] for k in o if k not in ("on", "rank", "kinds")}, flush=True)
    with open(sys.argv[2], "w") as fh:
        json.dump(res, fh)
