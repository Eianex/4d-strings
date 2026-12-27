# ruff: noqa: E501, E741
r"""Mixed anomalies of the half turns (task w-minus): one axion cancels them if the phase of the instanton of every level 1 group is the same.
Phase (in turns) = sum 2T q + t (h - sum T), t = 1/2, q in {0, 1/2}.  Quiet plane alone (no action on the charges): untwisted (0, 0, 1/2), twisted triple (1/2, 1/2, 0), oscillator of the quiet plane adds 1/2.
Three planes with the reflection r: only the groups that r leaves alone, r-fixed fields 1/2 (untwisted) and (1/2, 1/2, 0) at the origin; every swapped pair gives 0 + 1/2.
Run: python FILE"""

import json
from collections import Counter
from pathlib import Path

import numpy as np
import origin3_quarks as qk
import wminus_charges as C
import wminus_class as K
import wminus_flags as W
import wminus_free as Fr
import wminus_hyper as H
import wminus_types as T

DATA = Path(__file__).parent.parent / "data"


def factors(w):
    r = qk.fam.e8_roots()
    r = r[(np.rint(r @ w.T).astype(int) % 3 == 0).all(1)]
    M = np.rint(r @ r.T) != 0
    out, seen = [], set()
    for i in range(len(r)):
        if i not in seen:
            comp, fr = {i}, [i]
            while fr:
                for y in np.flatnonzero(M[fr.pop()]).tolist():
                    if y not in comp:
                        comp.add(y)
                        fr.append(y)
            seen |= comp
            out.append(r[sorted(comp)])
    return out


def quiet(w):
    """Phase of each factor, half turn of the quiet plane."""
    p, m, tw, _ = C.raw(w)
    out = []
    for g in factors(w):
        rk = np.linalg.matrix_rank(g)
        h = len(g) / rk                                                    # simply laced: dual Coxeter number = roots / rank
        t2 = np.rint(p @ g[0]).astype(int) ** 2 / 2                        # contribution of a weight to 2T: 2T(fundamental) = 1
        tot = q = 0.0
        for x, mm, s in zip(t2, m, tw, strict=True):
            if not x:
                continue
            copies, half = (3, 1) if s == 0 else (3, 2) if s == 1 else (9, 5)       # oscillator: planes 1, 2 give (1/2, 1/2, 0), plane 3 gives (0, 0, 1/2)
            tot += x * copies
            q += x * half / 2
            del mm
        out.append(round(float(q + 0.5 * (h - tot / 2)) % 1, 6) % 1)
    return out


def turned(vab_r, m2, w, kind):
    """Phases for the half turn of three planes (A) or of plane 1 (B) with the Weyl element r; factors left alone root by root.  None if r is not of order 2."""
    R = np.block([[H.weyl_first(vab_r), np.zeros((8, 8))], [np.zeros((8, 8)), m2]])
    if np.abs(R @ R - np.eye(16)).max() > 1e-9:
        return None
    p, _, tw, f = C.raw(w)
    fixed = np.abs(p @ R - p).max(1) < 1e-9
    fl = K.flips(R) if np.abs(R - np.eye(16)).max() > 1e-9 else np.zeros((0, 16))
    lift = np.rint(3 * (p @ fl.T)).sum(1).astype(int) % 2 if len(fl) else np.zeros(len(p), int)
    copies = np.array([3, 3, 9])[tw]
    still = fixed & (f[:, 0] == 0) & ((kind == "B") | (f[:, 1] == 0))
    half = np.array([3, 2, 3] if kind == "A" else [1, 3, 6])[tw]                  # copies of class 1/2
    half = np.where(still, half, copies * (1 + lift) / 2)                          # a swapped pair: c, c + 1/2 with 2c = lift / 2
    out = []
    for g in factors(w):
        if np.abs(g @ R - g).max() < 1e-9:
            t2 = np.rint(p @ g[0]).astype(int) ** 2 / 2
            h = len(g) / np.linalg.matrix_rank(g)
            out.append(round(float((t2 * half).sum() / 2 + 0.5 * (h - (t2 * copies).sum() / 2)) % 1, 6) % 1)
    return out


def sample(o, kind, step=7):
    sec, tab = {t: m for v in C.second(o, kind).values() for t, m in v}, Counter()
    for i, (_, r, t, _, w) in enumerate(Fr.models(o, kind)):
        if i % step == 0:
            a = turned(r, sec[t], w, kind)
            if a and len(a) > 1:
                tab["equal" if len(set(a)) == 1 else "different"] += 1
    return dict(tab)


if __name__ == "__main__":
    tab = Counter()
    for e in json.load((DATA / "wminus_types.json").open()):
        w = np.concatenate(T.w_of((e["v,a,b"], e["second"])), 1)
        a = quiet(w)
        tab["equal" if len(set(a)) == 1 else f"different {a}"] += 1
    print("quiet plane, 38 models:", dict(tab))
    o = W.orbits()
    print("three planes, one model in 7:", sample(o, "A"), "| plane 1, one in 7:", sample(o, "B"))
