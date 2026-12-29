# ruff: noqa: E501, E741
r"""How many flat directions the terms of six fields can lift at most: selection rule only  (task relations-15, step 2)

Allowed six-field terms: three planes and three points of one class, total charge zero, tensor S(U) p(T) - p(U) S(T) (R9544).  (Six points, or two classes, with no plane: n0 = n1 = n2 = 0 mod 3, so TTT T'T'T' and T^6 are allowed too; tensor not known,
counted here as eps-free products S and p of each class.)  Every set of charges gets its own free number (fixed seed), which can only overcount: the hidden group is not imposed.
Lifted at most = rank of the second derivatives of these terms between flat directions, at the stored points.
Run: python relations15_six.py SCAN2.json VAC.json OUT.json
"""
import itertools
import json
import pathlib
import sys

import numpy as np
from relations15_flat import Gauge
from relations15_strings import Neutral, key
from relations15_vacuum import W


def triples(N, s):
    """{total charge: [(a, b, c)]} for the fields of one sector."""
    out = {}
    for t in itertools.combinations_with_replacement(np.flatnonzero(N.sec == s).tolist(), 3):
        out.setdefault(key(N.p[list(t)].sum(0)), []).append(t)
    return out


PERM = list(itertools.permutations(range(3)))


def sp(v, t):
    """Values of the polarised S and p with derivatives: arrays over the triples."""
    f = [v[t[:, i]] for i in range(3)]
    S = (f[0] * f[1] * f[2]).sum(1)
    p = sum(f[a][:, 0] * f[b][:, 1] * f[c][:, 2] for a, b, c in PERM) / 6
    return S, p


def six(N, v, cap=200000):
    """(function v -> value of the six-field terms, number of sets of charges)."""
    tr = {s: triples(N, s) for s in (-1, 0, 1, 2)}
    rng, terms = np.random.default_rng(0), []
    for a, b in itertools.combinations_with_replacement((-1, 0, 1, 2), 2):
        if a == b == -1:
            continue
        for q, x in tr[a].items():
            y = tr[b].get(key(-np.array(q)))
            if not y or a == b and q > key(-np.array(q)):
                continue
            for t in x:
                for u in y:
                    terms.append((*t, *u))
    T = np.array(terms, int).reshape(-1, 6)
    if len(T) > cap:
        T = T[rng.choice(len(T), cap, replace=False)]
    return T, rng.normal(size=(len(T), 2)), len(terms)


def hessian(T, c, v, B):
    """B^T (second derivatives) B by central differences of the value along the flat directions (polynomial: exact up to rounding for the step used)."""
    def grad(v):
        out = np.zeros(v.shape, complex)
        S, p = zip(sp(v, T[:, :3]), sp(v, T[:, 3:]), strict=True)
        for h in (0, 1):                                               # derivative with respect to one half
            t = T[:, 3 * h:3 * h + 3]
            wS, wp = c[:, 0] * p[1 - h], c[:, 1] * S[1 - h]
            f = [v[t[:, i]] for i in range(3)]
            for i in range(3):
                a, b = [j for j in range(3) if j != i]
                np.add.at(out, t[:, i], wS[:, None] * f[a] * f[b])
                P = np.stack([f[a][:, (k + 1) % 3] * f[b][:, (k + 2) % 3] + f[a][:, (k + 2) % 3] * f[b][:, (k + 1) % 3] for k in range(3)], 1) / 6
                np.add.at(out, t[:, i], wp[:, None] * P)
        return out
    h = 1e-4
    H = np.array([((grad(v + h * b.reshape(v.shape)) - grad(v - h * b.reshape(v.shape))) / 2 / h).ravel() @ B.T for b in B])
    return H


if __name__ == "__main__":
    scan, out = json.loads(open(sys.argv[1]).read()), []
    for l in json.loads(open(sys.argv[2]).read()):
        N = Neutral(l["case"], scan[l["case"]][l["kind"]]["x"], l["w"], l["case"].endswith("c") and l["kind"] == 36)
        g = Gauge(N)
        w = W(N, g)
        v = np.load(f"{pathlib.Path(sys.argv[2]).parent}/v_{l['case'].replace(' ', '_').replace('^', '')}_{l['kind']}_{l['confining']}.npy")
        _, s, Vh = np.linalg.svd(w.H(v))
        B = Vh[s <= max(1e-7 * s[0], 1e-12)].conj()
        T, c, n = six(N, v)
        if len(T):
            H = hessian(T, c, v, B)
            s = np.linalg.svd(H, compute_uv=False)
            r = int((s > 1e-7 * s[0]).sum()) if s[0] > 1e-14 else 0
        else:
            r = 0
        b = g.broken(v)
        p = {"case": l["case"], "kind": l["kind"], "kY": l["kY"], "confining": l["confining"], "terms allowed": n, "used": len(T), "null directions": len(B), "broken": b, "flat": len(B) - b, "rank of the six-field terms on them": r, "flat left at least": max(0, len(B) - b - r)}
        out.append(p)
        print(p, flush=True)
    json.dump(out, open(sys.argv[3], "w"))
