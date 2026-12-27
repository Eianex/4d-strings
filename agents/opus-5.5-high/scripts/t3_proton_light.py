# ruff: noqa: E501, E741
"""Couplings of the light families of T3 vacua with the exact cubic W (t3_proton_cubic.py: moduli and signs) at the actual vevs (task t3-proton).

For S1, S2, S3, S4 and S1b (S1 without the fields 250 and 255, both forced to be small in S1 by F107 = F129 = 0): the point is solved again with the exact cubic signs at several sizes; then
1. masses: every bilinear with one vev, exact; light = what they leave massless; K pairs = opposite charges with no vev, mass put by hand (K, random phase), the rest is the family.
2. couplings QuH, QdL, udd, LLe, ueD of the families (order: exact cubic, first corrections are one vev higher and are not in this file).
3. exchange of extra d: sum udd . conj(QdL) / mass^2 (dimension 6) and sum udd . 1/M . ueD (dimension 5).
Terms of degree 4 and more keep a fixed number of modulus one, as in t3_point_exact.py.  Run: python FILE OUT.json [NAME ...]
"""

import json
import sys
from collections import Counter
from pathlib import Path

import k_masses as km
import numpy as np
from t2_vacuum import Model
from t3_point_exact import Base, Equations, Stab
from t3_proton_cubic import Cubic, physical
from t3_proton_points import load
from t3_proton_s1 import Low
from t3_small_list import in_k
from t3_small_solve import Solver

SIZES = (1, 0.5, 0.25, 0.12)
KMASS = 1e-4  # K mass in units of g times the string scale used for the vevs; only ratios to it are quoted


U1, U3 = (0, 1, 0, -4), (-1, 0, 0, -4)
D2, D3 = (1, -1, 0, 2), (-1, 0, 0, 2)
Q, E, LU, LD = (1, 0, 1, 1), (0, 0, 0, 6), (0, 0, 1, -3), (0, 0, -1, -3)
HD, DB = (0, 0, -1, 3), (1, 0, 0, -2)
OPS = {"QuH": (Q, U3, HD), "QdL": (Q, D3, LD), "udd": (U1, D2, D3), "LLe": (LU, LD, E), "ueD": (U3, E, DB)}
norm = lambda x: float(np.linalg.norm(x))  # noqa: E731  (all sizes: root of the sum of squares over families and partners, independent of their basis)


def kernel(a, tol=1e-8):
    """Columns x with x.T a = 0."""
    u, s, _ = np.linalg.svd(a)
    return u[:, int((s > tol).sum()) :].conj()


class Rules:
    """Number of fields of the first W term with two given fields (0: none, exact rules), and whether K allows their mass, for one set S."""

    def __init__(self, m, S):
        self.lo, self.rs = Low(m, S), None
        p = self.lo.ph
        self.rs = [p.ra, p.rb, p.rw]
        self.memo = {}

    def cls(self, i):
        m = self.lo.m
        return self.lo.vac.cl(km.project(m.v[i], m.lab[i], *self.rs))

    def __call__(self, i, j):
        """Heads i, j of a matter multiplet and of its possible partner."""
        if (i, j) not in self.memo:
            c = self.lo.vac.add(self.cls(i), self.cls(j))
            self.memo[i, j] = max(self.lo.co.deg(i, j), 0), not any(c)
        return self.memo[i, j]


def project(c, sign, z, rules, first):
    """Every state is a definite component (colour, isospin), with its own exact signs, so no convention enters.  first: which wins, "W" (masses with several vevs) or "K"."""
    sub, fam, w = {}, {}, {}
    for a in (U1, U3, D2, D3, Q, E, LU, LD, HD, DB):
        w0, k = c.mass(sign, z, a)
        if not w0.shape[1]:
            sub[a] = fam[a] = np.eye(len(w0))
            continue
        r = np.array([[rules(c.head[i], c.head[j]) if a not in (HD, DB) else rules(c.head[j], c.head[i]) for j in c.states(tuple(-x for x in a))] for i in c.states(a)])
        gen = np.random.default_rng(int(np.abs(np.array(a)).sum()) + 7)
        ph = np.exp(2j * np.pi * (gen.random(k.shape) if a not in (HD, DB) else gen.random(k.shape[::-1]).T))
        hi = np.where((r[..., 0] > 3) & (np.abs(w0) < 1e-12), 0.1 ** np.maximum(r[..., 0] - 2.0, 0), 0) * ph
        kk = KMASS * np.where(k > 0, 1, 0.1 * (r[..., 1] > 0)) * ph.conj()
        w[a] = (w0, hi, kk)
        x, y = kernel(w0), kernel(w0.T)
        sub[a] = x
        for n in (hi, kk) if first == "W" or a in (LU, LD, HD) else (kk, hi):
            if n is kk and a == HD:
                continue  # the pair of Higgs doublets: H stays, its partner is taken out of the L
            if x.shape[1] and y.shape[1]:
                q = x.T @ n @ y
                x, y = x @ kernel(q, 1e-13), y @ kernel(q.T, 1e-13)
        fam[a] = x
    t = {op: c.tensor(sign, *x) for op, x in OPS.items()}
    full = {a: np.eye(len(x)) for a, x in sub.items()}

    def cut(op, **other):
        x = t[op]
        for ax, a in enumerate(OPS[op]):
            x = np.moveaxis(np.tensordot(x, other.get(f"b{ax}", fam[a]), (ax, 0)), -1, ax)
        return x

    n = {"u": U3, "d": D3, "Q": Q, "e": E, "L": LD, "H": HD, "D": DB}
    r = {"massless after one vev": {k: int(sub[a].shape[1]) for k, a in n.items()}, "after all masses": {k: int(fam[a].shape[1]) for k, a in n.items()}, "couplings of the families": {op: norm(cut(op)) for op in t}}
    a, b, e = cut("udd", b2=full[D3]), cut("QdL", b1=full[D3]), cut("ueD", b2=full[DB])
    r["bottom: Q d with any massless L or Hd"] = norm(cut("QdL", b2=sub[LD]))
    r["top singular values"] = [float(x) for x in np.linalg.svd(cut("QuH")[:, :, 0], compute_uv=False)] if fam[HD].shape[1] == 1 else None
    r["one extra partner, families outside"] = {"udd": norm(a), "QdL": norm(b), "ueD": norm(e)}
    w0, k = w[D3][0], w[D3][1] + w[D3][2]
    u, s, vh = np.linalg.svd(w0 + k)
    m = int((s > 1e-13).sum())
    r["d masses"], r["d masses with one vev"] = s[:m].round(5).tolist(), np.linalg.svd(w0, compute_uv=False).round(5).tolist()
    x6 = np.einsum("udx,xh,h,yh,qyl->udql", a, u[:, :m].conj(), s[:m] ** -2, u[:, :m], b.conj(), optimize=True)
    x5 = np.einsum("udx,xh,h,hy,vey->udve", a, u[:, :m].conj(), 1 / s[:m], vh[:m].conj(), e, optimize=True)
    r["dimension 6 by extra d, times K^2"], r["dimension 5 by extra d, times K"] = norm(x6) * KMASS**2, norm(x5) * KMASS
    ds = c.states(D3)
    r["d of the families"] = {str(ds[i]): round(norm(fam[D3][i]), 4) for i in range(len(ds)) if norm(fam[D3][i]) > 1e-6}
    r["u3, e, Q, L of the families"] = [{str(c.states(a)[i]): round(norm(fam[a][i]), 3) for i in range(len(fam[a])) if norm(fam[a][i]) > 1e-6} for a in (U3, E, LD)]
    return r


if __name__ == "__main__":
    m = Model(km.DATA / "t3_vacuum_table.json.gz")
    c = Cubic(m)
    sign = c.signs()
    vac, path = json.loads((km.DATA / "t3_small_vacua.json").read_text()), Path(sys.argv[1])
    out = json.loads(path.read_text()) if path.exists() else {}
    base, stab, sol = Base(m), Stab(m), Solver(m)
    n0 = len(base.t.I)
    for name in sys.argv[2:] or ("S1", "S1b", "S2", "S3", "S4"):
        P = {int(i): complex(float(a), float(b)) for i, (a, b) in vac[name[:2]]["point"].items()}
        S = [i for i in sorted(vac[name[:2]].get("S", P)) if name != "S1b" or i not in (250, 255)]  # fields at zero in the vacuum stay as variables: they give masses to conditions
        z, rng = np.array([P.get(i, 0) for i in S]), np.random.default_rng(0)
        del base.t.I[n0:]
        if name == "S1b":
            e = load(m, base, sol, S)
        else:
            for mono, cf in vac[name]["extra"]:
                base.t.add([tuple(u) for u in mono], np.array(cf))
            e = Equations(base, S, m.generates_w(S)[1])
        print("==", name, len(S), "fields, K", in_k(m, S), "W on S", m.generates_w(S)[0], "cubic invariants set", physical(e, sign), flush=True)
        rules = Rules(m, [i for i in S if name == "S1b" or i in P])
        keep, n1 = {}, np.vdot(z, z).real
        for tr in range(8 if name[:2] == "S1" else 3):
            y = z * np.exp((0.3 if tr else 0) * (rng.normal(size=len(z)) + 3j * rng.normal(size=len(z))))
            for v in SIZES:
                y = y * v * (n1 / np.vdot(y, y).real) ** 0.5
                y, res = e.solve(y, n1 * v * v, len(S) / n1 / v**2, 300)
                q, a = e.state(y)[0], np.abs(y)
                on = [i for i, x in zip(S, a, strict=True) if x > 1e-6 * a.max()]
                if res > 1e-11:
                    print("  ", tr, v, f"residual {res:.0e}", flush=True)
                    break
                r = {"size": v, "residual": res, "fields on": len(on), "need": q["need"], "rank": q["rank"], "unseen": q["unseen"], "smallest": q["smallest"], "in K": bool(in_k(m, on)[0]), "group left": stab(on, y[a > 1e-6 * a.max()])["left"], "median vev": float(np.median(a))}
                for first in "WK":
                    r[f"{first} first"] = project(c, sign, dict(zip(S, y, strict=True)), rules, first)
                r["z"] = [[float(x.real), float(x.imag)] for x in y]
                keep.setdefault(tr, []).append(r)
                print("  ", tr, {k: x for k, x in r.items() if k not in ("z", "W first", "K first")}, flush=True)
                for first in "WK":
                    print("     ", first, {k: x for k, x in r[f"{first} first"].items() if v == 1 or k not in ("massless after one vev", "after all masses", "one extra partner, families outside")}, flush=True)
        out[name] = {"S": S, "starts": len(keep), "supports": dict(Counter(str(x[0]["fields on"]) for x in keep.values())), "points": keep.get(0) or next(iter(keep.values()), [])}
        path.write_text(json.dumps(out, indent=1))
