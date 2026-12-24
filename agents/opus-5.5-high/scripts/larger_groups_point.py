"""D = 0 with every generator, and what is left unbroken (local-larger-groups, test 2, numerical).

`Algebra`: matrices of the whole gauge group on all the matter fields: E_a of the simple roots (string
coefficients), the other roots by commutators, H = charges. Checked: [E_r, E_-r] = coroot.q for
every root r, on every field.
For each model: either the exact root-free set of larger_groups_deep.py, or the least |D|^2 over
complex vevs of all the singlets (D of the Cartan with the Fayet-Iliopoulos term, and of all the
roots neutral under the Standard Model). At that point: |D|^2 of ALL the roots, dimension of the
stabiliser in the whole algebra, and its part with Standard Model charge (12 generators are the
Standard Model itself).
Run: PYTHONPATH=CHECK_SCRIPTS python FILE TABLE FLAT DEEP OUT [ROW ...]
"""

import json
import sys
import time

import larger_groups_deep as ld
import numpy as np
import z3xz6_check_content as ct
import z3xz6_check_flat as fl
import z3xz6_check_orders as zo
import z3xz6_sib_deep as dp
from scipy.optimize import minimize
from scipy.sparse import csr_matrix


class Algebra:
    def __init__(self, x):
        f, n = x.f, len(x.f.f)
        self.q = ct.embed(x.q)
        self.v = ct.embed(x.v)
        ups = zo.lowering(f)
        e = []
        for a, t in enumerate(ups):
            i = np.array(list(t), int)
            j = np.array([t[k] for k in i], int)
            c = np.array([ld.step(f, a, int(k)) for k in i])
            e.append(csr_matrix((c, (j, i)), shape=(n, n)))
        sr = []
        for _, _, s in ct.factors(self.v):
            sr += list(ct.simple_roots(s))
        self.e = {self.key(a): (a, m) for a, m in zip(sr, e, strict=True)}
        roots = {self.key(r) for r in self.v}
        todo = list(self.e.values())
        while todo:
            a, m = todo.pop()
            for b, s in zip(sr, e, strict=True):
                k = self.key(a + b)
                if k in roots and k not in self.e:
                    c = s @ m - m @ s
                    # norm: [E, E^T] = coroot.q fixes the scale
                    r, h = a + b, c @ c.T - c.T @ c
                    t = 2 * self.q @ r / (r @ r)
                    d = h.diagonal()
                    if np.abs(t).max() > 1e-9:
                        c = c * np.sqrt((t @ t) / (t @ d))
                    self.e[k] = r, c
                    todo.append(self.e[k])
        assert 2 * len(self.e) == len(roots), (len(self.e), len(roots))
        self.defect = 0.0
        for r, m in self.e.values():
            h = (m @ m.T - m.T @ m).toarray()
            t = 2 * self.q @ r / (r @ r)
            self.defect = max(self.defect, np.abs(h - np.diag(t)).max())
        for r, m in list(self.e.values()):
            self.e[self.key(-r)] = -r, m.T.tocsr()

    @staticmethod
    def key(r):
        return tuple(np.round(r * 1e3 + 0.37).astype(int).tolist())


def minimum(x, al, idx, starts=6, sgn=1, seed=6600):
    """Least |D|^2 / 2 over vevs of idx: [(value, vev)]."""
    n, fr = len(idx), ct.frame(x.name)
    basis = np.linalg.svd(al.q, full_matrices=False)[2][:14]
    car, fi = al.q[idx] @ basis.T, ct.embed([x.t])[0] @ basis.T
    fi = fi * 1.0
    ge = []
    for r, m in al.e.values():
        if np.abs(ct.labels(r[None], fr)).max() == 0:
            s = m[idx][:, idx].toarray()
            if s.any() and tuple(r) > tuple(-r):
                ge.append(s * np.sqrt((r @ r) / 2))
    ge = np.array(ge).reshape(-1, n, n)

    def cost(z):
        v = z[:n] + 1j * z[n:]
        d = np.abs(v) ** 2 @ car + sgn * fi
        o = (ge @ v) @ v.conj()
        g = 2 * (car @ d) * v + np.einsum("a,aij,j->i", o.conj(), ge, v)
        g = g + np.einsum("a,aji,j->i", o, ge, v)
        return (d @ d) / 2 + (np.abs(o) ** 2).sum() / 2, np.r_[g.real, g.imag]

    rng, out = np.random.default_rng(seed), []
    for _ in range(starts):
        m = minimize(cost, 2 * rng.normal(size=2 * n), jac=True, method="L-BFGS-B",
                     options={"maxiter": 30000, "maxfun": 60000, "ftol": 1e-20, "gtol": 1e-12})  # fmt: skip
        out.append((float(m.fun), m.x[:n] + 1j * m.x[n:]))
    return sorted(out, key=lambda t: t[0])


def stabiliser(x, al, idx, vev):
    """At this vev: D of all the generators, stabiliser dimension, roots part with SM charge."""
    n = len(x.q)
    v = np.zeros(n, complex)
    v[idx] = vev
    basis = np.linalg.svd(al.q, full_matrices=False)[2][:14]
    d = [np.abs(v) ** 2 @ al.q @ basis.T + ct.embed([x.t])[0] @ basis.T]
    d.append(np.array([v.conj() @ (m @ v) for _, m in al.e.values()]))
    fr, cls = ct.frame(x.name), {}
    for r, m in al.e.values():
        cls.setdefault(tuple(ct.labels(r[None], fr)[0].tolist()), []).append(m @ v)
    zero = (0, 0, 0, 0)
    cls.setdefault(zero, []).extend(al.q @ b * v for b in basis)
    left = {}
    for k, rows in cls.items():  # classes of SM charge do not mix
        s = np.linalg.svd(np.array(rows), compute_uv=False)
        tol = 1e-5 * np.abs(v).max()
        if len(rows) - int((s > tol).sum()):
            left[k] = len(rows) - int((s > tol).sum())
    neutral = left.pop(zero, 0)
    return {
        "largest |D| Cartan, roots": [float(f"{np.abs(a).max():.1e}") for a in d],
        "stabiliser dimension": neutral + sum(left.values()),
        "of it with SM charge (8 = gluons and W)": sum(left.values()),
        "neutral (4 = SM Cartan)": neutral,
    }


def main(table, flat, deep, out, *only):
    ld.adapt()
    done = {}
    for p in deep.split(","):
        for t in open(p, encoding="utf8"):
            r = json.loads(t)
            done[r["row"], *r["model"][1:]] = r
    for r in ld.todo(table, flat, only):
        d, t0 = done[r["row"], *r["model"][1:]], time.time()
        res = {k: r[k] for k in ("row", "model", "kY")}
        try:
            x = fl.Flat(dp.register(r))
            al = Algebra(x)
            res["largest defect of [E, E^T] = coroot"] = float(f"{al.defect:.1e}")
            if d.get("D-flat") == "yes":
                y = np.sqrt([float(ld.dp.sf.Fr(a)) for a in d["|v|^2"]])
                ph = np.exp(2j * np.pi * np.random.default_rng(1).random(len(y)))
                res["root-free set"] = stabiliser(x, al, d["set"], y * ph)
            bad = d.get("D-flat") != "yes" or any(
                max(v["by k"].values(), default=0) < v["needed"] for v in d["ranks"].values()
            )
            if bad:
                m = minimum(x, al, x.s)
                res["least |D|^2/2"] = [float(f"{a:.2g}") for a, _ in m]
                res["zero components"] = [int((np.abs(v) < 1e-3).sum()) for _, v in m]
                res["at the least"] = stabiliser(x, al, x.s, m[0][1])
                if m[0][0] < 1e-12:
                    keep = [i for i, a in zip(x.s, m[0][1], strict=True) if abs(a) > 1e-3]
                    c = {k: d[k] for k in ("charge unit", "eaten", "fractional")}
                    o = -1 if ct.total(ct.table(x.name, x.f.ch, -0.5)).get(
                        (1, 0, 1, r["charge unit"] // 6), 0) >= 3 + ct.total(
                        ct.table(x.name, x.f.ch, -0.5)).get(
                        (0, 1, 1, -r["charge unit"] // 6), 0) else 1  # fmt: skip
                    ld.ranks(c, x, keep, 4, o)
                    res["general point"] = c
                else:
                    res["opposite sign"] = [
                        float(f"{a:.2g}") for a, _ in minimum(x, al, x.s, 3, -1)
                    ]
        except (AssertionError, RuntimeError, ValueError) as e:
            res["error"] = repr(e)[:300]
        with open(out, "a", encoding="utf8") as f:
            f.write(json.dumps(res) + "\n")
        print(json.dumps(res), round(time.time() - t0), "s", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
