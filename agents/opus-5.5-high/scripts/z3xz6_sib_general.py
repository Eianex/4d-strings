"""D-flat points beyond the root-free sets of z3xz6_sib_deep.py (z3xz6-siblings, test 2, numerical).

For the survivors whose root-free set leaves an extra U(1) (or misses a rank), and for the B10
family: least |D|^2 over complex vevs of ALL the singlets with every hidden generator; at the
minimum, how many components vanish and which algebra is left besides colour, weak and Y: number of
generators and rank of its Killing form (3 and 3: a hidden SU(2); 1 and 0: a U(1)). For B10 also the
exact Farkas certificate of z3xz6_check_flat.py. Ranks and top with all the singlets when all are
nonzero.
Run: PYTHONPATH=CHECK_SCRIPTS python FILE FLAT DEEP OUT
"""

import itertools
import json
import sys

import numpy as np
import z3xz6_check_content as ct
import z3xz6_check_flat as fl
import z3xz6_check_orders as zo
import z3xz6_sib_deep as dp
from scipy.optimize import minimize


def generators(x):
    """Raising operators of all positive hidden roots on the singlets (spin-1 steps sqrt 2)."""
    n, pos = len(x.s), {i: k for k, i in enumerate(x.s)}
    g = []
    for t in zo.lowering(x.f):
        m = np.zeros((n, n))
        for i, j in t.items():
            if i in pos and j in pos:
                m[pos[j], pos[i]] = 1
        for j, i in zip(*np.nonzero(m @ m), strict=True):
            k = int(np.flatnonzero(m[:, i])[0])
            m[k, i] = m[j, k] = np.sqrt(2)
        if m.any():
            g.append(m)
    while True:
        have, add = [a.ravel() for a in g], []
        for a, b in itertools.combinations(g, 2):
            m = a @ b - b @ a
            if np.abs(m).max() > 1e-9 and np.linalg.matrix_rank([*have, m.ravel()]) > len(have):
                have.append(m.ravel())
                add.append(m)
        if not add:
            return np.array(g).reshape(-1, n, n)
        g += add


def point(x, starts=4, sgn=1):
    n = len(x.s)
    basis = np.linalg.svd(ct.embed(x.q), full_matrices=False)[2][:14]
    car, fi = ct.embed(x.q[x.s]) @ basis.T, ct.embed([x.t])[0] @ basis.T
    ge = generators(x)

    def cost(z):
        v = z[:n] + 1j * z[n:]
        d = np.abs(v) ** 2 @ car + sgn * fi
        o = (ge @ v) @ v.conj()
        g = 2 * (car @ d) * v + np.einsum("a,aij,j->i", o.conj(), ge, v)
        g = g + np.einsum("a,aji,j->i", o, ge, v)
        return (d @ d) / 2 + (np.abs(o) ** 2).sum() / 2, np.r_[g.real, g.imag]

    rng, out = np.random.default_rng(6570), []
    for _ in range(starts):
        m = minimize(
            cost,
            2 * rng.normal(size=2 * n),
            jac=True,
            method="L-BFGS-B",
            options={"maxiter": 20000, "maxfun": 40000, "ftol": 1e-18, "gtol": 1e-12},
        )
        v = m.x[:n] + 1j * m.x[n:]
        # adjoint action: represent the algebra on the singlets plus nothing else is not faithful
        # for generators that do not act; those are the Standard Model and Y
        mats = [*(np.diag(c) for c in car.T), *ge, *(a.T for a in ge)]
        t = np.array([a @ v for a in mats]).T
        _, s, vh = np.linalg.svd(t)
        keep = vh[int((s > 1e-4 * s[0]).sum()) :].conj()
        sub = [sum(c * a for c, a in zip(k, mats, strict=True)) for k in keep]
        flat = np.array([a.ravel() for a in sub])
        u, s, _ = np.linalg.svd(flat, full_matrices=False)  # drop what acts as zero
        r = int((s > 1e-6).sum())
        alg = [sum(c * a for c, a in zip(u[:, i].conj(), sub, strict=True)) for i in range(r)]
        kill = 0
        if r:
            b = np.array([a.ravel() for a in alg])
            ad = np.array(
                [
                    [np.linalg.lstsq(b.T, (p @ q - q @ p).ravel(), rcond=None)[0] for q in alg]
                    for p in alg
                ]
            )
            kill = int(np.linalg.matrix_rank(np.einsum("aij,bji->ab", ad, ad), tol=1e-6))
        out.append([float(f"{m.fun:.2g}"), int((np.abs(v) < 1e-3).sum()), r, kill])
    return out


def main(flat, deep, out):
    dp.adapt()
    done = [json.loads(t) for t in open(deep, encoding="utf8")]
    seen = {}
    for line in open(flat, encoding="utf8"):
        r = json.loads(line)
        if r["result"] != "yes":
            continue
        k = (*r["model"], r["kY"], *r["frame"])
        r["index"] = seen.get(k, 0)
        seen[k] = r["index"] + 1
        d = next(
            d for d in done if (*d["model"], d["kY"], *d["frame"], d["index"]) == (*k, r["index"])
        )
        if (
            d["D-flat"] == "yes"
            and d["left (U(1)s, hidden roots, SM roots)"][0] == 1
            and not d["fractional without full rank"]
        ):
            continue
        x = fl.Flat(dp.register(r))
        res = {k: d[k] for k in ("model", "frame", "kY", "index")}
        res["(|D|^2/2, zero components, unbroken hidden generators, Killing rank)"] = p = point(x)
        if d["D-flat"] == "yes" and max(q[0] for q in p) < 1e-12 and not any(q[1] for q in p):
            rk = x.ranks(x.s, 4)
            res["ranks, all singlets"] = {w: {"needed": a, "by k": b} for w, (a, b) in rk.items()}
            res["fractional without full rank"] = [
                w for w in d["fractional"] if max(rk[w][1].values(), default=0) < rk[w][0]
            ]
        if r["model"][0] == "B10":
            res["opposite sign"] = point(x, 2, -1)
            fl.certificate(x.name)
            res["exact certificate"] = "y.Q >= 0 for every hidden invariant, y.Tr q > 0"
        with open(out, "a", encoding="utf8") as f:
            f.write(json.dumps(res) + "\n")
        print(json.dumps(res), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
