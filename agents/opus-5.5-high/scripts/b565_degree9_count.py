# ruff: noqa: E501
"""Equations against directions for a support of B565D9970A05, degree by degree, with W in hidden-invariant combinations (task b565-degree9, step 1).

A support S is the set of even neutral fields with a vev. For every degree k:
  on         monomials of W of degree <= k with all fields in S (non-zero coefficient after the hidden projection)
  inv        independent hidden-invariant combinations of them (rank of the invariants of a2cubed_alist_walk.invariant restricted to the monomials that are on)
  off eq     fields outside S whose equation dW/dphi = 0 has a term (monomials with exactly one field outside S)
  single     equations with ONE monomial, all its other factors on: no zero with this support whatever the coefficients (sure obstruction)
  one inv    equations whose terms all lie in one invariant block (they can cancel only inside that block)
  scalings   |S| - rank(X): independent rescalings of the fields of S that leave every monomial fixed; the gauge U(1) give rank(Q[S]) of them, the rest are accidental
  weight     is there y with x.y = 1 for all monomials that are on (exact, integers)? Then W is homogeneous on S: F = 0 forces W = 0 and the zeros are a cone
  excess     (equations with a term) - |S|: conditions minus directions for the continuation at first order, before the identities of the hidden roots that leave S
Exact: ranks of integer matrices by elimination modulo two primes that must agree. The numerical part (`point`) gives, at a stored vacuum, the complex rank of dF/dphi, the flat directions and the size of
the degree k+1 terms that fall outside the image.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE count TABLE.pkl VACUA.json OUT.json [KMAX]
"""

import json
import sys
from collections import Counter

import b565_top_rule_true as tz
import b565_top_rule_walk as tw
import numpy as np


def rank(a):
    """Rank of an integer matrix: Gaussian elimination modulo two primes (the rank over the rationals unless a prime divides a minor; both must agree)."""
    out = []
    for p in (2147483629, 2147483587):
        m = np.unique(np.asarray(a, dtype=np.int64) % p, axis=0)
        r = 0
        for c in range(m.shape[1]):
            k = np.flatnonzero(m[r:, c])
            if not len(k):
                continue
            m[[r, r + k[0]]] = m[[r + k[0], r]]
            m[r] = m[r] * pow(int(m[r, c]), -1, p) % p
            z = np.flatnonzero(m[:, c])
            z = z[z != r]
            m[z] = (m[z] - m[z, c][:, None] * m[r][None] % p) % p
            r += 1
            if r == m.shape[0]:
                break
        out.append(r)
    assert out[0] == out[1]
    return out[0]


def multiplets(m):
    lab = list(range(m.n))
    for o in m.op:
        for a, b in zip(*np.nonzero(np.abs(np.asarray(o)) > 1e-9), strict=True):
            la, lb = lab[a], lab[b]
            if la != lb:
                lab = [la if z == lb else z for z in lab]
    return lab


def blocks(m):
    """[(exponents, coefficients-space rows)] of every invariant block, all degrees: exponents (t, n), invariants (r, t)."""
    out = []
    for x, bl, _ in m.part:
        for k, s in bl:
            out.append((x[k], np.asarray(s)))
    return out


def count(m, on, kmax, lab=None):
    n, x, rows = m.n, np.asarray(m.x), []
    deg, out = x.sum(1), x[:, ~on].sum(1)
    bl = blocks(m)
    key = {}
    for b, (e, _) in enumerate(bl):
        for r in e:
            key[tuple(r.tolist())] = b
    blk = np.array([key[tuple(r.tolist())] for r in x])
    binv = []
    for e, s in bl:
        z = e[:, ~on].sum(1) == 0
        if z.any():
            binv.append((int(e[0].sum()), int(np.linalg.matrix_rank(s[:, z], 1e-9))))
    q = rank(np.round(m.charges[on]).astype(np.int64)) if hasattr(m, "charges") else None
    for k in range(3, kmax + 1):
        a, b = (deg <= k) & (out == 0), (deg <= k) & (out == 1)
        if not a.any():
            continue
        xa = x[a][:, on]
        inv = sum(z for g, z in binv if g <= k)
        eq_on = (x[a] > 0).sum(0)[on]
        which = np.argmax(x[b][:, ~on], 1) if b.any() else np.zeros(0, int)
        eq_off = np.bincount(which, minlength=int((~on).sum()))
        single = int((eq_on == 1).sum()) + int((eq_off == 1).sum())
        one = 0
        for i in np.flatnonzero(on):
            if len(set(blk[a & (x[:, i] > 0)].tolist())) == 1:
                one += 1
        offs = np.flatnonzero(~on)
        for j, i in enumerate(offs):
            if eq_off[j] and len(set(blk[b][which == j].tolist())) == 1:
                one += 1
        r0 = rank(xa)
        r1 = rank(np.c_[xa, np.ones(len(xa), np.int64)])
        row = {"degree": k, "on": int(a.sum()), "inv": inv, "new on": int((a & (deg == k)).sum()), "trivial on eq": int((eq_on == 0).sum()), "off eq": int((eq_off > 0).sum()), "single": single,
               "single fields": [int(i) for i in np.flatnonzero(on)[eq_on == 1]] + [int(offs[j]) for j in np.flatnonzero(eq_off == 1)], "one inv": one, "rank X": r0, "scalings": int(on.sum()) - r0, "gauge": q,
               "weight": r1 == r0, "excess": int((eq_off > 0).sum()) - int((eq_on == 0).sum())}
        rows.append(row)
    return rows


def point(m, v, k):
    """Complex rank of the holomorphic Jacobian of the F equations with a term (fields on and off) at v, with respect to the fields that are on."""
    x, c = np.asarray(m.x), np.asarray(m.c)
    on = v != 0
    out = x[:, ~on].sum(1)
    ok = (x.sum(1) <= k) & (out <= 1)
    x, c, out = x[ok], c[ok], out[ok]
    u = np.where(on, v, 1)
    t = c * np.exp(x @ np.log(u.astype(complex)))
    n = m.n
    f, jac, norm = np.zeros(n, complex), np.zeros((n, n), complex), np.zeros(n)
    for i in range(n):
        s = (x[:, i] > 0) & ((out == 0) if on[i] else ((out == 1) & (x[:, i] == 1)))
        if not s.any():
            continue
        g = t[s] * x[s, i] / u[i]
        f[i], norm[i] = g.sum(), np.abs(g).sum()
        e = x[s].astype(float)
        e[:, i] -= 1
        jac[i] = (g[:, None] * e).sum(0) / u
    has = norm > 0
    j = jac[np.ix_(has, on)] / norm[has][:, None] * np.abs(v[on])[None]      # relative equations, logarithmic variables
    s = np.linalg.svd(j, compute_uv=False)
    r = int((s > 1e-9 * s[0]).sum())
    return {"equations": int(has.sum()), "on": int(on.sum()), "off equations": int((has & ~on).sum()), "rank": r, "holomorphic flat directions": int(on.sum()) - r, "cokernel": int(has.sum()) - r,
            "largest relative residual": float(np.abs(f[has] / norm[has]).max()), "gap": [float(s[r - 1] / s[0]), float(s[r] / s[0]) if r < len(s) else 0.0]}


def setup(path, k, seed, high=None):
    """Potential of degree k: the draw `seed` up to degree 8 and, if `high`, another draw above."""
    d, m, p = tw.setup(path, k)
    m.draw(np.random.default_rng(seed))
    if high is not None:
        old = {tuple(a): b for a, b in zip(m.x.tolist(), m.c, strict=True) if sum(a) <= 8}
        m.draw(np.random.default_rng(high))
        m.c = np.array([old.get(tuple(a), b) for a, b in zip(m.x.tolist(), m.c, strict=True)])
        m.seen = m.xold = None
    m.charges = d["charges"]
    return d, m, p


def main(path, file, out, kmax=10):
    kmax = int(kmax)
    q, res = json.loads(open(file, encoding="utf8").read()), {}
    for name, r in q.items():
        d, m, p = setup(path, kmax, r["seed"])
        v = np.array([complex(*z) for z in r["certified"]["v"]])
        on, lab = v != 0, multiplets(m)
        mult = Counter(lab)
        print(name, "on", int(on.sum()), "of", m.n, "multiplets with several fields", {k: z for k, z in Counter(mult.values()).items()}, "fully on", sum(all(on[i] for i in range(m.n) if lab[i] == a) for a, z in mult.items() if z > 1),
              "partly on", sum(0 < sum(on[i] for i in range(m.n) if lab[i] == a) < z for a, z in mult.items() if z > 1), flush=True)
        rows = count(m, on, kmax)
        for row in rows:
            print("  ", row, flush=True)
        allon = count(m, np.ones(m.n, bool), kmax)
        for row in allon:
            print("   all fields", {k: row[k] for k in ("degree", "on", "inv", "single", "rank X", "scalings", "gauge", "weight")}, flush=True)
        pts = {}
        for k in range(6, min(kmax, 9) + 1):
            tz.newton(m, v, k, 0)
            pts[k] = point(m, v, k)
            print("   point at degree", k, pts[k], flush=True)
        res[name] = {"on": np.flatnonzero(on).tolist(), "fields": [str(z) for z in d["keys"]], "multiplet of each field": lab, "support": rows, "all fields": allon, "point": pts}
    with open(out, "w", encoding="utf8") as h:
        h.write(json.dumps(res, indent=1) + "\n")


if __name__ == "__main__":
    {"count": main}[sys.argv[1]](*sys.argv[2:])
