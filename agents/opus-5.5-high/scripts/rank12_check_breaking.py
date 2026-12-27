"""Independent check of the rank12-order2 readings: embedding, breaking, extras, cubic up term.

Spectrum: rank12_check_spectrum.py. Exact integers for charges: Q_i = 6 p.b_i, b_i a basis of I.
  embedding  Y = F - (2 a + b)/3 - w/2; it must annihilate each half separately; levels; net
             content; F in I (integer coordinates) with F.h integer: every p of a sector k is in
             I* + k h, massive or not, so F.p is an integer at every mass level.
  breaking   singlets of the Standard Model; sum v^+ T_A v + (Fayet-Iliopoulos) = 0 for all
             generators; unbroken dimension; rank of the derivative of D on the singlets.
  extras     before the breaking, and without the multiplets eaten by the broken generators.
  top        weight triples Q, u^c, H_u with zero sum of the 18 charges, sectors adding up to 0
             mod 6 and zero sum of the internal H-momentum (two fermions, one boson). For three
             untwisted fields also zero sum of the full left momentum (rank 22) for some choice in
             the theta orbits: then the coupling is not only allowed, it is there.
From det192_check_breaking.py: decompose, net, show, the names. Signs as there: left-handed fields
of charge q, V_D = (g^2/2) (sum q |v|^2 + kappa Tr q)^2, kappa > 0. F = 0 is not looked at.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE [READING ...]      (under 120 MB)
"""

import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
import rank12_check_spectrum as rs
from det192_check_breaking import FAMILY, NAMES, decompose, net, show
from det192_check_spectrum import short
from scipy.optimize import least_squares, minimize
from scipy.sparse import coo_matrix

OUT = Path(__file__).resolve().parents[1] / "data/rank12_check_vevs.json"


class Embedding:
    def __init__(self, m, name, sign=1):
        f, half = m.readings[name]
        self.f, self.half = sign * f, sign * half
        gi = m.gi.astype(int)
        rows = set(m.roots)
        assert all(tuple((6 * x @ gi).tolist()) in rows for x in self.half), "not a gauge root"
        want = 2 * np.eye(6, dtype=int)
        want[0, 1] = want[1, 0] = want[2, 3] = want[3, 2] = -1
        assert (self.half @ gi @ self.half.T == want).all()
        a, b, w = (self.half[i] + self.half[j] for i, j in ((0, 2), (1, 3), (4, 5)))
        self.a, self.b, self.w = a, b, w
        self.y6 = 6 * self.f - 4 * a - 2 * b - 3 * w                 # 6 Y, coordinates of I
        self.on = (self.y6 @ gi @ self.half.T).tolist()
        self.levels = [str(Fr(int(a @ gi @ a), 2)), str(Fr(int(w @ gi @ w), 2)),
                       str(Fr(int(self.y6 @ gi @ self.y6), 18))]
        self.f2, self.fh = int(self.f @ gi @ self.f), Fr(int(self.f @ gi @ m.h6), 6)

    def label(self, q):
        """(b, a, w, 6 Y) of a charge q."""
        q = np.array(q)
        z = [Fr(int(q @ x), 6) for x in (self.b, self.a, self.w, self.y6)]
        assert all(x.denominator == 1 for x in z), z
        return tuple(int(x) for x in z)


class Fields:
    def __init__(self, m):
        self.m, half = m, Fr(1, 2)
        lab = [(k, r, c, q) for q, r, k, n in m.left_fields for c in range(n)]
        assert all(r[0] == half for _, r, _, _ in lab)
        self.lab, at = lab, {x: i for i, x in enumerate(lab)}
        assert len(at) == len(lab)
        ch = np.linalg.cholesky(m.gin)
        self.q = np.array([x[3] for x in lab])
        self.p, co = self.q / 6 @ ch, self.q / 6 @ m.gin             # orthonormal; in basis I
        self.root = np.array(m.roots)
        self.rp, rc = self.root / 6 @ ch, np.round(self.root / 6 @ m.gin).astype(int)
        self.index = {tuple(x): i for i, x in enumerate(rc.tolist())}
        low, self.e = np.tril(m.gi, -1), []
        ip = self.p @ self.rp.T
        assert np.abs(ip - np.round(ip)).max() < 1e-9 and np.abs(ip).max() < 1 + 1e-9
        for i, r in enumerate(rc):
            to = np.flatnonzero(np.round(ip[:, i]) == -1)
            ph = np.exp(1j * np.pi * (co[to] @ (r @ low)))
            j = [at[*lab[t][:3], tuple((self.q[t] + self.root[i]).tolist())] for t in to]
            self.e.append(coo_matrix((ph, (j, to)), shape=(len(lab),) * 2).tocsr())
        self.trace, self.rc = self.p.sum(0), rc
        g = np.random.default_rng(3).normal(size=m.rank)
        self.pos = [i for i in range(len(rc)) if self.rp[i] @ g > 0]

    def algebra_error(self):
        """All pairs: [E_a, E_b] = phase E_(a+b), phase a.H, or 0; and E_-a = phase E_a^+."""
        worst = 0.
        for i in range(len(self.rc)):
            for j in range(i):
                c = (self.e[i] @ self.e[j] - self.e[j] @ self.e[i]).toarray()
                s = self.rc[i] + self.rc[j]
                k = self.index.get(tuple(s.tolist()))
                if k is not None:
                    t = self.e[k].toarray()
                elif not s.any():
                    t = np.diag(self.p @ self.rp[i]).astype(complex)
                    h = self.e[i].conj().T.toarray()
                    z = np.vdot(self.e[j].toarray(), h) / self.e[j].nnz
                    worst = max(worst, np.abs(h - z * self.e[j].toarray()).max(), abs(abs(z) - 1))
                else:
                    worst = max(worst, np.abs(c).max())
                    continue
                z = np.vdot(t, c) / np.vdot(t, t).real
                worst = max(worst, np.abs(c - z * t).max(), abs(abs(z) - 1))
        return worst

    def singlets(self, em):
        zero = np.array([i for i, x in enumerate(self.q) if em.label(x) == (0, 0, 0, 0)])
        i = [self.index[tuple(x)] for x in em.half.tolist()]
        self.sm = [self.e[i[a]] + self.e[i[b]] for a, b in ((0, 2), (1, 3), (4, 5))]
        self.sm += [g.conj().T.tocsr() for g in self.sm]
        s, v = np.linalg.eigh(sum((g[:, zero].conj().T @ g[:, zero]).toarray() for g in self.sm))
        assert not ((s > 1e-9) & (s < 1e-2)).any()
        out = np.zeros((len(self.q), int((s < 1e-9).sum())), complex)
        out[zero] = v[:, s < 1e-9]
        return out

    def solve(self, b, first=0, seeds=20):
        """v = b c with every D = 0 (kappa = 1, |T| scaled to 1 in the residual)."""
        n, size, up = b.shape[1], np.linalg.norm(self.trace), [self.e[i] for i in self.pos]

        def res(c):
            v = b @ (c[:n] + 1j * c[n:])
            z = np.array([np.vdot(v, e @ v) for e in up]) * 2**.5
            return np.concatenate([self.p.T @ np.abs(v)**2 + self.trace, z.real, z.imag]) / size

        def jac(c):
            v = b @ (c[:n] + 1j * c[n:])
            h = 2 * (self.p.T * v.conj()) @ b
            rows = [np.hstack([h.real, -h.imag])]
            z = np.array([np.concatenate([x + y, 1j * (x - y)]) for x, y in (
                ((e.conj().T @ v).conj() @ b, (e @ v) @ b.conj()) for e in up)]) * 2**.5
            return np.vstack([*rows, z.real, z.imag]) / size

        def f(c):
            r = res(c)
            return r @ r, 2 * r @ jac(c)
        for seed in range(first, first + seeds):
            c = np.random.default_rng(seed).normal(size=2 * n) * .5
            c = minimize(f, c, jac=True, method="L-BFGS-B", options={"maxiter": 3000}).x
            if f(c)[0] < 1e-6:
                c = least_squares(res, c, jac, xtol=1e-15, ftol=1e-15, gtol=1e-15).x
                break
        # derivative against a finite difference
        d = np.random.default_rng(9).normal(size=2 * n) * 1e-5
        assert np.abs((res(c + d) - res(c - d)) / 2 - jac(c) @ d).max() < 1e-9
        return b @ (c[:n] + 1j * c[n:]), float(np.abs(res(c)).max()), jac(c), seed

    def survival(self, em, i, v):
        """Weight of the field i outside the directions E_a v eaten at the point v."""
        q = em.label(self.q[i])
        x = np.array([e @ v for e, r in zip(self.e, self.m.roots, strict=True)
                      if em.label(r) == q])
        if not len(x):
            return 1., 0
        u, z, _ = np.linalg.svd(x.T, full_matrices=False)
        u = u[:, z > 1e-7 * z[0]]
        return float(1 - np.sum(np.abs(u[i])**2)), u.shape[1]

    def spare(self, em, i, b):
        """Singlets for which the field i is not eaten: <i|E_a v> = 0 for every a."""
        rows = np.array([b.T @ e.T[:, [i]].toarray()[:, 0] for e, r in zip(
            self.e, self.m.roots, strict=True) if em.label(r) == em.label(self.q[i])])
        _, z, vh = np.linalg.svd(rows)
        k = int((z > 1e-9).sum())
        return b @ vh[k:].conj().T, k

    def unbroken(self, v):
        x = np.array([*(self.p.T * v), *(e @ v for e in self.e)]).T
        s = np.linalg.svd(x, compute_uv=False)
        k = int((s < 1e-7 * s[0]).sum())
        return k, float(s[-k - 1] / s[0]), float(s[-k] / s[0])


def full_roots(m):
    """{charge: [vectors of L' of norm 2, coordinates of Gamma]}."""
    b = m.left.astype(float)
    x = short(np.eye(22), b @ m.g @ b.T, np.zeros(22), 2.) @ m.left
    x = np.round(x).astype(int)
    x = x[np.einsum("ni,ij,nj->n", x, m.g, x) == 2]
    out = defaultdict(list)
    for y, q in zip(x, m.charge(x @ m.g @ m.i.T @ m.gin), strict=True):
        out[tuple(q.tolist())].append(y)
    return out


def top(m, fields, em, full, kinds=((1, 0, 1, 1), (0, 1, 0, -4), (0, 0, -1, 3))):
    """Allowed terms of one weight of Q, one of u^c and the weight of H_u that closes them."""
    def pick(t):
        return [i for i, q in enumerate(fields.q) if em.label(q) == t]
    lab, back, out = fields.lab, defaultdict(list), []
    # one weight of each: Q = (1, 0) up; u^c weight that is opposite in both simple roots
    qs, us = pick(kinds[0]), pick((-1, 0, *kinds[1][2:]))
    for i in pick(kinds[2]):
        back[lab[i][3]].append(i)
    charge_only = 0
    for i in qs:
        for j in us:
            s = tuple(-x - y for x, y in zip(lab[i][3], lab[j][3], strict=True))
            for h in back.get(s, ()):
                charge_only += 1
                sec = lab[i][0] + lab[j][0] + lab[h][0]
                # two fermions and one boson; A = gaugino + supercharge, so the supercharge has
                # the internal part of -gaugino and r_boson = r_fermion + r_gaugino (internal)
                r = [a + b + c + d for a, b, c, d in zip(
                    lab[i][1], lab[j][1], lab[h][1], m.susy_r, strict=True)]
                shift = sec // 6 if sec % 6 == 0 else None
                ok = shift is not None and all(
                    x + shift * 6 * p == 0 for x, p in zip(r[1:], rs.PHI[1:], strict=True))
                real = None
                if ok and sec == 0:
                    x, y, z = (full[lab[t][3]] for t in (i, j, h))
                    real = any(not (a + b + c).any() for a in x for b in y for c in z)
                out.append((i, j, h, (lab[i][0], lab[j][0], lab[h][0]), ok, real))
    return len(qs), len(us), sum(map(len, back.values())), charge_only, out


def rank(pairs):
    """Generic rank of a matrix with the given nonzero entries (largest matching)."""
    adj, got = defaultdict(list), {}
    for i, j in pairs:
        adj[i].append(j)

    def go(i, seen):
        for j in adj[i]:
            if j not in seen:
                seen.add(j)
                if j not in got or go(got[j], seen):
                    got[j] = i
                    return True
        return False
    return sum(go(i, set()) for i in list(adj))


def check(m, fields, full, name):
    em = Embedding(m, name)
    w = Counter()
    for q, n in m.tot.items():
        w[em.label(q)] += n
    if net(decompose(w)) != FAMILY:
        em = Embedding(m, name, -1)
        w = Counter()
        for q, n in m.tot.items():
            w[em.label(q)] += n
    adj = Counter(em.label(r) for r in m.roots)
    adj[0, 0, 0, 0] += m.rank
    content, gauge = decompose(w), decompose(adj)
    named = {NAMES.get(t, str(t)): n for t, n in net(content).items()}
    charge = {(t[3] + 3 * t[2] + 2 * (t[0] + 2 * t[1])) % 6 for t in w}
    print(f"reading {name} | 6 Y on the halves {em.on} | levels {em.levels} | F^2 {em.f2}, F.h "
          f"{em.fh}\n  net {named}, exactly three {net(content) == FAMILY} | massless charges "
          f"integral {charge == {0}}")
    print("  extras before", show(content), "+ 2 neutral moduli")
    eaten = Counter(gauge)
    eaten.subtract({(1, 1, 0, 0): 1, (0, 0, 2, 0): 1, (0, 0, 0, 0): 1})
    after = Counter(content)
    after.subtract(eaten)
    assert min(after.values()) >= 0
    after = {t: n for t, n in after.items() if n}
    print("  eaten", {NAMES.get(t, str(t)): n for t, n in sorted(eaten.items()) if n})
    print("  extras after", show(after), "net unchanged", net(after) == FAMILY)
    nq, nu, nh, some, terms = top(m, fields, em, full)
    good = [t for t in terms if t[4]]
    by = Counter((t[3], t[4], t[5]) for t in terms)
    print(f"  cubic Q u H_u: {nq} Q, {nu} u, {nh} H_u; zero total charge {some}: "
          f"(sectors, H-momentum, full momentum) {dict(by)}")
    if good:
        per = defaultdict(set)
        for i, j, h, *_ in good:
            per[h].add((i, j))
        print("  allowed: Q", len({t[0] for t in good}), "u", len({t[1] for t in good}), "H",
              len(per), "| rank for each H", sorted(rank(x) for x in per.values()),
              "| for all H together", rank({(t[0], t[1]) for t in good}))
        for i, j, h, *_ in good:
            print("    Q", i, "u", j, "H", h, "r", *(" ".join(map(str, fields.lab[t][1][1:]))
                                                    for t in (i, j, h)))
    b = fields.singlets(em)
    assert b.shape[1] == content[0, 0, 0, 0]
    ty = sum(n * int(np.array(q) @ em.y6) for q, n in m.tot.items())
    v, worst, jac, seed = fields.solve(b)
    s = np.linalg.svd(jac, compute_uv=False)
    rk, need = int((s > 1e-7 * s[0]).sum()), gauge[0, 0, 0, 0] - 1
    k, gap, below = fields.unbroken(v)
    for i in sorted({x for t in good for x in t[:3]}):
        z, n = fields.survival(em, i, v)
        print(f"  field {i} {em.label(fields.q[i])}: {n} eaten direction, survives {z:.4f}")
    sm = max(np.abs(g @ v).max() for g in fields.sm)
    sm = max(sm, np.abs((fields.q @ em.y6) * v).max())
    print(f"  D-flat point (seed {seed}): worst D {worst:.1e} with |T| = 1 | Tr Y {ty} | unbroken "
          f"{k}, singular values {gap:.1e} / {below:.1e} | rank of dD {rk}, needs {need}, least "
          f"{s[need - 1] / s[0]:.1e} | Standard Model on v {sm:.1e}", flush=True)
    if good:                                                    # can the up quark be kept?
        i = good[0][1]
        z = [fields.survival(em, i, fields.solve(b, first=x)[0])[0] for x in range(1, 7)]
        print("  the up quark at six other D-flat points survives", *(f"{x:.4f}" for x in z))
        bb, cut = fields.spare(em, i, b)
        v1, worst1, jac1, _ = fields.solve(bb)
        k1 = fields.unbroken(v1)
        s1 = np.linalg.svd(jac1, compute_uv=False)
        rk1 = int((s1 > 1e-7 * s1[0]).sum())
        print(f"  with {cut} singlet direction switched off: worst D {worst1:.1e}, unbroken "
              f"{k1[0]} ({k1[1]:.1e} / {k1[2]:.1e}), rank of dD {rk1}, least "
              f"{s1[rk1 - 1] / s1[0]:.1e}, survives {fields.survival(em, i, v1)[0]:.4f}")
        if worst1 < 1e-12 and k1[0] == 12:
            v = v1                                               # this point is the one written
            k, worst = k1[0], worst1
    return {"reading": name, "unbroken": k, "worst D": worst, "vev": [
        {"sector": x[0], "copy": x[2], "r": [str(z) for z in x[1]], "6 p.b": list(x[3]),
         "v": [round(z.real, 12), round(z.imag, 12)]}
        for x, z in zip(fields.lab, v, strict=True) if abs(z) > 1e-12]}


if __name__ == "__main__":
    model = rs.Model()
    model.summary()
    fld = Fields(model)
    print(f"fields {len(fld.q)}, algebra error {fld.algebra_error():.1e}")
    names = [int(x) for x in sys.argv[1:]] or sorted(model.readings)
    rows = [check(model, fld, full_roots(model), x) for x in names]
    if len(sys.argv) == 1:
        OUT.write_text(json.dumps(rows, separators=(",", ":")).replace("},{", "},\n{"),
                       encoding="utf8", newline="\n")
