# ruff: noqa: E501
"""D-flat vevs of the SU(3)^7 model for every embedding of su3_7_embed.py (task su3-7-breaking).

Neutral space of an embedding = all scalars killed by the 12 generators of SU(3) x SU(2) x U(1)_Y (explicit
tensors, no weights by hand).  From a random point, the Kempf-Ness flow phi -> exp(-X) phi with X hermitian
in the complexified gauge algebra reaches the D = 0 point of its orbit.  At a generic point the unbroken
group is the smallest one any D-flat vev can leave (principal isotropy), so the count decides the D question
for that embedding.  All 48 generators of the six SU(3) are used; Z has only an adjoint and is left out.
Run: python FILE   (writes data/su3_7_dflat.json)
"""

import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
import su3_7_embed as se

DATA = Path(__file__).parent.parent / "data"


def gellmann():
    out = []
    for i in range(3):
        for j in range(i + 1, 3):
            a = np.zeros((3, 3), complex)
            a[i, j] = a[j, i] = 0.5
            b = np.zeros((3, 3), complex)
            b[i, j], b[j, i] = -0.5j, 0.5j
            out += [a, b]
    return [*out, np.diag([0.5, -0.5, 0]).astype(complex), np.diag([1, 1, -2]).astype(complex) / 12**0.5]


GM = gellmann()
# adjoint as a traceless matrix: orthonormal basis sqrt(2) T_a
ADJ = [np.array([[2 * np.trace(x @ (t @ y - y @ t)) for y in GM] for x in GM]) for t in GM]


class Model:
    def __init__(self):
        self.blocks, at = {}, 0
        for name, _, f, n in se.fields():
            for c in range(n):
                nm = f"{name}{c + 1}" if n > 1 else name
                dims = [8 if r == se.A8 else 3 for r in f.values()]
                self.blocks[nm] = (at, f, dims)
                at += int(np.prod(dims))
        self.dim = at
        self.gen = np.array([[self.act(i, t) for t in range(8)] for i in range(6)])  # [factor][a]

    def rep(self, r, m, a=None):
        """Matrix of a hermitian 3 x 3 generator m in representation r."""
        if r == se.F3:
            return m
        if r == se.B3:
            return -m.conj()
        co = [2 * np.trace(x @ m) for x in GM]
        return sum(c * x for c, x in zip(co, ADJ, strict=True))

    def act(self, i, t):
        return self.matrix({i: GM[t]})

    def matrix(self, el):
        """Action of a Lie algebra element {factor: 3 x 3 matrix} on all scalars."""
        out = np.zeros((self.dim, self.dim), complex)
        for at, f, dims in self.blocks.values():
            size = int(np.prod(dims))
            tot = np.zeros((size, size), complex)
            for i, m in el.items():
                if i in f:
                    ops = [self.rep(r, m) if j == i else np.eye(d) for (j, r), d in zip(f.items(), dims, strict=True)]
                    k = ops[0]
                    for o in ops[1:]:
                        k = np.kron(k, o)
                    tot += k
            out[at : at + size, at : at + size] = tot
        return out


def standard(emb, ys):
    """The 12 generators as {factor: matrix}: colour, weak, Y."""
    out = []
    for g in GM:
        out.append({i: (g if e == "C" else -g.conj()) for i, e in enumerate(emb) if e in "Cc"})
    s2 = [GM[0], GM[1], GM[6]]
    t3 = [np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]]) / 2**0.5, np.array([[0, -1j, 0], [1j, 0, -1j], [0, 1j, 0]]) / 2**0.5, np.diag([1, 0, -1])]
    for k in range(3):
        out.append({i: (s2[k] if e == "W" else t3[k].astype(complex)) for i, e in enumerate(emb) if e in "WT"})
    out.append({i: np.diag([float(v) for v in y]).astype(complex) for i, y in enumerate(ys) if any(y)})
    return out


def null(m, tol=1e-9):
    _, s, v = np.linalg.svd(m)
    r = int((s > tol).sum())
    return v[r:].conj().T


def neutral(md, emb, ys):
    """Orthonormal basis (columns) of the neutral scalars, block by block."""
    gens = [md.matrix(g) for g in standard(emb, ys)]
    cols, tags = [], []
    for nm, (at, _, dims) in md.blocks.items():
        size = int(np.prod(dims))
        m = np.vstack([g[at : at + size, at : at + size] for g in gens])
        b = null(m)
        for c in range(b.shape[1]):
            v = np.zeros(md.dim, complex)
            v[at : at + size] = b[:, c]
            cols.append(v)
            tags.append(nm)
    return (np.array(cols).T if cols else np.zeros((md.dim, 0))), tags


def flow(md, phi, steps=400):
    """D = 0 point of the complexified orbit (Newton on the Kempf-Ness function); None if it runs to 0."""
    gen = md.gen.reshape(-1, md.dim, md.dim)
    phi = phi / np.linalg.norm(phi)
    n0 = 1.0
    for _ in range(steps):
        tp = gen @ phi  # [a, dim]
        mu = np.real(tp @ phi.conj())
        if np.linalg.norm(mu) < 1e-14 * np.linalg.norm(phi) ** 2:
            return phi, np.linalg.norm(mu)
        h = 2 * np.real(tp @ tp.conj().T)
        x = np.linalg.lstsq(h, mu, rcond=1e-10)[0]
        x *= min(1, 1.5 / np.linalg.norm(x))
        w, u = np.linalg.eigh(np.tensordot(x, gen, 1))
        phi = u @ (np.exp(-w) * (u.conj().T @ phi))
        if np.linalg.norm(phi) < 1e-7 * n0:
            return None, None
    return phi, np.linalg.norm(np.real((gen @ phi) @ phi.conj()))


def unbroken(md, phi, tol=1e-7):
    """Basis (rows, 48 real coefficients) of the generators that kill phi."""
    gen = md.gen.reshape(-1, md.dim, md.dim)
    tp = gen @ (phi / np.linalg.norm(phi))
    m = np.hstack([tp.real, tp.imag]).T
    _, s, v = np.linalg.svd(m)
    s = np.concatenate([s, np.zeros(48 - len(s))]) if len(s) < 48 else s
    return v[s < tol], s


def structure(basis):
    """(dimension, dimension of the centre) of the unbroken algebra and of its commutator."""
    els = [np.array([sum(b[8 * i + a] * GM[a] for a in range(8)) for i in range(6)]) for b in basis]
    com = []
    for x in els:
        for y in els:
            z = x @ y - y @ x
            com.append(np.concatenate([[2 * np.trace(GM[a] @ z[i]) for a in range(8)] for i in range(6)]).imag)
    d = np.linalg.matrix_rank(np.array(com), tol=1e-6) if com else 0
    return len(els), len(els) - int(d)


def specials(emb, sol, n):
    """Values of the one free parameter at which some colour- and weak-neutral state becomes neutral, and 0."""
    s = dict(sol)
    free = [i for i in range(n) if i not in s]
    if not free:
        return [None]
    assert len(free) == 1
    i0 = free[0]
    _, cont = se.content(emb)
    vals = set()
    for irr in cont.values():
        for (c, d, y), _ in irr.items():
            if c != (0, 0) or d != 1:
                continue
            a = y[i0] + sum(y[i] * s[i][i0] for i in s)
            b = y[-1] + sum(y[i] * s[i][-1] for i in s)
            if a:
                vals.add(-b / a)
    return sorted(vals)


def solutions():
    """Every solution of su3_7_embed with its linear family (recomputed for the stored embeddings)."""
    d = json.loads((DATA / "su3_7_embeddings.json").read_text())
    out, seen = [], set()
    for e in {r["embedding"] for r in d["solutions"]}:
        emb = tuple(e)
        n, cont = se.content(emb)
        cls = se.net_classes(n, cont)
        q = sum(cls[se.F3, 2].values())
        for c, x in se.target(n, abs(q), 1 if q > 0 else -1).items():
            cl = cls.setdefault(c, Counter())
            for y, k in x.items():
                cl[y] -= k
        cls = {c: x for c, x in ((c, Counter({y: k for y, k in x.items() if k})) for c, x in cls.items()) if x}
        found, done = se.solve(n, cls)
        assert done
        for sol in found:
            for sp in specials(emb, sol, n):
                free = None if sp is None else [sp] * n
                ys = se.values(emb, sol, n, free)
                key = se.canonical(emb, ys)
                if key in seen:
                    continue
                seen.add(key)
                out.append((*key, sp is not None))
    return sorted(out, key=lambda r: (r[2], se.levels(r[0], r[1]), r))


def main():
    md = Model()
    print("scalars (without Z):", md.dim)
    rng = np.random.default_rng(7)
    rows = []
    for emb, ys, par in solutions():
        basis, tags = neutral(md, emb, ys)
        lv = se.levels(emb, ys)
        row = {"embedding": "".join(emb), "Y": [[str(v) for v in y] for y in ys], "from a one-parameter family": par, "levels": [str(Fr(x)) for x in lv],
               "neutral scalars": dict(Counter(tags))}
        best = None
        for _ in range(3):
            if not tags:
                break
            z = rng.normal(size=len(tags)) + 1j * rng.normal(size=len(tags))
            phi, res = flow(md, basis @ z)
            if phi is None:
                continue
            ub, s = unbroken(md, phi)
            st = structure(ub)
            on = defaultdict(float)
            for nm, (at, _, dims) in md.blocks.items():
                on[nm] = float(np.linalg.norm(phi[at : at + int(np.prod(dims))]))
            gap = [float(x) for x in s[s >= 1e-7][-1:]] + [float(x) for x in s[s < 1e-7][:1]]
            if best is None or st < best[0]:
                best = (st, res, {k: round(v, 3) for k, v in on.items() if v > 1e-6}, gap)
        if best:
            row.update({"unbroken dim, centre (without Z)": best[0], "|D|": best[1], "vevs": best[2], "singular values around zero": best[3]})
        else:
            row["unbroken dim, centre (without Z)"] = None
        rows.append(row)
        print(row["embedding"], [str(v) for v in lv], "/".join(",".join(y) for y in row["Y"]), "neutral", len(tags), row["neutral scalars"], "->", best, flush=True)
    (DATA / "su3_7_dflat.json").write_text(json.dumps({"target": "12 dimensions with centre 1 is exactly the Standard Model group", "rows": rows}, indent=0))


if __name__ == "__main__":
    sys.exit(main())
