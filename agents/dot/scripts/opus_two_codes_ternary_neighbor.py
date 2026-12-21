"""Complete the ternary line by two index-three neighbors of the left lattice."""

import argparse
from itertools import product

import opus_two_codes_partial_glue as g
import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form

from strings4d import front_b25 as f25
from strings4d import front_b37 as f37
from strings4d import front_b43 as f43
from strings4d import leech_plane as lp
from strings4d import z6ii_chirality as zc
from strings4d.leech import lll_gram, short_vectors_exact


def rowbasis(x):
    den = sp.ilcm(*(z.q for z in x))
    Y = (den * x).applyfunc(sp.cancel)
    assert all(v.q == 1 for v in Y)
    return hermite_normal_form(Y.T.applyfunc(int)).T / den


def glued_neighbor(model, B, form):
    class Neighbor(lp.GluedModel):
        def __init__(self):
            self.ku, self.kw = model.ku, model.kw
            self.element, self.gn, self.theta = model.element, model.gn, model.theta
            self.left_form, self.form, self.gk = form, model.form, model.gk
            self.chi = model.chi
            K = sp.Matrix.vstack(self.ku, self.kw)
            pr = B * form * K.T * self.gk.inv()
            right = pr * self.gk * sp.Matrix.vstack(*self.chi)
            self.coords = rowbasis(
                sp.Matrix.vstack((B - pr * K).row_join(right), sp.zeros(6, 24).row_join(sp.eye(6)))
            )
            self.gram = self.coords * self.form * self.coords.T
            assert self.coords.shape == (28, 30) and abs(self.gram.det()) == 1
            X = self.coords * self.action() * self.form * self.coords.T * self.gram.inv()
            assert all(x.q == 1 for x in X) and X**6 == sp.eye(28)
            assert all(x.q == 1 for x in self.gram) and all(
                self.gram[i, i] % 2 == 0 for i in range(28)
            )

        def action(self, k=1):
            return sp.diag(self.element**k, self.theta**k)

        def g_cubed_even(self):
            M = self.coords * self.action(3) * self.form * self.coords.T
            return all(M[i, i] % 2 == 0 for i in range(28))

    return Neighbor()


def neighbor_lattices():
    """Yield the checked left neighbors and their common marked planes."""
    old, _, _ = g.build_and_check(f37.a2_dl3_model())
    P = sp.Matrix.vstack(*f43.planes(old))
    words = f43.model_glue(old)["words"]
    A = sp.Matrix([x for x in words if any(x) and all((3 * y).q == 1 for y in x)][:1])
    u = tuple(int(3 * A[0, i]) for i in range(0, 8, 2))
    ts = sorted(
        {
            min(t, tuple(-x for x in t))
            for t in product((-1, 0, 1), repeat=4)
            if sum(bool(x) for x in t) == 3
            and g.dot(t, u) % 3 == 0
            and any((t[i] * u[j] - t[j] * u[i]) % 3 for i, j in product(range(4), repeat=2))
        }
    )
    NB, form, w = f43.ambient(old)
    s, _ = f43.fixed_lattice(old)
    print("H3", u, "choices", ts, flush=True)
    found = set()
    for t in ts:
        T = frozenset(
            tuple((i * x + j * y) % 3 for x, y in zip(u, t, strict=True))
            for i, j in product(range(3), repeat=2)
        )
        assert len(T) == 9 and all(not any(a) or sum(bool(x) for x in a) == 3 for a in T)
        if T in found:
            continue
        v = sp.Matrix([[a * b for a in t for b in (sp.Rational(2, 3), sp.Rational(1, 3))]]) * P
        assert v * w == v and (v * form * v.T)[0] == 4
        assert all(z.q == 1 for z in 3 * v * NB.inv())
        pairing = 3 * NB * form * v.T
        assert all(z.q == 1 for z in pairing)
        ell = [int(z) % 3 for z in pairing]
        p = next(i for i, e in enumerate(ell) if e)
        E = sp.eye(24)
        for i in range(24):
            if i != p:
                E[i, p] = -((ell[i] * pow(ell[p], -1, 3)) % 3)
        E[p, p] = 3
        assert E.det() == 3 and all(z.q == 1 for z in E * NB * form * v.T)
        K = E * NB
        B = rowbasis(sp.Matrix.vstack(K, v))
        G = B * form * B.T
        assert (
            G.det() == 1 and all(z.q == 1 for z in G) and all(G[i, i] % 2 == 0 for i in range(24))
        )
        assert all(z.q == 1 for z in B * w * B.inv())
        assert all(z.q == 1 for z in sp.Matrix.vstack(old.ku, old.kw) * B.inv())
        # S' is full rank in the real fixed space; primitivity identifies the exact kernel.
        s1 = rowbasis(sp.Matrix.vstack(s, v))
        S1 = s1 * form * s1.T
        V = sp.Matrix(s1 * B.inv())
        assert all(z.q == 1 for z in V) and S1.det() == 16
        assert tuple(abs(int(a)) for a in smith_normal_form(V, domain=sp.ZZ).diagonal()) == (1,) * 8
        found.add(T)
        yield t, old, P, B, form, w, G, S1

    assert len(found) == 2


def run(spectrum=False):
    for t, old, _, B, form, w, G, S1 in neighbor_lattices():
        UU, red = lll_gram(G.tolist())
        for label, gg in [("S", S1), ("N", sp.Matrix(red))]:
            r = [tuple(a) for a in short_vectors_exact(gg.tolist(), 2) if any(a)]
            remain = set(range(len(r)))
            comp = []
            sets = []
            R = sp.Matrix(r) * gg
            d = R * sp.Matrix(r).T
            while remain:
                i = remain.pop()
                c = {i}
                f = [i]
                while f:
                    j = f.pop()
                    ns = {k for k in remain if d[j, k]}
                    remain -= ns
                    c |= ns
                    f += list(ns)
                comp.append((len(c), sp.Matrix([r[k] for k in c]).rank()))
                sets.append(frozenset(r[k] for k in c))
            print(label, "root components", sorted(comp), flush=True)
            assert sorted(comp) == ([(72, 6)] * 4 if label == "N" else [(24, 4)] * 2)
            if label == "N":
                C = sp.Matrix(UU) * B
                M = C * w * C.inv()
                f = tuple(
                    sets.index(frozenset(tuple(sp.Matrix([a]) * M) for a in cc)) for cc in sets
                )
                todo = set(range(len(sets)))
                poly = []
                while todo:
                    lead = min(todo)
                    nxt = f[lead]
                    orb = [lead]
                    while nxt != lead:
                        orb.append(nxt)
                        nxt = f[nxt]
                    todo -= set(orb)
                    raw = sp.Matrix(sorted(sets[lead]))
                    reduced = sp.Matrix.vstack(*raw.rowspace())
                    cols = reduced.rref()[1]
                    mat = (reduced * M ** len(orb))[:, cols] * reduced[:, cols].inv()
                    assert mat * reduced == reduced * M ** len(orb)
                    poly.append((len(orb), sp.factor(mat.charpoly().as_expr())))
                x = sp.Symbol("lambda")
                assert sum(n == 1 and p == (x - 1) ** 4 * (x + 1) ** 2 for n, p in poly) == 2
                assert (
                    sum(n == 1 and p == (x * x - x + 1) * (x * x + x + 1) ** 2 for n, p in poly)
                    == 2
                )
                print("E6 cycles and monodromy", poly, flush=True)
        nn = glued_neighbor(old, B, form)
        D2 = tuple(lp.nsv_degeneracy(nn, i) for i in range(1, 4))
        assert D2 == (81, 81, 4)
        print(
            "T representative",
            t,
            "D squared",
            D2,
            "H1",
            nn.g_cubed_even(),
            flush=True,
        )
        _, GG = zc.invariant_basis(nn, 1)
        R = GG / 2
        assert all(z.q == 1 for z in R) and all(R[i, i] % 2 == 0 for i in range(6))
        assert R.det() == 3 and len(short_vectors_exact(R.tolist(), 2)) == 73
        assert f43.smith(GG) == [2, 2, 2, 2, 2, 6]
        print("I", GG.det(), f43.smith(GG), "E6(2)", flush=True)
        assert nn.g_cubed_even() and GG.det() == 192 and f37.is_six_a(w)
        cs = f25.chiral_shifts(nn)
        assert len(cs) == 80
        print("Census shifts", len(cs), flush=True)
        if spectrum:
            shift = min(cs.values())
            out = f37.engine_summary(nn, shift)
            print("Spectrum", shift, {k: v for k, v in out.items() if k != "weights"}, flush=True)
            assert out["neutral"] == 38 and out["profile"] == {(0, 9, 0, 0, 9): 9}
            expected = (42, {1: 4}) if t[-1] == -1 else (38, {})
            assert (out["vectors"][0], out["root_norms"]) == expected
            assert out["susy"] == 1 and out["tachyons"] == 0 and out["anomaly_free"]


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--spectrum", action="store_true")
    run(p.parse_args().spectrum)
