"""Pieces of the 340 fields of 28:684 under SU(3) x SU(2) x U(1)_Y x (commuting Cartan).

A piece is one Standard Model multiplet inside a level-1 multiplet, with its charge w under the 16
Cartan directions orthogonal to the six half roots (Y among them). w is given in the exact basis
`basis` (16 of the pieces' own charges), so that all relations are rational numbers.
"""

import pickle
from fractions import Fraction as Fr
from pathlib import Path

import det192_tests_rules as ru
import det192_tests_vacuum as va
import numpy as np

WORK = Path("local/h")
NAME = {**{v: k for k, v in va.TYPES.items()}, (0, 0, 0, 0): "1"}


def load():
    """(ru.Fields, allowed cubic monomials, cubic invariants); cached, 10 s the first time."""
    c = WORK / "f.pkl"
    if not c.exists():
        import det192_36_1527_tests as old
        f = old.fields("28:684")
        good = ru.monomials3(f)[0]
        pickle.dump((f, good, ru.invariants(f, good)), c.open("wb"))
    return pickle.load(c.open("rb"))


class Pieces:
    def __init__(self, f):
        self.f = f
        self.vac = vac = va.Vacuum(f, v=np.zeros(len(f.p), complex) + 1e-30)
        h = f.halves
        self.proj = np.eye(22) - h.T @ np.linalg.solve(h @ h.T, h)
        w = f.p @ self.proj
        key = np.round(w @ ru.HASH, 3)
        self.kind, self.mult, self.state, self.w = [], [], [], []
        types = dict(NAME)
        for t, n in list(NAME.items()):
            b = (t[1], t[0], t[2], -t[3])
            if b != t:
                types[b] = n + "c"
        for t, n in types.items():
            a = vac.singlets() if n == "1" else vac.states(t)
            for m in range(f.mult.max() + 1):
                for z in np.unique(key[f.mult == m]):
                    q = np.flatnonzero((f.mult == m) & (np.abs(key - z) < 2e-3))
                    s = a[q]
                    u, sv, _ = np.linalg.svd(s, full_matrices=False)
                    k = int((sv > 1 - 1e-6).sum())
                    assert not ((sv > 1e-6) & (sv < 1 - 1e-6)).any()
                    for i in range(k):
                        v = np.zeros(len(f.p), complex)
                        v[q] = u[:, i]
                        self.kind.append(n)
                        self.mult.append(m)
                        self.state.append(v)
                        self.w.append(w[q[0]])
        self.kind, self.mult = np.array(self.kind), np.array(self.mult)
        self.state, self.w = np.array(self.state).T, np.array(self.w)
        self.k = np.array([f.k[np.flatnonzero(f.mult == m)[0]] for m in self.mult])
        self.r = np.array([f.r[np.flatnonzero(f.mult == m)[0]] for m in self.mult])
        for t, n in types.items():
            want = vac.singlets().shape[1] if n == "1" else vac.states(t).shape[1]
            assert (self.kind == n).sum() == want, (n, want)
        self.exact()

    def exact(self):
        b, f = [], self.f
        for x in self.w:
            if np.linalg.matrix_rank(np.array([*b, x]), tol=1e-6) > len(b):
                b.append(x)
        self.basis = np.array(b)
        inv = np.linalg.pinv(self.basis)

        def rat(x):
            c = x @ inv
            z = [Fr(float(t)).limit_denominator(720) for t in c]
            assert np.abs(np.array(z, float) @ self.basis - x).max() < 1e-7
            return z
        self.q = [rat(x) for x in self.w]                          # rows of Fractions
        self.trace = rat(self.f.trace @ self.proj)
        self.den = int(np.lcm.reduce([t.denominator for r in [*self.q, self.trace] for t in r]))
        self.iq = np.array([[int(t * self.den) for t in r] for r in self.q])
        self.it = np.array([int(t * self.den) for t in self.trace])
        self.rank = len(b)
        # simple roots of the gauge factors that commute with the Standard Model: SU(5), SU(2)
        r = f.roots[(np.abs(f.roots @ np.vstack([f.halves, f.y]).T) < 1e-5).all(1)]
        up = r[r @ ru.GEN > 0]
        at = {tuple(np.round(x, 4) + 0.) for x in up}
        self.simple = np.array([rat(x) for x in up if not any(
            tuple(np.round(x - z, 4) + 0.) in at for z in up)], float)
        assert len(up) == 11 and len(self.simple) == 5

    def eaten_rows(self):
        """{neutral piece: rows of H_u type its vev gives to the eaten doublet}."""
        f, out = self.f, {}
        lab = self.vac.root_labels()
        gen = [e for e, t in zip(f.e, lab.tolist(), strict=True) if t == [0, 0, 1, 3]]
        assert len(gen) == 1
        hs = self.of("Lc")
        for i in self.of("1"):
            z = np.abs(self.state[:, hs].conj().T @ (gen[0] @ self.state[:, i]))
            if z.max() > 1e-6:
                out[int(i)] = hs[z > 1e-6].tolist()
        return out

    def of(self, kind):
        return np.flatnonzero(self.kind == kind)

    def su5(self):
        """Pieces charged under the hidden SU(5)."""
        f = self.f
        r = f.roots
        ok = np.flatnonzero((np.abs(r @ np.vstack([f.halves, f.y]).T) < 1e-5).all(1))
        big = [i for i in ok if (np.abs(r[ok] @ r[i]) > 1e-5).sum() > 2]
        assert len(big) == 20
        self.big = big
        return np.abs(self.w @ r[big].T).max(1) > 1e-5


if __name__ == "__main__":
    f, _, inv = load()
    p = Pieces(f)
    c5 = p.su5()
    print("pieces", len(p.kind), "charge rank", p.rank, "denominator", p.den, "|q|max",
          np.abs(p.iq).max())
    for i in range(len(p.kind)):
        print(i, p.kind[i], "m", p.mult[i], "k", p.k[i], "SU5" if c5[i] else "",
              " ".join(map(str, p.q[i])))
    print("T", *p.trace)
