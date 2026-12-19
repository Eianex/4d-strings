"""Model B: higher operators and a nonzero family-top sextic via a sphere bound."""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from math import lcm

from opus_model_b_yukawa import (
    ANGLES,
    TARGETS,
    F,
    S,
    Y,
    add,
    dot,
    f5,
    f6,
    lift,
    scale,
    sp,
)

WITNESS = (23, 74, 215, 250, 320, 332)


def current_norms():
    """Root coefficient squares of the actual transformed D4 Cartan currents."""
    w = sp.Matrix([[0, 1, 0, 0], [0, 0, 1, 0], [-1, 0, 0, 0], [0, 0, 0, -1]])
    action = sp.diag(w.applyfunc(abs).T, w.T)
    z = (1 + sp.I * sp.sqrt(3)) / 2
    e = sp.eye(8)
    x, y = e[:, 0] + e[:, 1] + e[:, 2], e[:, 4] - e[:, 5] + e[:, 6]
    p = [
        x + sp.I * sp.sqrt(3) * e[:, 3],
        (action - z * sp.eye(8)).nullspace()[0],
        (action - z**2 * sp.eye(8)).nullspace()[0],
        y + sp.I * sp.sqrt(3) * e[:, 7],
    ]
    p = [q.applyfunc(sp.simplify) for q in p]
    p = [(q / sp.sqrt(sp.simplify(q.dot(q.conjugate())))).applyfunc(sp.simplify) for q in p]
    u = sp.Matrix.hstack(*p, *(q.conjugate() for q in p))
    assert (u.T * u).applyfunc(sp.simplify) == sp.BlockMatrix(
        [[sp.zeros(4), sp.eye(4)], [sp.eye(4), sp.zeros(4)]]
    ).as_explicit()
    v = u.inv().applyfunc(sp.simplify)

    def wedge(i, j):
        return e[:, i] * e[:, j].T - e[:, j] * e[:, i].T

    def roots(m):
        c = (v * m * v.T).applyfunc(sp.simplify)
        result = {}
        for i, j in combinations(range(8), 2):
            if c[i, j] == 0:
                continue
            q = [0] * 4
            q[i % 4] += 1 if i < 4 else -1
            q[j % 4] += 1 if j < 4 else -1
            result[tuple(q)] = sp.simplify(sp.Abs(c[i, j]) ** 2)
        return result

    out = {}
    for sig in (-1, 1):
        lam = sp.simplify(z**sig)
        co = (w.T - lam * sp.eye(4)).nullspace()[0]
        m = sum((co[i] * wedge(i, i + 4) for i in range(4)), sp.zeros(8))
        assert (action * m * action.T - lam * m).applyfunc(sp.simplify) == sp.zeros(8)
        out[0, -sig] = roots(m)
        m = wedge(0, 4) - wedge(1, 5) + wedge(2, 6) + sig * sp.I * sp.sqrt(3) * wedge(3, 7)
        out[2, sig] = roots(m)
    return out


class Search:
    def __init__(self, data, s, a5):
        self.st = st = list(data)
        assert s == (F(1, 2),) * 3
        self.sing = f6.y_neutral_singlets(st, list(Y), a5, s)
        col, iso, _ = f5.sm_indices(a5[0])
        self.labels = [f6._sm_label(w, dot(w, Y), col, iso, 0) for _, w, _ in st]
        self.qden = den = lcm(*(x.denominator for _, w, _ in st for x in w))
        self.wv = [tuple(int(den * x) for x in w) for _, w, _ in st]
        base = 25 * max(abs(x) for w in self.wv for x in w) + 1
        self.pack = [sum(x * base**i for i, x in enumerate(w)) for w in self.wv]
        self.sec = [k for k, _, _ in st]
        self.h = [tuple(int(6 * x) for x in r) for _, _, r in st]
        self.p = [tuple(int(6 * x) for x in data[x]) for x in st]
        assert all(tuple(F(x, 6) for x in h) == st[i][2] for i, h in enumerate(self.h))
        assert all(tuple(F(x, 6) for x in p) == data[st[i]] for i, p in enumerate(self.p))
        self.types = list(zip(self.h, self.p, strict=True))
        self.roots = {}
        for axis, sig in product(range(3), (-1, 1)):
            roots = product((-1, 0, 1), repeat=3 if axis == 1 else 4)
            q7 = [
                ((*r, 0, 0, 0, 0) if axis == 1 else (0, 0, 0, *r))
                for r in roots if dot(r, r) == 2 and (axis != 1 or sum(r) == 0)
            ]
            self.roots[axis, sig] = [q for q in q7 if (dot(q, S) + sig * ANGLES[axis]) % 1 == 0]

        self.opts = cache(self.opts)
        self.screen = cache(self.screen)
        self.index = cache(self.index)

    def opts(self, t):
        h, p = t
        out = [((0, 0, 0), (0,) * 7, 0)]
        for axis, sig in self.roots:
            for q in self.roots[axis, sig]:
                if dot(p, q) == sig * (h[axis] + 3) - 6:
                    hv = [0] * 3
                    hv[axis] = sig
                    out.append((tuple(hv), scale(6, q), 1))
        return out

    def balance(self, terms):
        n = len(terms)
        hh = tuple(sum(h[i] for h, _ in terms) + 3 * (n - 2) for i in range(3))
        p = tuple(-sum(q[i] for _, q in terms) for i in range(7))
        h = tuple(x // 6 for x in hh)
        left_count = n - 3
        if (
            any(x % 6 for x in hh) or sum(abs(x) for x in h) > left_count
            or (left_count - sum(abs(x) for x in h)) % 2
        ):
            return None
        return h, p, left_count

    def screen(self, terms):
        n = len(terms)
        b = self.balance(terms)
        if b is None:
            return "H"

        @cache
        def rec(i, h, p, left_count):
            if left_count < 0 or left_count > n-i or sum(abs(x) for x in h) > left_count:
                return False
            if i == n:
                return not any(h) and not any(p) and left_count == 0
            return any(
                rec(i+1, add(h, scale(-1, u)), add(p, scale(-1, q)), left_count-k)
                for u, q, k in self.opts(terms[i])
            )

        return "allowed" if rec(0, *b) else "Cartan/OPE"

    def blocks(self, ix):
        n = len(ix)
        terms = tuple(self.types[i] for i in ix)

        def rec(i, h, p, left_count):
            if left_count < 0 or left_count > n-i or sum(abs(x) for x in h) > left_count:
                return
            if i == n:
                if not any(h) and not any(p) and left_count == 0:
                    yield ()
                return
            for u, q, k in self.opts(terms[i]):
                for tail in rec(i+1, add(h, scale(-1, u)), add(p, scale(-1, q)), left_count-k):
                    yield ((u, q, k), *tail)

        yield from rec(0, *self.balance(terms))

    def index(self, n):
        out = defaultdict(list)
        for batch in combinations_with_replacement(self.sing, n):
            out[sum(self.pack[i] for i in batch), sum(self.sec[i] for i in batch) % 6].append(batch)
        return out

    def terms(self, name, n):
        want = TARGETS[name][:2] if name == "mass" else TARGETS[name]
        groups = [[i for i, label in enumerate(self.labels) if label == x] for x in want]
        external = defaultdict(list)
        for ix in product(*groups):
            external[-sum(self.pack[i] for i in ix), (-sum(self.sec[i] for i in ix)) % 6].append(ix)
        nv = n-len(want)
        if nv < 0:
            return
        ix1, ix2 = self.index(nv//2), self.index(nv-nv//2)
        for (q, k), batch in external.items():
            for (p, left_count), aa in ix1.items():
                for a in aa:
                    for b in ix2.get((q-p, (k-left_count) % 6), []):
                        if a and b and a[-1] > b[0]:
                            continue
                        for i in batch:
                            yield (*i, *a, *b)

    def cuts(self, ix):
        n = len(ix)
        return [c for k in range(2, n//2+1) for c in combinations(range(n), k) if 2*k<n or 0 in c]

    def norm_min(self, ix):
        return min(
            F(dot(v, v), self.qden**2)
            for c in self.cuts(ix) if (v := add(*(self.wv[ix[i]] for i in c)))
        )

    def gram(self, ix, block, fix):
        f, g = fix[:2]
        rows = []
        for j, (h, q, k) in enumerate(block):
            i = ix[j]
            rb = [self.h[i][a]+3*int(j not in (f, g))-6*h[a] for a in range(3)]
            spin = 3*(int(j==f)-int(j==g))
            gh = -3 if j in (f, g) else -6 if not k else 0
            rows.append([*add(self.p[i], q), *rb, spin, spin, gh])
        return tuple(dot(rows[i][:-1], rows[j][:-1])-rows[i][-1]*rows[j][-1]
                     for i, j in combinations(range(len(ix)), 2))

    def verify_sphere(self):
        ix = WITNESS
        assert tuple(self.sec[i] for i in ix) == (2, 3, 4, 5, 5, 5)
        assert self.norm_min(ix) == F(7, 3)
        fix = (0, 1, 4)  # two fermions and one scalar, respectively
        pairs = list(combinations(range(6), 2))
        left = sp.Matrix([self.wv[i] for i in ix])
        left = left * left.T * sp.Rational(36, self.qden**2)
        lg = tuple(left[i, j] for i, j in pairs)
        selected = [b for b in self.blocks(ix) if all(
            k == int(j not in fix) for j, (_, _, k) in enumerate(b)
        )]
        assert len(selected) == 2
        packets = {self.gram(ix, b, fix): b for b in selected}
        assert len(packets) == 2 and lg in packets
        rr, = [r for r in packets if r != lg]
        perm = (4, 1, 2, 3, 0, 5)
        assert tuple(left[perm[i], perm[j]] for i, j in pairs) == rr
        assert sorted(perm[i] for i in fix) == sorted(fix)
        assert any(
            x != y and not {i, j} <= set(fix) and 1 not in (i, j)
            for (i, j), x, y in zip(pairs, lg, rr, strict=True)
        )
        for r in packets:
            ex = dict(zip(pairs, (a+b for a, b in zip(lg, r, strict=True)), strict=True))
            assert min(
                F(sum(ex[i, j] for i, j in combinations(c, 2)), 36) + 2*(len(c)-1)
                for c in self.cuts(ix)
            ) == F(1, 3)
        norms = current_norms()
        for (axis, sig), rs in norms.items():
            assert {q[3:] for q in self.roots[axis, sig]} == rs.keys()
        a2 = []
        coeff = []
        for b in packets.values():
            squares = []
            for h, q, k in b:
                if not k:
                    continue
                axis = next(i for i, x in enumerate(h) if x)
                if axis == 1:
                    a2.append(q[:3])
                else:
                    squares.append(norms[axis, h[axis]][tuple(x//6 for x in q[3:])])
            coeff.append(sp.prod(squares))
        assert len(a2) == 2 and a2[0] == a2[1] and coeff == [F(1, 2)] * 2
        # In the A2 Fourier frame the Cartan eigenvector becomes a
        # three-cycle matrix, and the same nonzero root occurs in both.
        omega = (-1 + sp.I * sp.sqrt(3)) / 2
        u = sp.Matrix([[omega**((i*j) % 3) for j in (2, 0, 1)] for i in range(3)])
        for eps in (omega, omega**2):
            c = (u.inv() * sp.diag(1, eps, sp.conjugate(eps)) * u).applyfunc(sp.simplify)
            support = {
                tuple(sp.eye(3)[i, :] - sp.eye(3)[j, :])
                for i, j in product(range(3), repeat=2) if c[i, j] != 0
            }
            if tuple(x//6 for x in a2[0]) in support:
                break
        else:
            raise AssertionError("A2 current has no required root")
        # The two lattice cocycles have unit modulus. Consequently the
        # diagonal block has equal coefficient magnitude to the non-diagonal.
        # Both squared norms are equal by the fixed-label involution,
        # and non-proportionality proves strict Cauchy-Schwarz.
        print("Nonzero family-top sextic: one diagonal and one permuted block, equal magnitudes.")


def check_spectrum(data, s, a5):
    q = Search(data, s, a5)
    results, norms = {}, Counter()
    for n in range(4, 8):
        for name in ("top", "mass", "tau"):
            c = Counter()
            for ix in q.terms(name, n):
                tag = tuple(q.sec[i] for i in ix[:(2 if name=="mass" else 3)])
                z = q.screen(tuple(sorted(q.types[i] for i in ix)))
                c[tag, z] += 1
                if n == 6 and name == "top" and tag[0] == 2 and z == "allowed":
                    norms[q.norm_min(ix)] += 1
            results[n, name] = c
            print(n, name, c, flush=True)
    assert results[4, "mass"] == {((0, 2), "H"): 36, ((0, 5), "allowed"): 6}
    assert results[5, "top"] == {((2, 2, 2), "H"): 18, ((5, 2, 4), "allowed"): 18}
    assert not results[5, "mass"] and not results[6, "mass"]
    assert results[7, "mass"] == {
        ((0, 2), "allowed"): 648, ((0, 2), "H"): 36, ((0, 5), "allowed"): 12
    }
    assert not any(results[n, "tau"] for n in range(4, 8))
    assert norms == {F(1): 2106, F(5, 3): 1296, F(7, 3): 648}
    assert WITNESS in set(q.terms("top", 6))
    q.verify_sphere()


def check():
    t, d = f6.MODEL_B
    a5 = f6.a5_of(t)
    orb = f5.shift_model("diagonal", a5, d)
    data, s = lift(orb, f5.fa.spectrum(orb), a5, d)
    check_spectrum(data, s, a5)


if __name__ == "__main__":
    check()
