# ruff: noqa: E501, E741
r"""Why only two translations: small exact counts for the law 26 -> 10 -> 4  (task core-two, R10720 to R10739)

  turns    right turns of SO(8): the class is stable under triality <=> its character is the same on the vector and on both spinors <=> the three outer
           labels of the D4 alcove agree.  Counts of still planes, and the controls that the energy rules do not exclude.
  sectors  collective motions of every sector: the 6A permutation on both sides, and 6A on the left with the right turn (1/6, 1/6, 1/3)
  lattice  the built string A2^11 (R7921): signature of the parts of Gamma where g has order 1, 2, 3, 6, and the hermitian determinant of the
           order-6 part: how many directions can grow
  labs     stored strings: roots of the left lattice in each plane, and an obtuse set of them with a positive relation, an exact flat direction
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_two.py turns | sectors | lattice | labs
"""
import itertools
import random
import sys
from collections import Counter
from fractions import Fraction as F


def spinors(t):
    """Angles (mod 1) of the vector, the spinor with an even and the one with an odd number of minus signs."""
    out = {"V": [s * x % 1 for x in t for s in (1, -1)], "S": [], "C": []}
    for e in itertools.product((1, -1), repeat=4):
        out["S" if e.count(-1) % 2 == 0 else "C"].append(sum(a * b for a, b in zip(e, t, strict=True)) / 2 % 1)
    return {k: tuple(sorted(v)) for k, v in out.items()}


def alcove(N):
    """Conjugacy classes of Spin(8) with g^N in the centre-free sense x = sum s_i w_i / N: labels (s0, s1, s3, s4; s2), marks 1, 1, 1, 1; 2.
    s0 is the affine node, s1, s3, s4 the three legs that triality permutes.  Yields labels and the angles (t0, t1, t2, t3)."""
    for c in range(N // 2 + 1):
        for a in range(N - 2 * c + 1):
            for b in range(N - 2 * c - a + 1):
                for d in range(N - 2 * c - a - b + 1):
                    x = [F(a), F(0), F(0), F(0)]                            # w1 = (1,0,0,0), w2 = (1,1,0,0), w3 = (1,1,1,-1)/2, w4 = (1,1,1,1)/2
                    x = [x[0] + c + F(b + d, 2), c + F(b + d, 2), F(b + d, 2), F(d - b, 2)]
                    yield (N - 2 * c - a - b - d, a, b, d, c), tuple(v / N for v in x)


def turns():
    for N in (6, 8, 12, 24):
        n, still = Counter(), Counter()
        for s, t in alcove(N):
            z = spinors(t)
            same = z["V"] == z["S"] == z["C"]
            assert same == (s[1] == s[2] == s[3]), s
            two = [z["V"].count(0), z["S"].count(0), z["C"].count(0)]
            n["classes"] += 1
            if same:
                assert two[0] == two[1] == two[2] >= 2
                still[two[0]] += 1
            if min(two[1:]) > 0:
                n["both kinds of charge"] += 1
                assert two[0] >= 2 and same                                  # V and one spinor fixed <=> triality class
            elif max(two[1:]) > 0:
                n["one kind only"] += 1
                n["one kind only, no still direction"] += two[0] == 0
        print(f"steps of 1/{N}:", dict(n), "| triality classes by still directions", dict(still))
    print("\ntriality turns (0, a, b, a + b) with steps of 1/6, up to signs:")
    seen = set()
    for a, b in itertools.product(range(6), repeat=2):
        q = tuple(sorted(min(x % 6, -x % 6) for x in (0, a, b, a + b)))
        if q not in seen:
            seen.add(q)
            print("  ", q, "/ 6   still directions", 2 * q.count(0), "  vacuum", F(-1, 2) + F(sum(q), 12), "  first fermion mode", F(1, 2) - F(max(q), 6), "  first boson mode", min([F(x, 6) for x in q if x], default=F(1)))
    print("\ncontrols: first fermion mode = -vacuum and no cheaper boson, no half turn, any number of still planes")
    for N in (6, 8, 12):
        for q in itertools.combinations_with_replacement(range((N + 1) // 2), 4):
            if q[3] and sum(q) == 2 * q[3]:
                f, b = F(1, 2) - F(q[3], N), F(min(x for x in q if x), N)
                if f <= b and __import__("math").gcd(N, *q) == 1:
                    z = spinors([F(x, N) for x in q])
                    z2 = spinors([F(x, N) for x in (*q[:3], -q[3])])
                    print(f"   {q} / {N}  still directions {2 * q.count(0)}  triality {z['V'] == z['S'] == z['C'] or z2['V'] == z2['S'] == z2['C']}")


CYC = [1, 1, 2, 2, 3, 3, 6, 6]
LEFT6A = sorted(F(k, d) for d in CYC for k in range(d))
TURN = [F(0)] * 2 + [F(1, 6), F(5, 6)] * 2 + [F(1, 3), F(2, 3)]


def sectors():
    b2 = lambda a: a * a - a + F(1, 6)                                      # noqa: E731
    print("k  still left / right / both  | 6A on both sides: 24 + 24    ;   6A left, turn right")
    for k in range(6):
        L = [x * k % 1 for x in LEFT6A]
        R = [x * k % 1 for x in TURN]
        el = -sum(b2(a) for a in L) / 4
        er = F(-1, 2) + sum(min(x, 1 - x) for x in R) / 4
        print(f"{k}  E_left {el}  E_right {er}  still: left {L.count(0)}, right {R.count(0)}  |  permutation on both sides: {L.count(0)} both"
              f"  |  lightest right state with a spacetime index: {er + F(1, 2)}")
        assert (er + F(1, 2) == 0) == (k == 0)                              # the graviton lives in the untwisted sector only
    left, right = LEFT6A[2:], TURN[2:]
    com = {a: (left.count(a), right.count(-a % 1)) for a in sorted(set(left))}
    print("inner directions, angle: (left, right):", {str(a): v for a, v in com.items()})
    print("neutral flat directions of the untwisted sector (real):", sum(l * r for l, r in com.values()))


def norm_from_eisenstein(q):
    """Is the positive rational q = x^2 + 3 y^2 (a norm from Q(sqrt -3))?"""
    import sympy as sp
    q = sp.Rational(q)
    return q > 0 and all(e % 2 == 0 for p, e in sp.factorint(q.p * q.q).items() if p % 3 == 2)


def lattice():
    import pickle

    import a2_11_build as B
    import numpy as np
    import sympy as sp
    codes = pickle.loads((B.TMP / "codes11.pkl").read_bytes()) if (B.TMP / "codes11.pkl").exists() else B.all_codes()
    for right in ("Z6I-swap", "Z3"):
        got = next(g for g in (B.gamma(c, right) for c in codes) if g)
        basis, gl, gr, amb = got
        gram = basis * (gl - gr) * basis.T
        act = basis * amb * basis.inv()
        assert abs(gram.det()) == 1 and all(x.is_integer for x in act) and act * gram * act.T == gram
        n = gram.rows
        print(f"\nright turn {right}: Gamma even = {all(gram[i, i] % 2 == 0 for i in range(n))}, det {gram.det()}")
        one = sp.eye(n)
        for name, m in {"order 1": act - one, "order 2": act + one, "order 3": act**2 + act + one, "order 6": act**2 - act + one}.items():
            ns = m.T.nullspace()
            if not ns:
                continue
            K = sp.Matrix.vstack(*[v.T for v in ns])
            g = K * gram * K.T
            ev = np.linalg.eigvalsh(np.array(g.tolist(), float))
            line = f"   part of {name}: left {int((ev > 1e-9).sum())}, right {int((ev < -1e-9).sum())}"
            if name in ("order 3", "order 6") and (ev < -1e-9).any():
                # hermitian form over Q(sqrt -3): h = A + B s, s^2 = -3, 2 A = b(x, y), b(g x, y) = 2 Re(z h), z = (+-1 + s) / 2
                e = 1 if name == "order 6" else -1
                rows = []
                for i in range(K.rows):
                    try_ = [*rows, K[i, :]]
                    if sp.Matrix.vstack(*try_, *[r * act for r in try_]).rank() == 2 * len(try_):
                        rows = try_
                H = sp.Matrix(len(rows), len(rows), lambda i, j: 0)
                s = sp.sqrt(-3)
                for i, x in enumerate(rows):
                    for j, y in enumerate(rows):
                        A = (x * gram * y.T)[0] / 2
                        C = (x * act * gram * y.T)[0]                       # = e A - 3 B
                        H[i, j] = A + (e * A - C) / 3 * s
                assert sp.simplify(H - H.H) == sp.zeros(len(rows))
                d = sp.nsimplify(sp.expand(H.det(method="berkowitz")))
                line += f"; hermitian rank {len(rows)}, determinant {sp.simplify(d)}"
                if len(rows) == 4:
                    line += f", split (two null complex directions): {norm_from_eisenstein(d)}"
            print(line)


def affine(roots, tries, rng):
    """A set of roots with pairwise products <= 0 and a positive relation (an affine diagram), or None."""
    import numpy as np
    G = np.round(roots @ roots.T).astype(int)
    for _ in range(tries):
        s = []
        for i in rng.sample(range(len(roots)), len(roots)):
            if all(G[i, j] <= 0 for j in s):
                s.append(i)
                w, u = np.linalg.eigh(G[np.ix_(s, s)].astype(float))
                if w[0] < 1e-9:
                    c = u[:, 0] / u[np.abs(u[:, 0]).argmax(), 0]
                    k = np.flatnonzero(np.abs(c) > 1e-6)
                    assert (c[k] > 0).all()
                    c = c[k] / c[k].min()
                    assert np.abs(c @ roots[np.array(s)[k]]).max() < 1e-6
                    return np.round(c).astype(int).tolist()
    return None


def triples(roots):
    """Largest number of mutually orthogonal triples a + b + c = 0 inside the set: commuting flat directions."""
    import numpy as np
    G = np.round(roots @ roots.T).astype(int)
    n = len(roots)
    t = [(i, j, k) for i in range(n) for j in range(i) for k in range(j) if G[i, j] == G[i, k] == G[j, k] == -1]
    ok = [[not G[np.ix_(a, b)].any() for b in t] for a in t]

    def grow(c):
        return 1 + max((grow([j for j in c if j > i and ok[i][j]]) for i in c), default=-1)
    return grow(range(len(t)))


def right_plane():
    """Gram matrix of the plane of the right E6 where the turn (1/6, 1/6, 1/3) has order three."""
    import sympy as sp
    C = 2 * sp.eye(6)
    for i, j in ((0, 1), (1, 2), (2, 3), (3, 4), (2, 5)):
        C[i, j] = C[j, i] = -1
    x = sp.symbols("x")
    goal = sp.Poly((x**2 - x + 1)**2 * (x**2 + x + 1), x)
    rng = random.Random(1)
    while True:
        w = sp.eye(6)
        for _ in range(12):
            i = rng.randrange(6)
            r = sp.eye(6)
            r[:, i] -= C[:, i]                                               # rows are roots: a_j -> a_j - (a_j, a_i) a_i
            w = w * r
        if w.charpoly(x) == goal:
            K = sp.Matrix.hstack(*(w**2 + w + sp.eye(6)).T.nullspace()).T
            K = sp.diag(*[sp.ilcm(*[y.q for y in K[i, :]]) for i in range(2)]) * K
            K = sp.diag(*[sp.Rational(1, sp.igcd(*K[i, :])) for i in range(2)]) * K
            return K * C * K.T


def labs():
    import numpy as np
    import sixth_lattices_engine as Q
    from nosusy_e6_engine import comp, vec
    from scipy.optimize import linprog
    print("right plane 1/3, Gram", right_plane().tolist())
    E6, D4, A4 = "E6E6E6A2A2", "D4^5", "A4^5"
    for name, lat, V in [("M30", E6, (0, 23, 37, 3, 15)), ("M31", E6, (0, 18, 23, 8, 15)), ("M36", D4, (17, 0, 9, 54, 26, 1)), ("M43", D4, (18, 0, 52, 34, 51, 2)),
                         ("M44", D4, (17, 0, 43, 23, 72, 3)), ("M41", A4, (10, 0, 108, 24, 162, 1)), ("M42", A4, (15, 0, 175, 112, 102, 6))]:
        L = Q.E.Left(lat)
        x = vec(L, V)
        r = np.vstack([np.pad(comp(t)[0].reshape(-1, L.dim[c]), ((0, 0), (L.off[c], L.off[-1] - L.off[c + 1]))) for c, t in enumerate(L.types)])
        q = np.round(6 * r @ x).astype(int) % 6
        assert np.abs(6 * r @ x - np.round(6 * r @ x)).max() < 1e-6
        line = f"{name}: roots {len(r)}, unbroken {(q == 0).sum()}"
        for plane, j in (("1/6 (two planes)", 1), ("1/3", 2)):
            s = r[q == j]
            cone = len(s) and linprog(np.zeros(len(s)), A_eq=np.vstack([s.T, np.ones(len(s))]), b_eq=np.r_[np.zeros(s.shape[1]), 1]).status == 0
            hit = affine(s, 3000, random.Random(1)) if cone else None
            line += f"; plane {plane}: {len(s)} fields per plane, flat {hit if hit else ('no' if not cone else 'undecided')}"
            if hit:
                line += f", orthogonal triples {triples(s)}"
        print(line)


if __name__ == "__main__":
    globals()[sys.argv[1]]()
