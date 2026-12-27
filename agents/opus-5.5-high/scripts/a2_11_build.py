# ruff: noqa: E501
r"""The literal 2.3.6 block permutation on A2^11 (and 1.2.3.6 on A2^12) as a string model (task a2-11-build).

L = A2^n (n = 11: D = 4; n = 12: D = 2) glued by a ternary self-orthogonal code C without words of
weight 3, invariant under the block permutation sigma with cycles 2, 3, 6 (and one fixed block for
n = 12).  Right lattice A2^m (m = 3, 2).  Gamma = {(x, y) in L* + (A2^m)*: phi[x] = [y]} with phi an
isometry of the glue groups; g = (sigma, rho) keeps Gamma iff phi sigma = rho phi on the glue group.

  glue [N]           all invariant codes (exhaustive), the action of sigma on C_perp / C, the classes
                     of codes under the centraliser of sigma, and which right twists admit a gluing
  model CODE RIGHT   lattice, lift, closure, spectrum, tachyons, anomalies of one model
                     (RIGHT: one of the keys of RIGHTS), written to OUT/model_CODE_RIGHT.pkl
Coordinates of Gamma x Q: simple-root coordinates of the n left blocks, then of the m right blocks.
Engine: strings4d.front_a3.Orbifold (R1120) with the lift characters of strings4d.front_a29 (R2242).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE glue | model CODE RIGHT [SHIFT]
"""

import itertools
import pickle
import sys
import time
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import a2cubed_lattices as al
import d4_left_order6 as d4
import numpy as np
import sympy as sp

from strings4d import front_a3 as fa
from strings4d import front_a29 as f29

TMP = Path("/tmp/a2-11-build")
A2 = sp.Matrix([[2, -1], [-1, 2]])
R60 = sp.Matrix([[1, 1], [-1, 0]])  # rows = images of the simple roots; R60^2 = Coxeter element
R120, R180, ONE = R60**2, -sp.eye(2), sp.eye(2)
OMEGA = [sp.Rational(2, 3), sp.Rational(1, 3)]  # class 1 of A2* / A2 in simple-root coordinates
CYCLES = {11: (2, 3, 6), 12: (1, 2, 3, 6)}
LEFT = (Fr(1, 2), Fr(1, 3), Fr(1, 3), Fr(1, 6), Fr(1, 6), Fr(1, 3), Fr(1, 3), Fr(1, 2))
# right twists: (blocks of the right action, eigen-angles, fermion twist, action on the glue group)
# 'P' = planes 2 and 3 exchanged and each turned by 60 degrees (eigen-angles 1/6 and 2/3)
RIGHTS = {
    "Z6II-planes": ((R60, R120, R180), (Fr(1, 6), Fr(1, 3), Fr(1, 2)), (0, Fr(1, 6), Fr(1, 3), Fr(-1, 2))),
    "Z6I-planes": ((R60, R60, R120), (Fr(1, 6), Fr(1, 6), Fr(1, 3)), (0, Fr(1, 6), Fr(1, 6), Fr(-1, 3))),
    "Z3": ((R120, R120, R120), (Fr(1, 3),) * 3, (0, Fr(1, 3), Fr(1, 3), Fr(-2, 3))),
    "Z3-N2": ((R120, R120**2, ONE), (Fr(1, 3), Fr(1, 3), Fr(0)), (0, Fr(1, 3), Fr(-1, 3), 0)),
    "none": ((ONE, ONE, ONE), (Fr(0),) * 3, (0, 0, 0, 0)),
    "Z6I-swap": ((R60, "P"), (Fr(1, 6), Fr(1, 6), Fr(1, 3)), (0, Fr(1, 6), Fr(1, 6), Fr(-1, 3))),
    "Z6II-swap": ((R180, "P"), (Fr(1, 2), Fr(1, 6), Fr(1, 3)), (0, Fr(1, 6), Fr(1, 3), Fr(-1, 2))),
}


def perm(n):
    """pi: block i goes to block pi[i]."""
    pi, at = list(range(n)), 0
    for c in CYCLES[n]:
        for k in range(c):
            pi[at + k] = at + (k + 1) % c
        at += c
    return pi


def act(words, pi):
    im = np.zeros_like(words)
    im[..., pi] = words
    return im


def all_codes(n=11):
    f = TMP / f"codes{n}.pkl"
    if f.exists():
        return pickle.loads(f.read_bytes())
    assert n == 11, "the exhaustive search is only affordable for n = 11"
    ht = tuple(("2", c, 1) for c in CYCLES[n])
    assert d4.signed_perm("2" * n, ht)[0] == perm(n)
    codes, how = d4._invariant_codes("2" * n, 14 - n, ht, cap=2000000, want=10**6, tries=0)
    assert how == "exhaustive"
    TMP.mkdir(exist_ok=True)
    f.write_bytes(pickle.dumps(codes))
    return codes


def span(gens, n):
    if not len(gens):
        return {(0,) * n}
    return {tuple(x) for x in al.span3([list(v) for v in gens]).tolist()}


def frame(code):
    """Orthonormal representatives e_1..e_m of C_perp / C (e_i . e_j = delta_ij mod 3, weight 1 mod 3
    so that the norm matches a minimal weight of a right plane) and the matrix of sigma on them
    (rows = images, entries in {-1, 0, 1}); the frame is chosen so that the matrix is the identity or
    e1 -> -e1, e2 -> -e3, e3 -> -e2 when possible."""
    code = np.array(code, int)
    n = code.shape[1]
    m = n - 2 * len(code)
    pi = perm(n)
    words = span(code, n)
    perp, _ = al.null3(code, n)
    cos = {}
    for v in al.span3([list(v) for v in perp]).tolist():
        key = min(tuple((np.array(v) + np.array(c)) % 3) for c in words)
        cos.setdefault(key, np.array(key))
    assert len(cos) == 3**m
    unit = [v for v in cos.values() if int(v @ v) % 3 == 1]
    best = None
    for es in itertools.permutations(unit, m):
        e = np.array(es)
        if not np.array_equal(e @ e.T % 3, np.eye(m, dtype=int)):
            continue
        mat = act(e, pi) @ e.T % 3
        mat = np.where(mat == 2, -1, mat)
        chk = (mat @ e - act(e, pi)) % 3  # the image is the combination, modulo the code
        assert all(tuple(r) in words for r in chk)
        if best is None:
            best = (e, mat)
        if np.array_equal(mat, np.eye(m, dtype=int)) or (
            m == 3 and mat.tolist() == [[-1, 0, 0], [0, 0, -1], [0, -1, 0]]
        ):
            return e, mat
    return best


def glue_type(mat):
    m = np.array(mat)
    if np.array_equal(m, np.eye(len(m), dtype=int)):
        return "identity"
    p = np.abs(m)
    fixed = int(np.trace(p))
    return f"signed permutation, {fixed} fixed directions, trace {int(np.trace(m))}, order {order(m)}"


def order(m):
    x, k = m.copy(), 1
    while not np.array_equal(x, np.eye(len(m), dtype=int)):
        x, k = x @ m, k + 1
    return k


def right_glue(right):
    """Matrix of the right twist on the glue group of A2^3 (rows = images of the classes)."""
    blocks = RIGHTS[right][0]
    if blocks[-1] == "P":
        return np.array([[-1, 0, 0], [0, 0, -1], [0, -1, 0]])
    return np.diag([1 if b in (R120, R120**2, ONE) else -1 for b in blocks])


def centraliser_classes(codes, n=11):
    """Classes of codes under the signed permutations that commute with sigma (powers of each cycle
    and one sign per cycle)."""
    cyc, at = [], 0
    for c in CYCLES[n]:
        cyc.append(list(range(at, at + c)))
        at += c
    keys = [frozenset(span(c, n)) for c in codes]
    index = {k: i for i, k in enumerate(keys)}
    seen, classes = set(), []
    for i, c in enumerate(codes):
        if i in seen:
            continue
        cl = set()
        for pw in itertools.product(*[range(len(c_)) for c_ in cyc]):
            for sg in itertools.product((1, 2), repeat=len(cyc)):
                im = np.zeros_like(np.array(c))
                for c_, k, s in zip(cyc, pw, sg, strict=True):
                    for j, b in enumerate(c_):
                        im[:, c_[(j + k) % len(c_)]] = np.array(c)[:, b] * s % 3
                cl.add(index[frozenset(span(im, n))])
        seen |= cl
        classes.append(sorted(cl))
    return classes


# ---------------------------------------------------------------------- the lattice and the model
def gamma(code, right):
    """(basis of Gamma (rows, rational), ambient left Gram, right Gram, ambient action) or None when
    the gluing is not invariant."""
    code = np.array(code, int)
    n = code.shape[1]
    m = n - 2 * len(code)
    e, mat = frame(code)
    blocks = RIGHTS[right][0]
    if m == 2:
        blocks = blocks[:2] if blocks[-1] != "P" else None
    if blocks is None:
        return None
    rg = right_glue(right)[:m, :m]
    if not np.array_equal(mat, rg):
        return None
    dim = 2 * (n + m)
    rows = [list(r) for r in sp.eye(dim).tolist()]
    for w in code:
        rows.append(sum(([int(c) * x for x in OMEGA] for c in w), []) + [0] * (2 * m))
    for j in range(m):
        rows.append(sum(([int(c) * x for x in OMEGA] for c in e[j]), [])
                    + sum(([x if k == j else 0 for x in OMEGA] for k in range(m)), []))
    basis = sp.Matrix(al.lattice_basis(np.array(sp.Matrix(rows) * 3).astype(object)).tolist()) / 3
    assert basis.shape == (dim, dim)
    gl = sp.diag(*([A2] * n), sp.zeros(2 * m, 2 * m))
    gr = sp.diag(sp.zeros(2 * n, 2 * n), *([A2] * m))
    amb = sp.zeros(dim, dim)
    for i, j in enumerate(perm(n)):
        amb[2 * i : 2 * i + 2, 2 * j : 2 * j + 2] = ONE
    o = 2 * n
    if blocks[-1] == "P":
        amb[o : o + 2, o : o + 2] = blocks[0]
        amb[o + 2 : o + 4, o + 4 : o + 6] = R60
        amb[o + 4 : o + 6, o + 2 : o + 4] = R60
    else:
        for k, b in enumerate(blocks):
            amb[o + 2 * k : o + 2 * k + 2, o + 2 * k : o + 2 * k + 2] = b
    return basis, gl, gr, amb


def orbifold(code, right, name=""):
    """The unshifted fa.Orbifold, or a string saying why there is none."""
    got = gamma(code, right)
    if got is None:
        return "no invariant gluing"
    basis, gl, gr, amb = got
    gram = basis * (gl - gr) * basis.T
    assert all(x.is_integer for x in gram) and all(gram[i, i] % 2 == 0 for i in range(gram.rows))
    assert abs(gram.det()) == 1, "Gamma is not self-dual"
    action = basis * amb * basis.inv()
    if not all(x.is_integer for x in action):
        return "g does not keep Gamma"
    _, ang, v = RIGHTS[right]
    assert len(code[0]) == 11, "the engine is the four-dimensional one"
    orb = fa.Orbifold(6, basis * gl * basis.T, basis * gr * basis.T, action, [Fr(0)] * gram.rows,
                      LEFT, ang, v, name=name or right)
    orb.ambient = basis
    return orb


def with_lift(orb, mu=None):
    """The model with the standard lift made of order 6: shift lam / 12 when p . g^3 p is odd
    somewhere (R2242), plus mu / 6 (mu in I coordinates), and the lift characters."""
    m, lam = f29.lift_obstruction(orb)
    h = [x / 12 for x in lam]
    if mu is not None:
        add = sp.Matrix([list(mu)]) * orb.I.basis
        h = [a + Fr(int(b), 6) for a, b in zip(h, add, strict=True)]
    out = fa.Orbifold(6, orb.gram_l, orb.gram_r, orb.A, h, orb.phiL, orb.phiR, orb.v, name=orb.name)
    chars = f29.lift_characters(out)
    out.lift_z = {d: [Fr(v, 2) for v in vals] for d, vals in chars.items() if any(vals)}
    out.ambient = orb.ambient
    return out, m


def cmd_glue():
    codes = all_codes()
    print(len(codes), "invariant codes (exhaustive)")
    cls = centraliser_classes(codes)
    print("classes under the centraliser of sigma:", cls)
    for i, c in enumerate(codes):
        e, mat = frame(c)
        ok = [r for r in RIGHTS if np.array_equal(mat, right_glue(r))]
        wt = Counter(int((np.array(w) != 0).sum()) for w in span(c, 11))
        print(i, glue_type(mat), mat.tolist(), "right twists with a gluing:", ok, dict(sorted(wt.items())))
        print("   code", np.array(c).tolist(), "frame", e.tolist())


def main():
    if sys.argv[1] == "glue":
        cmd_glue()
    elif sys.argv[1] == "model":
        import a2_11_spectrum as sx

        sx.run(int(sys.argv[2]), sys.argv[3], sys.argv[4] if len(sys.argv) > 4 else None)


if __name__ == "__main__":
    t0 = time.time()
    main()
    print(f"[{time.time() - t0:.0f} s]")
