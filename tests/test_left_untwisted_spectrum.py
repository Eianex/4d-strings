"""R091. Continues astra's #130 while astra is offline (owner, 2026-12-15).

The left-untwisted completion of R085 (g = 1 on the left, a pure shift there, theta in
W(A2 + D4) on the right) beyond its visible charges: the full massless gauge group and the
chiral index with all 22 left charges, including the hidden ones. R088 found zero net quark
doublets in its visible SU(3) x SU(2)^2; here we look at what carries the chirality instead.
"""

from collections import Counter
from fractions import Fraction

import pytest
import sympy as sp

from strings4d.niemeier_e6 import E6_CARTAN, LEFT_FORM, OMEGA1
from strings4d.z6ii_anomaly import twisted_net, untwisted_net
from test_left_completion import PERM
from test_other_completions import ORDER_SIX, ORDER_THREE, glued
from test_power_completions import Shell, anomaly

TYPES = {(1, 2): "A1", (2, 6): "A2", (4, 24): "D4", (6, 72): "E6"}


def weyl_orbit_e6(weight):
    """W(E6) orbit of a weight given in root coordinates (pairing via the Cartan matrix)."""
    seen, todo = {tuple(weight)}, [sp.Matrix([list(weight)])]
    while todo:
        x = todo.pop()
        for i in range(6):
            a = sp.zeros(1, 6)
            a[i] = 1
            y = x-(x*E6_CARTAN*a.T)[0]*a
            if tuple(y) not in seen:
                seen.add(tuple(y))
                todo.append(y)
    return seen


def components(roots):
    """Simple components of a root system: (rank, number of roots) per connected block."""
    vecs = [sp.Matrix([list(r)]) for r in roots]
    left, out = set(range(len(vecs))), []
    while left:
        stack = [left.pop()]
        block = list(stack)
        while stack:
            j = stack.pop()
            for k in list(left):
                if (vecs[j]*LEFT_FORM*vecs[k].T)[0] != 0:
                    left.discard(k)
                    stack.append(k)
                    block.append(k)
        out.append(TYPES[sp.Matrix.vstack(*[vecs[j] for j in block]).rank(), len(block)])
    return sorted(out)


def shift(model, rep):
    m, b1, g1, _ = model
    target = sp.zeros(1, 30)
    target[0, 6:12] = sp.Matrix([rep])*PERM.T
    a = target*m.form*b1.T*g1.inv()
    assert a*b1 == target
    return tuple(int(v) for v in a)


@pytest.fixture(scope="module")
def model():
    return glued(None)


@pytest.fixture(scope="module")
def spectra(model):
    m, b1, g1, roots = model

    def left(_, a):
        return Shell(g1, {tuple([0]*g1.rows): 1}, [Fraction(int(t), 6) for t in a],
                     {1: g1.rows}, charge_matrix=g1)
    out = {}
    for rep in (ORDER_THREE, ORDER_SIX):
        a = shift(model, rep)
        tw = twisted_net(m, a, left)
        out[rep] = {0: untwisted_net(m, a, roots), 1: tw[1], 2: tw[2], 3: tw[3]}
    return out


def test_gauge_group(model):
    """Massless vectors: roots alpha orthogonal to F with alpha.h integral (no twisted
    vectors: theta has no fixed direction on the right). Copy 0 keeps D4 = E6 cap F^perp,
    copies 2 and 3 their full E6; the shift only touches the visible copy 1. Total rank 22,
    so there are no extra U(1)s beyond the visible ones."""
    m, b1, _, roots = model
    assert b1.rows == 22
    groups = {}
    for rep in (ORDER_THREE, ORDER_SIX):
        h = sp.Matrix([shift(model, rep)])*b1/6
        by_copy = {}
        for alpha, d in roots:
            assert d == 1                           # g = 1 on the left: no orbits
            phase = (h*m.form*sp.Matrix([list(alpha)+[0]*6]).T)[0]
            if phase.is_integer:
                copy = next(i//6 for i in range(24) if alpha[i])
                by_copy.setdefault(copy, []).append(alpha)
        groups[rep] = {c: components(r) for c, r in sorted(by_copy.items())}
    assert groups[ORDER_THREE] == {0: ["D4"], 1: ["A2", "A2", "A2"], 2: ["E6"], 3: ["E6"]}
    assert groups[ORDER_SIX] == {0: ["D4"], 1: ["A1", "A1", "A2"], 2: ["E6"], 3: ["E6"]}
    # Ranks: 4 + 6 + 6 + 6 = 22 (000240: SU(3)^3; 000123: SU(3) x SU(2)^2 x U(1)^2).


def test_all_charges_anomaly_and_hidden_chirality(model, spectra):
    """With all 22 charges the index is anomaly free up to the universal Green-Schwarz form
    (000240: no anomalous U(1); 000123: one). The hidden E6's see only 27-type states
    (norm 4/3); for 000123 the hidden E6 of copy 2 carries 6 net 27 and that of copy 3
    6 net 27b (2 from the 1/6 sector, 4 from the 1/3 sector), for 000240 none."""
    _, b1, g1, _ = model
    gi = g1.inv()
    w27 = weyl_orbit_e6(list(OMEGA1))
    assert len(w27) == 27
    w27b = {tuple(-v for v in w) for w in w27}
    expected_l = {ORDER_THREE: True, ORDER_SIX: False}
    nets = {}
    for rep, sectors in spectra.items():
        total = Counter()
        count = {c: Counter() for c in (2, 3)}
        for k, src in sectors.items():
            for q, n in src.items():
                if abs(n) < 1e-9:
                    continue
                n = sp.Rational(round(2*n), 2)
                total[q] += n
                full = (sp.Matrix([q])*gi*b1)[0, :24]
                for c in (2, 3):
                    lam = tuple(full[6*c+j] for j in range(6))
                    if lam in w27:
                        count[c][k] += n
                    elif tuple(-v for v in lam) in w27:
                        count[c][k] -= n
                    else:
                        assert not any(lam) or lam in w27b
        lin, gs = anomaly(total, g1)
        assert gs == 0 and (lin == 0) == expected_l[rep]
        nets[rep] = {c: {k: v/27 for k, v in cnt.items() if v} for c, cnt in count.items()}
    assert nets[ORDER_THREE] == {2: {}, 3: {}}
    # Net 27 minus 27b, read as in R088 (one representative per conjugate pair).
    assert nets[ORDER_SIX] == {2: {1: 2, 2: 4}, 3: {1: -2, 2: -4}}
