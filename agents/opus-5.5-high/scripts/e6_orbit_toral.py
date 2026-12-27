"""Rank-14 Cartan, gauge algebra and charged matter of the seven transposition orbits (R6024).

dot's method (agents/dot/scripts/opus_e6_toral_hypercharge.py): on the left, the twist is a product
of Coxeter elements of orthogonal A2 root pairs times a rest R that fixes them (blocks 0 and 1) or
exchanges two of them (the swapped pair). Each Coxeter element is conjugate to a shift (sum of the
two roots)/3, or /6 on an exchanged pair. The orbifold (R, shift) has the same spectrum and shows
all the gauge charges. The spectrum is compared, sector by sector, with the original one after
projecting the charges. The weights of all left-handed states of the first chiral shift go to
data/e6_orbit_states.json. The sign characters use dot's `lifts` (agents/dot/scripts).
Run: PYTHONPATH=src python agents/opus-5.5-high/scripts/e6_orbit_toral.py [--write] [orbit ...]
"""

import itertools
import json
import sys
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import e6_orbit_spectra as es
import sympy as sp

from strings4d import front_a3 as fa
from strings4d import front_b25 as f25
from strings4d.leech import short_vectors_exact

sys.path.append(str(Path(__file__).resolve().parents[2] / "dot/scripts"))
from opus_two_codes_ternary_cycle import lifts  # noqa: E402
from opus_two_codes_ternary_levels import twist_data  # noqa: E402

OUT = es.DATA.with_name("e6_orbit_states.json")
E6 = sp.eye(6)


def reflection(g, r):
    return E6 - g * r.T * r


def fixed(x):
    return len((x - E6).nullspace())


def peel(m, j, w, target):
    """(A2 roots fixed by the rest, A2 roots exchanged by the rest) of the twist w of block j."""
    at = slice(6 * j, 6 * j + 6)
    g = m.form[at, at]
    roots = [r for r in (sp.Matrix([v]) for v in short_vectors_exact(g.tolist(), 2))
             if (r * g * r.T)[0] == 2
             and not any((k[:, at] * g * r.T)[0] for k in (m.ku, m.kw))]
    found, cur = [], w

    def pairs():
        for a, b in itertools.permutations(roots, 2):
            if (a * g * b.T)[0] == -1 and not any((x * g * y.T)[0] for x in (a, b) for y in found):
                u = reflection(g, a) * reflection(g, b)
                yield a, b, u, u.inv() * cur

    while fixed(cur) < target:
        for a, b, u, c in pairs():
            if (fixed(c) == fixed(cur) + 2 and a * c == a and b * c == b and u * c == c * u
                    and all(y * c == y for y in found)):
                found, cur = [*found, a, b], c
                break
        else:
            break
    if fixed(cur) == target:
        return found, []
    for a, b, u, c in pairs():
        if any((x * g * (y * cur).T)[0] for x, y in ((a, a), (a, b), (b, a))):
            continue
        if (a * u == a * cur**2 and b * u == b * cur**2 and fixed(c) == target
                and a * c * c == a and b * c * c == b):
            return found, [a, b]
    raise AssertionError(j)


def toralise(m):
    """(rest R, shift, left twist angles) equivalent to the twist of the glued model m."""
    n, el = 28, m.element
    gram, twist, one = m.gram, m.action_in_basis(1), sp.eye(28)
    low = sp.Matrix(n, n, lambda i, j: gram[i, j] if i > j else gram[i, i] / 2 if i == j else 0)
    conv = m.form * m.coords.T * gram.inv()
    single, double = [], []
    for j, w, target in ((0, el[:6, :6], 6), (1, el[6:12, 6:12], 4),
                         (2, (el**2)[12:18, 12:18], 6)):
        for k, part in enumerate(peel(m, j, w, target)):
            for r in part:
                x = sp.zeros(1, 30)
                x[:, 6 * j:6 * j + 6] = r
                (double if k or j == 2 else single).append(x * conv)
    axes = single + double
    refl = [one - gram * r.T * r for r in axes]
    u = one
    for t in refl:
        u = u * t
    rest = u.inv() * twist
    assert rest**6 == one and all(x.q == 1 for r in axes for x in r)
    assert all(r * rest == r for r in single) and all(r * rest**2 == r for r in double)

    def cocycle(x):
        return ((x * low * x.T - low).applyfunc(lambda t: int(t) % 2), lifts(gram, x, one)[0])

    def quad(data, r):
        d, line = data
        return (sum(x * y for x, y in zip(line, r, strict=True))
                + sum(d[i, j] * r[i] * r[j] for i in range(n) for j in range(i + 1, n) if d[i, j]))

    full, part = cocycle(twist), cocycle(rest)

    def sign(r):
        s, v = quad(full, r) - quad(part, r * u), r
        for a, t in zip(axes, refl, strict=True):
            s -= (v * gram * a.T)[0] * (a * low * v.T)[0]
            v = v * t
        return s % 2

    line = sp.Matrix([[sign(one.row(i)) for i in range(n)]])
    assert all(sign(one.row(i) + one.row(j)) == (line[i] + line[j]) % 2
               for i in range(n) for j in range(i + 1, n))          # the difference is a character
    span = sp.Matrix.vstack(*single, *double, *(r * rest for r in double))
    proj = gram * span.T * (span * gram * span.T).inv() * span
    average = sum((rest**i for i in range(6)), sp.zeros(n)) / 6
    zero = sp.zeros(1, n)
    shift = (line * gram.inv() / 2 * (one - proj) * average + sum(single, zero) / 3
             + sum((r + r * rest for r in double), zero) / 6)
    assert shift * rest == shift and all(x.q == 1 for x in 6 * shift)
    assert not any((shift * m.coords)[:, 24:])                      # purely left-moving
    real = Counter(twist_data(rest)) - Counter(twist_data(m.theta))
    angles = [Fr(int(t.p), int(t.q)) for t, k in sorted(real.items()) if 0 < t < sp.S.Half
              for _ in range(k)] + [Fr(1, 2)] * (real.get(sp.S.Half, 0) // 2)
    return rest, shift, angles


def spectrum(m, toral, a):
    """(spectrum in the full Cartan, gram of its charge lattice) for the chiral shift a."""
    rest, shift, angles = toral
    old = f25.orbifold(m, a, "Z6-II")
    new = fa.Orbifold(6, old.gram_l, old.gram_r, rest, [0] * 28, angles, old.phiR, old.v)
    new.h = [Fr(int(x.p), int(x.q)) for x in sp.Matrix([old.h]) + shift]
    spec, ref = fa.spectrum(new), fa.spectrum(old)
    assert new.I.r == 14 and fa.supersymmetries(new, spec) == 1 and f25.anomaly_free(spec)
    gram = sp.Matrix(new.I.G.tolist())
    down = old.I.basis * m.gram * new.I.basis.T * gram.inv()
    assert down * new.I.basis == old.I.basis
    for k in spec:
        x, y = Counter(), Counter()
        for (q, r, _), c in spec[k].items():
            x[tuple(sp.Matrix([q]) * down.T), r] += c
        for (q, r, _), c in ref[k].items():
            y[tuple(map(sp.Rational, q)), r] += c
        assert x == y, k
    return spec, gram.inv()


def simple_roots(spec, gi):
    """Simple roots of each simple factor (larger factors first)."""
    vec = {tuple(map(sp.Rational, q)) for v in fa.gauge_bosons(spec).values() for q, _ in v}
    left, out = {q for q in vec if any(q)}, []

    def ip(x, y):
        return (sp.Matrix([x]) * gi * sp.Matrix([y]).T)[0]

    while left:
        g = [left.pop()]
        for x in g:
            near = {y for y in left if ip(x, y) != 0}
            left -= near
            g += near
        pos = [r for r in g if r > tuple(-x for x in r)]
        simple = [r for r in pos
                  if not any(tuple(x - y for x, y in zip(r, s, strict=True)) in pos for s in pos)]
        out.append((-len(g), str(max(g)), simple, sp.Integer(2) / max(ip(x, x) for x in g)))
    return [(s, level) for _, _, s, level in sorted(out, key=lambda t: t[:2])]


def table(spec, gi):
    """Ranks, levels, u(1) Gram matrix and left-handed states [Dynkin labels, charges, number]."""
    factors = simple_roots(spec, gi)
    simple = sp.Matrix([s for f, _ in factors for s in f])
    dual = sp.Matrix([row * 2 / (row * gi * row.T)[0]
                      for row in (simple.row(i) for i in range(simple.rows))]) * gi
    axes = sp.Matrix.hstack(*(simple * gi).nullspace()).T
    u1, norm = axes * gi, axes * gi * axes.T
    out = Counter()
    for v in spec.values():
        for (q, r, _), c in v.items():
            if r[0] == -Fr(1, 2):
                x = sp.Matrix([list(map(sp.Rational, q))]).T
                out[tuple(map(int, dual * x)), tuple(map(str, u1 * x))] += c
    return {"ranks": [len(f) for f, _ in factors], "levels": [int(k) for _, k in factors],
            "u1_gram": [[str(x) for x in norm.row(i)] for i in range(norm.rows)],
            "states": [[list(a), list(b), n] for (a, b), n in sorted(out.items())]}


def main(args):
    which, out = [int(x) for x in args if x != "--write"], {}
    for i, rec in enumerate(json.loads(es.DATA.read_text())):
        if which and i not in which:
            continue
        m = es.model(rec)
        spec, gi = spectrum(m, toralise(m), next(iter(f25.chiral_shifts(m).values())))
        t = out[f"orbit {i}, first shift"] = table(spec, gi)
        names = Counter(f"SU({r + 1})_{k}" for r, k in zip(t["ranks"], t["levels"], strict=True))
        print(f"orbit {i}: {dict(names)} x U(1)^{14 - sum(t['ranks'])}, left-handed Weyl states",
              sum(s[2] for s in t["states"]), "(original spectrum recovered)", flush=True)
    if "--write" in args:
        OUT.write_text(json.dumps(out))


if __name__ == "__main__":
    main(sys.argv[1:])
