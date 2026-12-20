"""Exact right local leading coefficients, using a common integer denominator."""

import subprocess
from fractions import Fraction as F
from itertools import combinations, product
from math import lcm

import sympy as sp
from opus_b46_su9_neutral_g5_local_pair import bubbles, geometry


def right_raw(engine, data, info, right, s, xyz, *, group=False, degree=4, count=163296):
    _, legs, pp, _, _ = data
    opts, C, K = right
    counts = tuple(int(-1 - sum(h[j] for _, _, h in legs)) for j in range(3))
    sc = lcm(*(x.denominator for p in pp for x in p))
    target = tuple(int(-sum(p[j] for p in pp) * sc) for j in range(6))
    order = sorted(range(18), key=lambda j: (len(opts[j]), j))
    lines = [" ".join(map(str, counts + target))]
    denom = 1
    for i in order:
        cs = []
        for a in range(len(opts[i])):
            u, v = sp.expand_complex(C[i, a]).as_real_imag()
            cs.append((F(u), F(sp.simplify(v / sp.sqrt(3)))))
        scale = lcm(*(v.denominator for row in cs for v in row))
        denom *= scale
        lines.append(str(len(opts[i])))
        for (j, r), (u, v) in zip(opts[i], cs, strict=True):
            key = tuple(int(j == k) for k in range(3)) + tuple(int(sc * x) for x in r)
            lines.append(" ".join(map(str, (*key, int(scale * u), int(scale * v)))))
    f = info["branch_indices"]
    for i, j in combinations(order, 2):
        lo, r = sorted((i, j))
        internal = lo in s and r in s
        delta = (
            xyz[lo] - xyz[r]
            if internal
            else (0 if lo in s else xyz[lo]) - (0 if r in s else xyz[r])
        )
        assert delta
        P = [
            K[lo, r, a, b] if i < j else K[lo, r, b, a]
            for a, b in product(range(len(opts[i])), range(len(opts[j])))
        ]
        e_min = min(0, min(e for _, e in P))
        denom *= abs(delta) ** (-e_min)
        for t, e in P:
            sign = -1 if delta < 0 and e % 2 else 1
            value = t * sign * abs(delta) ** (e - e_min)
            bit = 0
            if group and 11 in (lo, r):
                b = r if lo == 11 else lo
                if b in f:
                    assert e in (0, 1)
                    bit = e << f.index(b)
            line = f"{e if internal else 0} {value}"
            lines.append(f"{line} {bit}" if group else line)
    got = subprocess.run(
        [
            str(engine),
            "--degree",
            str(degree),
            "--count",
            str(count),
            *(["--group"] if group else []),
        ],
        input="\n".join(lines) + "\n",
        check=True,
        text=True,
        capture_output=True,
    )
    norm = F(1, denom)
    if group:
        rows = [tuple(map(int, row.split())) for row in got.stdout.splitlines()]
        assert sum(k for _, k, _, _ in rows) == count
        return {m: (norm * a, norm * b) for m, _, a, b in rows}
    return tuple(norm * int(a) for a in got.stdout.split())


def right_exact(engine, data, info, right, s, uv, original, *, group=False):
    xyz = geometry(s, uv, original)
    value = right_raw(engine, data, info, right, s, xyz, group=group)
    norm = F(1)
    cc, aa = bubbles(s)
    for i, j in combinations(sorted(s), 2):
        if not {cc, aa}.intersection((i, j)):
            continue
        v = F(info["right_base"][i][j])
        if aa in (i, j) and cc not in (i, j):
            v += F(1, 2)
        elif cc in (i, j) and aa not in (i, j):
            v += F(5, 6)
        assert v.denominator == 1
        factor = F(xyz[i] - xyz[j]) ** int(v)
        norm *= factor
    if group:
        assert all(m.bit_count() == 8 for m in value)
        return {m: tuple(norm * x for x in v) for m, v in value.items()}
    return tuple(norm * x for x in value)


def exterior_normalization(info, s, original):
    """Remaining ordinary factors at q=0 in the unmasked right polynomial."""
    active = set(info["ordinary_indices"][:4])
    branch = set(info["branch_indices"])
    la = dict(zip(info["ordinary_indices"], (F(5, 6), F(1, 2)) * 2 + (F(5, 6),) * 2, strict=True))
    out = F(1)
    for i, j in combinations(range(18), 2):
        if not active.intersection((i, j)) or (i in s and j in s):
            continue
        exponent = F(info["right_base"][i][j])
        if i in branch and j in la:
            exponent += la[j]
        elif j in branch and i in la:
            exponent += la[i]
        assert exponent.denominator == 1
        xi = 0 if i in s else original[i]
        xj = 0 if j in s else original[j]
        out *= F(xi - xj) ** int(exponent)
    return out
