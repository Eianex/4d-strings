"""Numerical W18 crossed-pair contraction at fixed remaining positions.

The normalized left polynomial is reconstructed exactly over Q.
The right assignment sum, interpolation and final contraction are numerical.
The fixture is the projected kinematics of the checked physical 8a7f6b8 pin.
"""

import subprocess
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from json import loads
from math import lcm
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import sympy as sp
from opus_b46_su9_neutral_g5_cauchy_table import table
from opus_b46_su9_neutral_g5_left_pair import coefficients
from opus_b46_su9_neutral_g5_right import factors, opt_coeff


def _cv(x):
    return complex(x.evalf(30) if hasattr(x, "evalf") else x)


@lru_cache(maxsize=2)
def _frames(G):
    return opt_coeff(G)


def right_values(dat, positions, engine, mode=0, omit=(11, 15, 3), *, axial=None, workers=1):
    import subprocess

    _, legs, pp, G, roots = dat
    eps, cs = _frames(sp.ImmutableMatrix(G))
    opts, C, K = factors(legs, pp, G, roots, omit, eps, cs[mode])
    n = len(legs)
    if axial is not None:
        assert omit[:2] == (11, 15)
        assert len(axial) == 12 and len(set(axial)) == 12

        def slot_exp(i, a, c):
            return K[i, c, a, 0][1] if i < c else K[c, i, 0, a][1]

    sc = lcm(*(x.denominator for p in pp for x in p))
    target = tuple(int(-sum(p[j] for p in pp) * sc) for j in range(6))
    counts = tuple(int(-1 - sum(h[j] for g, u, h in legs)) for j in range(3))
    perm = sorted(range(n), key=lambda j: (len(opts[j]), j))
    lines = [str(n), " ".join(map(str, counts + target))]

    def zstr(z):
        return f"{z.real:.17g} {z.imag:.17g}"

    for i in perm:
        lines.append(str(len(opts[i])))
        for a, (j, r) in enumerate(opts[i]):
            inr = tuple(int(j == k) for k in range(3)) + tuple(int(sc * x) for x in r)
            line = " ".join(map(str, inr)) + " " + zstr(_cv(C[i, a]))
            if axial is not None:
                bit = 0
                if i not in (11, 15):
                    e = slot_exp(i, a, 11)
                    assert e == slot_exp(i, a, 15) and e in (0, 1)
                    if i in axial:
                        bit = e * (1 << axial.index(i))
                    else:
                        assert e == int(i in (16, 17))
                line += " " + str(bit)
            lines.append(line)
    ei = []
    for i, j in combinations(perm, 2):
        for a, b in product(range(len(opts[i])), range(len(opts[j]))):
            if i < j:
                s, e = K[i, j, a, b]
                ei.append((i, j, s, e))
            else:
                s, e = K[j, i, b, a]
                ei.append((j, i, s, e))
    if axial is not None:
        assert K[11, 15, 0, 0] == (1, 0)
        ei = [(i, j, 1, 0) if i in (11, 15) or j in (11, 15) else (i, j, s, e) for i, j, s, e in ei]
    header = "\n".join(lines) + "\n"
    blocks = ["\n".join(zstr(s * (pos[i] - pos[j]) ** e) for i, j, s, e in ei) for pos in positions]

    def evaluate(group):
        raw = subprocess.run(
            [str(engine)] + (["--axial"] if axial is not None else []),
            input=header + str(len(group)) + "\n" + "\n".join(group) + "\n",
            text=True,
            capture_output=True,
            check=True,
        ).stdout
        return [line.split() for line in raw.splitlines()]

    assert workers >= 1 and blocks
    size = (len(blocks) + workers - 1) // workers
    groups = [blocks[i : i + size] for i in range(0, len(blocks), size)]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        rows = [row for block in pool.map(evaluate, groups) for row in block]
    assert len(rows) == len(positions) and all(int(row[0]) == int(rows[0][0]) for row in rows)
    if omit == (11, 15, 3):
        assert int(rows[0][0]) == 3110400
    if axial is not None:
        out = []
        for row in rows:
            assert len(row) == 2 + 4 * int(row[1])
            values = {}
            count = 0
            for mask, n, re, im in zip(*(iter(row[2:]),) * 4, strict=True):
                key = int(mask)
                assert key.bit_count() == 8 and key not in values
                values[key] = complex(float(re), float(im))
                count += int(n)
            assert count == int(row[0])
            out.append(values)
        return out
    return np.array([complex(float(re), float(im)) for _, re, im in rows])


def inputs():
    path = Path(__file__).resolve().parents[1] / "data" / "opus_b46_su9_g5_pair_kinematics.json"
    d = loads(path.read_text())
    assert d["source"] == "8a7f6b8"
    pp = [tuple(map(F, a)) for a in d["momenta"]]
    legs = [(tuple(g), tuple(map(F, q)), tuple(map(F, h))) for g, q, h in d["legs"]]
    roots = [tuple(tuple(map(F, v)) for v in group) for group in d["currents"]]
    return (d["names"], legs, pp, sp.Matrix(d["gram"]), roots), d


def samples(f, o, r1, r2, na, nc):
    b = np.array([(2 * j - 11) / 20 for j in range(12)])
    z = [0.0, 0.0, 1.45, 1.9, -1.3, -1.6]
    sample = [
        (r1 * np.exp(2j * np.pi * j / na), r2 * np.exp(2j * np.pi * k / nc))
        for j in range(na)
        for k in range(nc)
    ]
    tests = [(0.95 + 0.13j, 0.72 - 0.29j), (-0.84 + 0.16j, 1.1 - 0.16j)]
    out = []
    for a, c in sample + tests:
        zz = z.copy()
        zz[0], zz[1] = c, a
        row = np.zeros(18, complex)
        row[o] = zz
        row[f] = b
        out.append(row)
    return out, tests


def coefficients_right(engine):
    dat, d = inputs()
    f, o = d["branch_indices"], d["ordinary_indices"]
    active = {o[0], o[1]}
    lam = {j: (F(1, 2) if i in (1, 3) else F(5, 6)) for i, j in enumerate(o)}
    pairs = []
    for i, j in combinations(range(18), 2):
        if not active.intersection((i, j)):
            continue
        w = -lam[i] if i in o and j in f else -lam[j] if j in o and i in f else 0
        exp = F(d["right_base"][i][j]) - w
        assert exp.denominator == 1
        if exp:
            pairs.append((i, j, int(exp)))
    grids = ((0.78, 1.04, 7, 11), (0.73, 1.00, 6, 10))
    pts = []
    for grid in grids:
        out, tests = samples(f, o, *grid)
        pts.extend(out)
    rr = right_values(dat, pts, engine)
    for i, j, e in pairs:
        rr *= np.array([(P[i] - P[j]) ** e for P in pts])
    out = []
    start = 0
    for r1, r2, na, nc in grids:
        m = na * nc
        vals = rr[start : start + m]
        check = rr[start + m : start + m + 2]
        start += m + 2
        Fourier = np.fft.fft2(vals.reshape(na, nc)) / m
        err = max(np.max(abs(Fourier[5:, :])), np.max(abs(Fourier[:, 9:]))) / np.max(abs(Fourier))
        coeff = Fourier[:5, :9] / (r1 ** np.arange(5)[:, None] * r2 ** np.arange(9)[None, :])
        samples_err = max(
            abs(np.polynomial.polynomial.polyval2d(x, y, coeff) - w) / abs(w)
            for (x, y), w in zip(tests, check, strict=True)
        )
        print("right degree excess and off-grid error", err, samples_err, flush=True)
        assert err < 1e-8 and samples_err < 1e-8
        out.append(coeff)
    ed = np.linalg.norm(out[0] - out[1]) / np.linalg.norm(out[0])
    assert ed < 1e-8
    print("relative coefficient discrepancy", ed, flush=True)
    return tuple(out)


def demo():
    source = Path(__file__).with_suffix(".cpp")
    with TemporaryDirectory() as td:
        engine = Path(td) / "right_pair"
        subprocess.run(
            ["g++", "-O3", "-std=c++17", "-Wall", "-Wextra", str(source), "-o", str(engine)],
            check=True,
        )
        sheets = coefficients_right(engine)
    L = np.array(
        [[float(F(int(v.numerator), int(v.denominator))) for v in row] for row in coefficients()]
    )
    B, *_ = table(np.array([(2 * j - 11) / 20 for j in range(12)]), 28, 8, 96)
    out = []
    for Q in sheets:
        weights = np.einsum("mn,pq,mnpq->mnpq", L, Q.conj(), B, optimize=True)
        out.append(np.sum(weights))
        print(
            "physical normalized conditional pairing",
            complex(out[-1]),
            "absolute term sum",
            np.sum(abs(weights)),
            flush=True,
        )
    assert abs(out[0] - out[1]) < 1e-7 * abs(out[0])


if __name__ == "__main__":
    demo()
