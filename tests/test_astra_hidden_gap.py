import numpy as np
import sympy as sp
from agents.astra.scripts.chiral_gap import costs, observed, system
from agents.astra.scripts.hidden_gap import WITNESSES, S, V, h, rr, solve


def test_singlet_inputs():
    eight = system(2, spectral=False)
    four = system(2, 4, spectral=False)
    for x in WITNESSES:
        assert sum(abs(t) * c for t, c in zip(x, costs(2), strict=True)) == 116
        assert min(observed(2, x)) >= 3
        assert not any(eight.col_join(four) * sp.Matrix(x))
        assert any(system(2) * sp.Matrix(x))
    assert not V[h > 1].any()
    assert len(rr) == 66 and sum(h <= 1) == 34
    assert np.max(abs(S @ S + np.eye(len(rr)))) < 1e-12
    st = S @ np.diag(np.exp(2j * np.pi * (97 / 240 - h)))
    assert np.max(abs(st @ st @ st + np.eye(len(rr)))) < 1e-12


def test_two_hidden_extensions():
    inside, outside, errors, polar = solve(9)
    assert max(inside, outside) < 1e-10
    assert np.all(errors < [1e-8, 1e-7, 1e-5])
    assert polar.tolist() == [[-2, 1, -2, 2, 2, 2, 4, -4, 0, 8], [2, -1, 2, 1, -2, -2, -4, 4, 0, 3]]


def test_hidden_singlet_identity():
    kernel = system(2, spectral=False).col_join(system(2, 4, False)).nullspace()
    assert len(kernel) == 3
    for v in kernel:
        q, u, d, lepton, e = observed(2, v)
        assert e == lepton and 9 * lepton == 10 * q + 4 * u - 7 * d
    assert 10 + 4 - 7 != 9
    from agents.astra.scripts.hidden_gap import height

    (orbit,) = [o for o in rr if (1, 0, 1, -5, 0) in o]
    assert orbit[1] == (0, 1, 1, 5, 4)
    assert height(orbit[1]) - height(orbit[0]) == 1


def test_three():
    from collections import Counter
    from math import comb

    from agents.astra.scripts.chiral_gap import column, moment, reps, weights
    from agents.astra.scripts.hidden_gap import three

    # Invariant under hidden sign changes and permutations. Check X1²,
    # X1⁴ and X1² X2² as well as the purely visible polynomial.
    pure, mixed, cross = Counter(), Counter(), Counter()
    em = Counter()
    size = 0
    singlets = Counter()
    norm = {(0, 0): 4, (0, 1): 4, (1, 1): 4, (2, 2): 4, (3, 3): 60}
    for o, x in zip(rr, three()[:, 0].tolist(), strict=True):
        if not x:
            continue
        p, q, a, y, m = o[0]
        rep = (p, q, a + 1, y)
        if not m:
            singlets[rep] += x
            singlets[q, p, a + 1, -y] -= x
        total = x * comb(4, m) * 2**m
        single = total * m // 4
        both = total * m * (m - 1) // 12
        size += abs(total) * len(weights(p, q)) * (a + 1)
        for key, value in column(2, rep, 8, False).items():
            if key[0] == "em":
                _, i, j, z = key
                # Orient complex colour consistently.
                if i < j:
                    i, j, z, value = j, i, -z, -value
                em[m, i, j, z] += x * value
            else:
                pure[key] += total * value
        for b, c in weights(p, q):
            for w in range(-a, a + 1, 2):
                v = b + c, c, w, y
                for key, val in moment(v, 3).items():
                    mixed[key] += (60 * single - 10 * total) * val
                for key, val in moment(v, 1).items():
                    for pair, t in norm.items():
                        mixed[tuple(sorted(key + pair))] -= 15 * t * single * val
                    # X1⁴ cancels identically since the hidden weights are 0, ±1.
                    cross[key] += (180 * both - 60 * single) * val
    assert size == 805
    assert observed(2, [singlets[r] for r in reps(2)]) == (3,) * 5
    assert not any(any(eq.values()) for eq in (pure, mixed, cross, em))
    inside, outside, errors, polar = solve(9, three())
    assert max(inside, outside) < 1e-10
    assert np.all(errors < [1e-8, 1e-6, 1e-5])
    assert polar.tolist() == [[5, -8, 4, -5, 32, -1, 8, 2, -1, -71]]


def test_fractional_bottleneck():
    from collections import Counter

    from agents.astra.scripts.hidden_gap import three

    blocks = Counter()
    for o, x in zip(rr, three()[:, 0].tolist(), strict=True):
        p, q, a, y, m = o[0]
        if x and p == q == 0 and m == 1:
            for w in range(-a, a + 1, 2):
                charge = (y + 3 * w) * (1 if x > 0 else -1)
                if abs(charge) == 9:
                    blocks[charge, a] += abs(x)
    # Twice weak spin a. A single Higgs changes a by one.
    assert blocks == {(9, 2): 4, (-9, 0): 3, (-9, 1): 1}
