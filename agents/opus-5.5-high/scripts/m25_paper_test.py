# ruff: noqa: E501
"""Focused checks of the task m25-paper.  Run: pytest -c /dev/null --rootdir . m25_paper_test.py"""
import mpmath as mp
import numpy as np
import pytest
from asym_planes2_tensors import EPS, C
from m25_paper_exact import refine
from m25_paper_masses import allowed_sources, numbers
from m25_paper_vacuum import KINDS, doublets, dW, second, seed, solution


@pytest.mark.parametrize("start", [seed, second])
def test_vacuum(start):
    """F = 0 for random coefficients, D = 0 for all generators, one light pair whose H_u is a point state in one copy."""
    _, _, x, err, _ = solution(start=start)
    rng = np.random.default_rng(1)
    assert err < 1e-12
    for _ in range(3):
        assert max(np.abs(v).max() for v in dW(x, rng.normal(size=7) + 1j * rng.normal(size=7)).values()) < 1e-15
        M = doublets(x, rng.uniform(.5, 2, 6))
        sv, vh = np.linalg.svd(M)[1:]
        assert (sv > 1e-5).sum() == 8 and sv[-1] < 1e-14 and abs(abs(vh[-1][6]) - 1) < 1e-10


def test_refined():
    assert all(mp.mpf(refine(s)["V_D = sum D^2 / 2"]) < mp.mpf(10)**-50 for s in (seed, second))


def test_gauge_invariance():
    """The contractions of the seven terms are invariant under all the generators, with the U(1) charges read from the string."""
    _, g, _, _, _ = solution()
    rng = np.random.default_rng(2)
    x = {k: rng.normal(size=v.shape) + 1j * rng.normal(size=v.shape) for k, v in seed().items()}
    f = dW(x, np.ones(7))
    for i in range(g.n):                                                # W invariant: sum_X dW/dX . delta X = 0
        d = g.move(x, np.eye(g.n)[i], None)
        assert abs(sum((f[a] * d[a]).sum() for a in f)) < 1e-9


def test_charges():
    """P has the charge of h D E v: every mass term of P comes with one of h."""
    from m25_paper_model import load
    s, _ = load(0)
    X, H = s.st["N"], s.st["H_u"]
    assert np.abs(H[0][1] - H[2][1] - X[10][1] - X[33][1] - X[26][1]).max() < 1e-6
    assert sum(len(list(v)) for v in KINDS.values()) == len(X)


def test_charm():
    """The source of P is proportional to be_0; with small vevs tan(theta) = sqrt(m_c/m_t)."""
    assert allowed_sources()[0] == [(i, i, i, 0) for i in range(3)]
    assert numbers(solution(start=second)[2])["m_c/m_t"] < 1e-12
    n = numbers(solution(start=second, be=(.1, 1., 1.2), size=1e-6)[2])
    assert abs(n["tan theta_23 (up)"] / n["m_c/m_t"]**.5 - 1) < .01 and n["m_u/m_t"] < 1e-5


def test_minimum_needs_two_copies():
    """phi along copy 0, ga in ONE copy other than k: the rank is at most 4 of 6."""
    rng, e = np.random.default_rng(3), np.eye(3)
    for k in range(3):
        for y in range(3):
            if y != k:
                de, be = rng.normal(size=3) * [0, 1, 1], rng.normal(size=3)
                M = np.block([[np.einsum("ahc,c", EPS, e[0]), np.einsum("pxay,x,y->ap", C, e[-k % 3], be)], [np.einsum("ibhy,i,y->bh", C, e[k], e[y]), np.einsum("pbxy,x,y->bp", C, de, e[y])]])
                assert np.linalg.matrix_rank(M, tol=1e-9) <= 4
