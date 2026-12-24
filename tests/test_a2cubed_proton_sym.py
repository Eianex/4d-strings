# ruff: noqa: E501
"""Vectorised filter of a2cubed_proton_sym.py against the plain test, on random charges and on the known symmetries."""

import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/scripts"
sys.path.insert(0, str(SCRIPTS))
sys.path += [str(p) for p in SCRIPTS.parents[2].glob("local/x/agents/opus-5.5-high/scripts")]
pytest.importorskip("a2cubed_check_models", reason="needs the engine of branch local-a2cubed-check")
pytest.importorskip("a2cubed_rank_fields", reason="needs branch local-a2cubed-rank")
import a2cubed_proton_sym as ps  # noqa: E402

TYPES = (ps.Q, ps.U, ps.D, ps.E, ps.L, ps.HU)


def fake(phases, w, n):
    """A model whose only label is one phase mod n."""
    g = ps.Group.__new__(ps.Group)
    g.f, g.eat, g.eat_type, g.div = None, np.zeros((0, 1), object), [], [n]
    g.type = [t for t in TYPES for _ in phases[t]]
    g.co = np.array([[p] for t in TYPES for p in phases[t]], dtype=object)
    g.w, g.set = np.array([w], dtype=object), {}
    for i, t in enumerate(g.type):
        g.set.setdefault(t, []).append(i)
    return g


def mssm(q, u, d, l, e, hu, hd):  # noqa: E741
    return {ps.Q: [q] * 3, ps.U: [u] * 3, ps.D: [d] * 3, ps.L: [l] * 3 + [hd], ps.E: [e] * 3, ps.HU: [hu]}


@pytest.mark.parametrize(("ph", "w", "n", "want"), [
    (mssm(0, 1, 1, 0, 1, 1, 1), 0, 2, "parity3"),                 # matter parity
    (mssm(0, 2, 1, 2, 2, 1, 2), 0, 3, "B"),                       # baryon triality
    (mssm(0, 5, 1, 4, 3, 1, 5), 0, 6, "A"),                       # proton hexality
    (mssm(1, 1, 1, 1, 1, 0, 0), 2, 4, "A"),                       # the R symmetry of order 4
])
def test_known(ph, w, n, want):
    assert ps.best(fake(ph, w, n).test([(np.array([1]), n)])) == want


@pytest.mark.parametrize("n", [2, 3, 4])
def test_filter(n):
    rng, seen = np.random.default_rng(n), Counter()
    for k in range(4000):
        one = k % 2
        ph = {t: (np.repeat(rng.integers(n), 3) if one and rng.random() < 0.7 else rng.integers(n, size=3)).tolist()
              for t in TYPES}
        nh = 1 + k % 3
        ph[ps.HU] = rng.integers(n, size=nh).tolist()
        w = int(rng.integers(n))
        ph[ps.L] += [int((w - h) % n) if rng.random() < 0.8 else int(rng.integers(n)) for h in ph[ps.HU]]
        g = fake(ph, w, n)
        if g.light([(np.array([1]), n)]) is None:
            continue
        good = ps.ORDER.index(ps.best(g.test([(np.array([1]), n)]))) < 4
        c = {t: np.bincount(ph[t], minlength=n)[None] for t in TYPES}
        j = (w - np.arange(n)) % n
        hu = c[ps.HU] - np.minimum(c[ps.HU], c[ps.L][:, j])
        lep = c[ps.L] - np.minimum(c[ps.L], c[ps.HU][:, j])
        f = ps.five_filter(np.array([w]), n, c[ps.Q], c[ps.U], c[ps.D], c[ps.E], hu, lep, c[ps.HU], c[ps.L])
        assert bool(f[0]) == good, (ph, w)
        seen[good] += 1
    assert seen[False] > 50
    assert seen[True] > 0 or n == 2, seen
