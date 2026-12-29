# ruff: noqa: E501
"""Directed checks of relations-14:  python -m pytest -c /dev/null --rootdir . relations14_test.py"""
import json
import pathlib

import numpy as np
from asym_planes2_tensors import EPS, C
from relations14_group import (
    close,
    e6_roots,
    fields_group,
    key,
    lattice_group,
    pkey,
    split,
    subgroups,
)
from relations14_isolated import COMP, FLAT, IX, KIND, orbit, rank
from relations14_mixing import bases

DATA = pathlib.Path(__file__).parents[1] / "data"


def projective():
    gens, _ = fields_group()
    return subgroups(close([m[:3, :3] for m in gens], pkey))


def test_group_is_the_lattice_group_and_keeps_every_coupling():
    G, ok = lattice_group()
    assert len(G) == 648 and ok
    gens, P = fields_group()
    for m in [*gens, P]:
        U, T = m[:3, :3], [m[3 * k + 3:3 * k + 6, 3 * k + 3:3 * k + 6] for k in range(3)]
        d = np.linalg.det(U)
        assert np.abs(np.einsum("ijk,ia,jb,kc->abc", EPS, U, U, U) - d * EPS).max() < 1e-9
        assert all(np.abs(np.einsum("ijk,ia,jb,kc->abc", EPS, t, t, t) - d * EPS).max() < 1e-9 for t in T)
        assert np.abs(np.einsum("ijkl,ia,jb,kc,ld->abcd", C, U, *T) - d * C).max() < 1e-9


def test_twenty_classes():
    el, sub = projective()
    t = [split([el[i] for i in S]) for S in sub]
    assert len(sub) == 20 and {k: t.count(k) for k in set(t)} == {"scalar": 1, "2 equal + 1": 2, "three different": 5, "doublet + 1": 4, "triplet": 8}


def test_a_residual_turn_of_the_quarks_kills_the_mixing_or_makes_two_masses_equal():
    el, sub = projective()
    rng = np.random.default_rng(3)
    for S in sub[1:]:
        H = []
        for _ in range(2):
            y = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
            y = y @ y.conj().T
            H.append(sum(el[i] @ y @ el[i].conj().T for i in S) / len(S))
        (a, u), (b, v) = np.linalg.eigh(H[0]), np.linalg.eigh(H[1])
        V = np.abs(u.conj().T @ v)
        assert min(np.diff(a)) < 1e-9 and min(np.diff(b)) < 1e-9 or (V < 1e-9).sum() >= 4


def test_complex_conjugation_keeps_the_lattice():
    r = e6_roots()
    s = {key(v) for v in r}
    assert all(key(v.conj()) in s for v in r)


def test_no_small_element_from_different_residues():
    full, _ = bases()
    x = np.array([np.abs(a.conj().T @ b) for a in full for b in full]).ravel()
    assert abs(x[x > 1e-6].min() - .1103) < 1e-3


def test_support_search():
    d = json.loads((DATA / "relations14_isolated.json").read_text())
    assert d["left"] == []
    for S in d["not decisive"]:                                        # with F = 0 to four fields the same count does not decide
        S = [IX[k, tuple(i)] for k, i in S]
        assert orbit(S, FLAT) == 1 and orbit(S) > 1 and all(rank(S, k) >= KIND[k][2] for k in KIND)
    assert len(COMP) == 59
