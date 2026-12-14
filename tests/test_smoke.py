"""Smoke tests: the shared package imports and a known identity holds."""

import sympy as sp

import strings4d
from strings4d import conventions


def test_package_imports():
    assert strings4d.__version__


def test_bosonic_critical_dimension_from_zeta_regularisation():
    # Normal-ordering constant: (D - 2)/2 * zeta(-1) = -1  =>  D = 26.
    D = sp.symbols("D")
    solution = sp.solve(sp.Eq((D - 2) / 2 * sp.zeta(-1), -1), D)
    assert solution == [conventions.D_CRIT_BOSONIC]
