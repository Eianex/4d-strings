"""Exact chiral and abelian-anomaly checks for the nonabelian standard embedding."""

from collections import Counter
from fractions import Fraction

from strings4d.cubic_mirror import CLASS_REPRESENTATIVES, ELEMENTS
from strings4d.heterotic_mirror import Charge, projected_charged_spectrum


def test_charged_spectrum_permutes_with_the_conjugacy_classes():
    spectra = {g: projected_charged_spectrum(g) for g in ELEMENTS}
    for g, spectrum in spectra.items():
        for h in ELEMENTS:
            assert spectra[h.compose(g).compose(h.inverse())] == spectrum


def test_e6_chiral_spectrum_and_anomalies_by_order():
    expected_vectors = (
        {Charge(-12, 1): 1, Charge(6, 1): 1},
        {Charge(0, 1): 15},
        {},
        {Charge(6, 1): 9},
        {Charge(0, 1): 9},
        {Charge(-6, 1): 9},
        {Charge(-3, 1): 2, Charge(3, -1): 1},
        {},
        {Charge(3, 1): 3},
    )
    multiplets = Counter()
    by_order = Counter()
    for g, expected in zip(CLASS_REPRESENTATIVES, expected_vectors, strict=True):
        spectrum = projected_charged_spectrum(g)
        vectors = {charge: count for charge, count in spectrum.items() if charge.e6_vector}
        assert vectors == expected
        for charge, count in vectors.items():
            multiplets[charge.e6_vector] += count
        by_order[g.order, "trace"] += sum(
            count * charge.sixths for charge, count in spectrum.items()
        )
        by_order[g.order, "cubic"] += sum(
            count * charge.sixths**3 for charge, count in spectrum.items()
        )
        by_order[g.order, "mixed"] += sum(
            count * charge.sixths for charge, count in vectors.items()
        )
    assert multiplets == {1: 49, -1: 1}
    orders = (1, 2, 3, 6)
    assert tuple(by_order[d, "trace"] for d in orders) == (-162, -81, 18, 225)
    assert tuple(by_order[d, "cubic"] for d in orders) == (-40824, -729, 20088, 21465)
    assert tuple(by_order[d, "mixed"] for d in orders) == (-6, -3, 0, 9)
    assert all(sum(by_order[d, name] for d in orders) == 0 for name in ("trace", "cubic", "mixed"))
    assert sum(Fraction(by_order[d, "mixed"], d) for d in orders) == -6
