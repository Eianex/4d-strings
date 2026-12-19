"""Absolute weak threshold bound and one-loop scale constraint for the R248 point."""

import json
from collections import defaultdict
from fractions import Fraction as F
from math import exp, log, pi
from pathlib import Path

from r248_plane2_probe import benchmark, lattice_two
from r248_threshold_tail import exp_lower, lattice_terms, tail_bound


def oscillator(cap):
    out = [1] + [0] * cap
    for k in range(1, cap + 1):
        for _ in range(24):
            for j in range(k, cap + 1):
                out[j] += out[j - k]
    return out


def domain_bound(a, r):
    # Bound the integral of |q^a qbar^r|/tau2 on the compact bottom.
    # Above tau2=1 the unweighted tau1 integration is zero unless a==r.
    e = a + r
    bound = 1 / (6 * exp_lower(F(27, 5) * e, 64)) if e >= 0 else F(600, 6)
    if a == r and e > 0:
        bound += 1 / (6 * e * exp_lower(6 * e, 64))
    return bound


def finite_bound(lat, forms, order, cap, moment):
    terms = defaultdict(lambda: [F(0)] * order)
    for (left_power, r), chars in lattice_terms(lat, forms, cap, order, moment=moment).items():
        for n, mult in enumerate(oscillator(cap)):
            if left_power + r + n > cap:
                break
            for j, v in enumerate(chars):
                terms[left_power - 1 + n, r][j] += v * mult
    bound = F(0)
    for (a, r), chars in terms.items():
        # Evaluate the real character exactly. For order 3 the conjugate
        # classes must agree (p -> -p in the inserted lattice).
        assert order == 2 or chars[1] == chars[2]
        coeff = abs(chars[0] - chars[1])
        if not coeff:
            continue
        if moment == "weak" and a == r == 0:
            continue  # the massless IR subtraction in the gauge moment
        mult = domain_bound(a, r)
        if moment == "count":
            mult /= 20  # 8*pi*tau2 > 20
            if a == r == 0:
                mult += F(1, 24)  # integral tau2^-2 above 1
        bound += coeff * mult
    # Positive prefactor divided by the orbit normalization and 4*pi > 12.
    return bound * (F(4, 6) if order == 2 else 1) / 12


def check():
    table = Path(__file__).resolve().parents[1] / "data/astra-r248-screen.json"
    rows = json.loads(table.read_text())
    shared = [r for r in rows if r["p"] == "3011/300100/011002" and r["pair"] == [6, 4]]
    assert len(shared) == 17 and len({r["ky"] for r in shared}) == 15
    assert all(r["bp2"][1] == r["bp2"][2] and r["bp3"][1] == r["bp3"][2] for r in shared)
    model, shift, forms = benchmark()
    bound = F(0)
    for order, power in ((2, 3), (3, 2)):
        lat = lattice_two(model, shift, power=power, exact=True)
        cap = 9
        weak = finite_bound(lat, forms, order, cap, "weak")
        contact = finite_bound(lat, forms, order, cap, "count")
        tail = F(21, 20) * tail_bound(lat, cap, order)
        print(
            order, "weak", float(weak), "contact", float(contact), "tail", float(tail), flush=True
        )
        bound += weak + contact + tail
    print("absolute weak bound", float(bound), flush=True)

    em, sin2, alpha_s = 127.951, 0.23121, 0.1180
    m_z, m_susy, kap = 91.1876, 1000, 5.27e17

    def running(u, above, below, casimir):
        scale = kap * (4 * pi / u) ** 0.5
        return (above * log(scale / m_susy) + below * log(m_susy / m_z)) / (2 * pi) + casimir / (
            12 * pi
        )

    y1 = 1 / alpha_s - sin2 * em - running(1, -4, -23 / 6, 1)
    lo, hi = [exp(pi * (y1 + d)) for d in (-0.01, 0.01)]
    needed = sin2 * em - lo - running(lo, 1, -19 / 6, 2)
    assert 4800 < lo < 4900 and 5100 < hi < 5200
    assert needed < -4800
    assert bound < F(71, 10)
    print("forced tree-level inverse coupling:", lo, hi)
    print("least negative required weak threshold:", needed)


if __name__ == "__main__":
    check()
