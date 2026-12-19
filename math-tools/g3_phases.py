"""Part 7 §2: the g-eigenvalues on the two g³ ground states of the Leech 6A + Z6-II model (1728).

In the g³-twisted sector M₃ = N₃/(1 − g³)N₃* = (ℤ/2)² (part 6 §3), and g acts on it with order 3
and no fixed point. The ground states V₃ (dim 2) carry the Heisenberg group of M₃. Because g acts
on M₃ with order 3, that group is the quaternion group Q8, not the dihedral D8 (Aut D8 = D8 has no
element of order 3), and ⟨Q8, g⟩ acts on V₃ through the binary tetrahedral group SL(2, 3). In its
2-dimensional representation an element of order 3 with determinant 1 has eigenvalues {ω, ω̄}
(trace −1), ω = e^{2πi/3}. So on each massless fibre (charge q, right H-momentum r) over a g-fixed
momentum p the two g-eigenvalues should be

    λ± = ζ(q, r) · ω^{±1},     ζ a cube root of unity,

and the modular traces then satisfy Tr g = −ζ, Tr g² = −ζ². This script reads Tr g and Tr g² from
the modular transformation of Z(0, 1) (strings4d.z6ii_anomaly.sector_traces, sector g⁻³), solves
for the two eigenvalues, and fits ζ = exp 2πi(½ − 2 h·p − r·v) with v the right twist vector.

Usage: python math-tools/g3_phases.py      (≈ 3 min: the modular traces dominate)
"""

from __future__ import annotations

import cmath
import sys
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))


def g3_fixed_fibres(m, a) -> list[dict]:
    """[{q, r, tr1, tr2, dim}] on the massless fibres of the g⁻³ sector over charged g-fixed
    momenta (traces count states: the fermion sign is removed)."""
    from strings4d.z6ii_anomaly import sector_traces
    from strings4d.z6ii_spectrum import fibre_dims, twisted_momenta
    tm = twisted_momenta(m, a, 3)
    dims = fibre_dims(m, a, 3)
    tr = sector_traces(m, a, -3, (1, 2))
    fixed = {q for q, fx, nn in tm if fx and nn}
    out = []
    for (q, r), v in tr[1].items():
        if q in fixed:
            out.append({"q": q, "r": r, "tr1": complex(v), "tr2": complex(tr[2][(q, r)]),
                        "dim": dims[q]})
    return out


def eigen_exponents(tr1: complex, tr2: complex) -> tuple[int, int]:
    """The two g-eigenvalues on a 2-dimensional fibre, as exponents of ω (sorted), from Tr g and
    Tr g² (e₁ = Tr g, e₂ = (Tr g² − ... ) via Newton: λ₁λ₂ = (e₁² − Tr g²)/2)."""
    e1, e2 = tr1, (tr1 * tr1 - tr2) / 2
    disc = cmath.sqrt(e1 * e1 - 4 * e2)
    lam = ((e1 + disc) / 2, (e1 - disc) / 2)
    ex = []
    for x in lam:
        assert abs(abs(x) - 1) < 1e-6 and abs(x ** 3 - 1) < 1e-6, x   # cube roots of unity
        ex.append(round(cmath.phase(x) / (2 * cmath.pi) * 3) % 3)
    return tuple(sorted(ex))


def zeta_formula(a, q, r) -> complex:
    """ζ = exp 2πi(½ − 2 h·p − r·v), h·p = Σ a_i q_i / 6, v = (0, 1/6, 1/3, −1/2)."""
    v = (Fr(0), Fr(1, 6), Fr(1, 3), Fr(-1, 2))
    hp = sum(Fr(int(ai)) * Fr(int(qi.p), int(qi.q)) for ai, qi in zip(a, q, strict=True)) / 6
    rv = sum(Fr(x) * y for x, y in zip(r, v, strict=True))
    return cmath.exp(2j * cmath.pi * float(Fr(1, 2) - 2 * hp - rv))


def check(m, a) -> dict:
    fibres = g3_fixed_fibres(m, a)
    census = Counter(eigen_exponents(f["tr1"], f["tr2"]) for f in fibres)
    w = cmath.exp(2j * cmath.pi / 3)
    match = sum(1 for f in fibres
                if abs(f["tr1"] - zeta_formula(a, f["q"], f["r"]) * (w + w.conjugate())) < 1e-6
                and abs(f["tr2"] - zeta_formula(a, f["q"], f["r"]) ** 2 * (w * w + w)) < 1e-6)
    return {"fibres": len(fibres), "dims": sorted({f["dim"] for f in fibres}),
            "abs_tr1": sorted({round(abs(f["tr1"]), 6) for f in fibres}),
            "eigen_exponent_pairs": dict(census), "formula_matches": match}


def main() -> None:
    from strings4d.z6ii_chirality import model, shift_cosets
    m = model(1728)
    a = next(a for key, a in sorted(shift_cosets(m).items()) if any(key))
    for k, v in check(m, a).items():
        print(f"{k}: {v}")


if __name__ == "__main__":
    main()
