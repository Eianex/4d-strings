"""Run seed stabilizer and S-prefactor checks for the pinned Leech candidate."""

from pathlib import Path
from sys import argv

from sympy import Integer, Matrix, eye, prod

import strings4d
from strings4d.mixed_six_modular import (
    LEFT,
    RIGHT,
    stabilizer_certificate,
    transformed_period,
    untwisted_seed_period,
)


def main():
    if len(argv)!=2:
        raise SystemExit("Pass the peer src directory containing strings4d/")
    strings4d.__path__.append(str(Path(argv[1]).resolve()/"strings4d"))
    from strings4d.z6ii_chirality import invariant_basis, model, shift_cosets

    m = model(1728)
    assert m.g_cubed_even() and m.action_in_basis()**6 == eye(28)
    assert [stabilizer_certificate(n) for n in (6,3,2)] == [(24,9,3),(8,4,2),(3,5,2)]

    u, _ = invariant_basis(m,1)
    shifts = tuple(shift_cosets(m).values())
    assert len(shifts) == 9
    masses = []
    for d, wanted in ((1,9),(2,9),(3,4)):
        basis,gram = invariant_basis(m,d)
        assert untwisted_seed_period(d)
        # Compare absolute determinants with the product of oscillator powers.
        eta = prod(Integer(ell)**k for frame in (LEFT[d],RIGHT[d]) for ell,k in frame.items())
        assert eta/abs(gram.det()) == wanted
        masses.append(wanted)
        assert (basis[:,:24].rank(),basis[:,24:].rank()) == {1:(6,0),2:(10,2),3:(14,2)}[d]
        for a in shifts:
            # Coordinates of h in the relevant fixed lattice; q uses the indefinite form.
            h = Matrix([a])*u/6
            shift = h*m.form*basis.T*gram.inv()
            assert shift*basis == h
            assert transformed_period(d,gram,shift)
            if d==1:
                assert transformed_period(d,gram,shift,primitive_cusp=True)
    print("All 4 modular orbits: indices 24 + 8 + 3 + 1")
    print("All seed periods, including primitive cusp c=3, for nine shifts")
    print("D^2 from S prefactors:",masses)


if __name__ == "__main__":
    main()
