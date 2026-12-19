"""Targeted reproduction: full right toral frame, F and mass screens."""

from fractions import Fraction as F
from itertools import product

import opus_b46_mixed_full as full
import sympy as sp
from opus_b46_su9_flat import cubic_completed_candidate, full_charges
from opus_b46_su9_full_toral import exact_seed, proj, spectra
from opus_b46_su9_right_frame import cyclic_compare, right_engines
from opus_b46_su9_w5_momenta import (
    cover_two_cuts,
    current_quotients,
    degree6_screen,
    exact_d4_currents,
    odd_current_certificate,
    projected_screen,
    r2_certificate,
)
from opus_b46_su9_w5_screens import mass10, mass10_right, source_classification
from opus_b46_su9_w7_invariants import screen as w7


def main():
    data, es, old, tau = right_engines()
    cyclic_compare(es, old)
    orig_seed = full.seed
    try:
        full.seed = exact_seed
        oldst, _ = spectra(old)
        ts = full.traces(es, tau)
    finally:
        full.seed = orig_seed
    ib = old[0].I.basis
    gi = old[0].I.Ginv
    C = ib * es[0].I.basis.T * (es[0].I.basis * es[0].I.basis.T).inv()
    assert C * es[0].I.basis == ib
    rights = {}
    for c, d in product(*(full.normchoices(ts, i) for i in (1, 2))):
        if all(not full.projected(ts, (1, c, d), ch)[1] for ch in product(range(6), range(2))):
            st, _ = full.projected(ts, (1, c, d))
            n = sum(n for ss in st.values() for (_, r, _), n in ss.items() if r[0] == -F(1, 2))
            assert n in oldst and n not in rights
            for g in st:
                assert proj(st[g], C) == proj(oldst[n][g], sp.eye(14)), (n, g)
                assert {
                    (tuple(-x for x in q), tuple(-x for x in r), p): v
                    for (q, r, p), v in st[g].items()
                } == st[(-g[0] % 6, -g[1] % 2)]
            rights[n] = st
            print("full right projection matches old", n, flush=True)
    assert set(rights) == {440, 612}
    st = oldst[612]
    tab, split, w = full_charges(data[:6], ib, gi, st)
    support = cubic_completed_candidate(tab, data[:6], ib, gi, st, w, split)
    saved = (data[:6], ib, gi, st, tab, w, support)
    right = (data, es[0].I.basis, es[0].I.Ginv, C, rights[612])
    from opus_b46_su9_w5_momenta import data_shell, screen

    _, currents, _, _ = data_shell(data, es, ib, gi)
    exact_d4_currents(currents)
    screen(saved, data, es)
    _, moments = projected_screen(saved, right, currents)
    odd_current_certificate(saved, right, es)
    cover_two_cuts(saved, right, es)
    r2_certificate(saved, right, moments)
    current_quotients(right, moments, saved, currents)
    source_classification(saved)
    degree6_screen(saved, right, moments)
    mass10(saved)
    mass10_right(saved, right, moments)
    w7()
    print("full W5/R2 certificate passed", flush=True)


if __name__ == "__main__":
    main()
