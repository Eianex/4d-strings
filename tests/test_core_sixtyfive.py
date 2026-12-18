"""core-65 (R1000-R1006): top quark and light Higgs in the P47 vacuum V16. Fast checks."""

import numpy as np

from strings4d import core_sixtyfive as m


def test_r1000_residual_lattice():
    # minimal vacuum: the all-order plane-2 obstruction of R831/R941 (rank 11, no 10 - 10b mass)
    mn = m.residual_allowed(m.VMIN, "5")
    assert mn["D"]["rank"] == 11 and mn["L"]["rank"] == 11 and mn["L"]["n_allowed"] == 23
    assert all(x["n_allowed"] == 0 for x in m.residual_allowed(m.VMIN, "10").values())
    # V16: no residual (continuous or discrete) charge forbids any entry
    v5 = m.residual_allowed(m.V16, "5")
    assert all(x["n_allowed"] == 460 and x["rank"] == 20 for x in v5.values())
    v10 = m.residual_allowed(m.V16, "10")
    assert all(x["n_allowed"] == 18 and x["rank"] == 3 for x in v10.values())


def test_r1001_orders_and_tropical_exponents():
    T = m.pair_table(m.V16, 7)
    eL = m.tropical_exponents(m.order_matrix(T, "L")[2])
    eD = m.tropical_exponents(m.order_matrix(T, "D")[2])
    assert eL == eD == [1] * 11 + [2, 2, 2, 4, 4, 4, 5, 9, 9]
    assert m.tropical_exponents(m.order_matrix(T, "Q")[2]) == [7, 11]   # one 10 massless here
    # the top Higgs #4 pairs only with the U1 5 #2, at cubic order, through Phibar
    assert m.column_support(T, "L", m.H_TOP) == {m.H_MU: 3}
    assert T[("L", m.H_MU, m.H_TOP)] == [((), (0, 0, 0, 0, -1), 0)]


def test_r1002_light_doublet_is_not_h4():
    T = m.pair_table(m.V16, 7)
    vac = m.vacuum_point(0.2, 0.8)
    rows, cols, ML = m.mass_matrix(T, "L", vac, 0)
    _, _, MD = m.mass_matrix(T, "D", vac, 0)
    lm = m.light_modes(ML, cols)
    assert lm["dominant"] == 71 and lm["h4_sq"] < 1e-12
    assert m.h4_bound(ML, rows, cols) < 5e-3
    sD = np.linalg.svd(MD, compute_uv=False)
    assert 0.5 < min(sD) / min(lm["sv"]) < 2.0            # no doublet-triplet splitting
    # v2 -> 0: many doublets AND two triplets become massless (det Phibar entries vanish)
    vac0 = m.vacuum_point(0.2, 0.0)
    sL0 = np.linalg.svd(m.mass_matrix(T, "L", vac0, 0)[2], compute_uv=False)
    sD0 = np.linalg.svd(m.mass_matrix(T, "D", vac0, 0)[2], compute_uv=False)
    assert sum(1 for x in sL0 if x < 1e-15) >= 6 and sum(1 for x in sD0 if x < 1e-15) == 2


def test_r1003_top_charm_degenerate_for_h4():
    T = m.pair_table(m.V16, 7)
    vac = m.vacuum_point(0.3, 0.8)
    ytab = m.up_table(m.V16, 3, (m.H_TOP,))
    assert {k: v[0] for k, v in ytab.items()} == {(47, 47, 4): 3, (48, 48, 4): 3}
    Ys = m.yukawa_matrices(ytab, vac, 0)
    rows, cols, _ = m.mass_matrix(T, "L", vac, 0)
    e4 = np.zeros(len(cols), dtype=complex)
    e4[cols.index(m.H_TOP)] = 1
    PQ = m.light_projector(m.mass_matrix(T, "Q", vac, 0)[2], 3)
    PU = m.light_projector(m.mass_matrix(T, "U", vac, 0)[2], 3)
    sv = m.y_eff(Ys, e4, cols, PQ, PU)["sv"]
    assert abs(sv[0] - m.G_STRING) < 1e-4 and abs(sv[1] - sv[0]) < 1e-3 * sv[0]
