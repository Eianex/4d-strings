# ruff: noqa: E501, E741
r"""M25: up quark masses in the vacua with one light Higgs pair  (task m25-paper)

Q u P has the tensor eps; Q u h D E v has K6 = S(U) p(T) - p(U) S(T).  P and h D E v have the same charges, so a P al be comes with a (h D E v) al be.
For h in copy 0, D and al in copy 0 the copies allow only a_x E_x v_x be_0 (x = 0, 1, 2).  kappa = its coefficient over those of P and of K6: NOT computed, size one expected.
Then the light H_u carries P_1 ~ -kappa E_1 v_1 be_0 / be_2, P_2 ~ -kappa E_2 v_2 be_0 / be_1 and M_up = [[T, p2, -p1], [-p2, 0, 0], [p1, 0, 0]]: m_u = 0 and tan(theta_23, up) = sqrt(m_c / m_t).
Run: python FILE
"""
import numpy as np
from asym_planes2_orders import Orders
from asym_planes2_tensors import EPS, C
from m25_paper_vacuum import J, doublets, dW, second, seed, solution


def allowed_sources():
    """[(a, E, v, be)] allowed by the right movers in a h_0 D_0 E v al_0 be, and the same for b h_0 D_0 G E v ga (b, G, E, v, ga)."""
    o = Orders([(np.zeros(1), 0, 0)], 0)
    def ok(*f):
        return o([(np.zeros(1), g, c) for g, c in f]) == 0
    r = range(3)
    a = [(i, x, y, z) for i in r for x in r for y in r for z in r if ok((1, i), (1, 0), (-1, 0), (1, x), (1, y), (0, 0), (2, z))]
    b = [(i, w, x, y, z) for i in r for w in r for x in r for y in r for z in r if ok((0, i), (1, 0), (-1, 0), (1, w), (1, x), (1, y), (2, z))]
    return a, b


def up(x, kappa=1.):
    """(M_up, P part of the light H_u) with the first source of P; h = copy 0."""
    d = np.einsum("a,ab,xb->x", x["D"][0], J, x["E"])                  # D.E, one number per copy of E
    M = doublets(x)
    s = np.zeros(12, complex)
    for i, e, v, z in allowed_sources()[0]:
        s[i] += kappa * d[e] * x["v"][v] * x["al"][0] * x["be"][z]
    keep = [0, 1, 2, 7, 8]                                             # P and h1, h2
    w = -np.linalg.pinv(M[:, keep], rcond=1e-13) @ s
    p = w[:3]
    t = np.zeros((3, 3), complex)
    t[0, 0] = d[1] * x["v"][2] + d[2] * x["v"][1]                      # D in copy 0, h in copy 0: S(U) p(T); S(T) = 0
    return t + np.einsum("ijk,k->ij", EPS, p), p


def numbers(x, kappa=1.):
    M, p = up(x, kappa)
    u, s, _ = np.linalg.svd(M)
    return {"m_c/m_t": float(s[1] / s[0]), "m_u/m_t": float(s[2] / s[0]), "tan theta_23 (up)": float(np.hypot(abs(u[1, 0]), abs(u[2, 0])) / abs(u[0, 0]))}


if __name__ == "__main__":
    a, b = allowed_sources()
    print("a h D E v al be:", a, "\nb h D G E v ga:", b)
    for name, start, be in (("vacuum 1", seed, (1., .9, 1.2)), ("vacuum 2", second, (0., 1., 1.2)), *((f"family, be_0 = {z}", second, (z, 1., 1.2)) for z in (1., .3, .1, .03))):
        s, g, x, err, _ = solution(start=start, be=be)
        sv = np.linalg.svd(doublets(x), compute_uv=False)
        F = max(np.abs(v).max() for v in dW(x, np.ones(7)).values())
        print(name, f"D {err:.0e} F {F:.0e} light pairs {(sv < 1e-9).sum()}", {k: {n: round(v, 6) for n, v in numbers(x, k).items()} for k in (.3, 1., 3.)})
    assert C.shape == (3, 3, 3, 3)
