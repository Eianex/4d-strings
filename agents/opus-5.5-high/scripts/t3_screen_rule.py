# ruff: noqa: E501, E741
"""When does a cubic bottom Yukawa of T3 bring a cubic Q d L?  Exact statement from the 992 cubic terms and their signs (task t3-screen, R8360).

Matter of T3 at the point: three (4, 2, 1) F_a = (Q, l), five (4bar, 1, 2) Fc_i = (u, d, e, neutrino), two mirrors Fcb_k, five bidoublets h = (H, L), seven sextets S = (d, D).
W contains F Fc h only as  sum_{a,i=1,2} F_a Fc_i h_ai + F_3 Fc_3 h_33, no F F S.  So the only cubic Q d L are the partners of the up Yukawas, with L = a down-type Higgs.
For one light d = (x1, x2, x3; rest) on (226, 267, 379; other fields) the matrix Y[Q, L] has singular values (r, r, |x3|), r^2 = |x1|^2 + |x2|^2, in units of g.
 * r > 0: two independent leptons-or-Higgs couple; one light Higgs can use only one of them.  The other gives Q d L of the same size r, unless that combination of L is heavy.
 * exception: the vevs N of 44, 88, 91, 15 (mass N_ai h_33 h_ai) make one of the two heavy; its partner keeps r nu3 / sqrt(nu3^2 + |N|^2) (selected()).
 * r = 0: only one, L283.  If it is the light Higgs there is a cubic bottom and no Q d L.
Run: python FILE [OUT.json]
"""

import json
import sys
from pathlib import Path

import k_masses as km
import numpy as np
from t2_vacuum import Model
from t3_proton_cubic import Cubic
from t3_proton_light import D3, LD, OPS, Q
from t3_screen_point import FB, FC, colour_signs, neg

H33, HAI = (243, 283), {(1, 1): (428, 341), (1, 2): (442, 419), (2, 1): (431, 464), (2, 2): (345, 310)}
F = [(65, 108), (153, 114), (155, 135)]


def multiplets(c):
    """The Pati-Salam multiplets reproduce every cubic Q u H, Q d L and L L e, and nothing else is there."""
    heads = lambda *k: {tuple(sorted(c.head[i] for i in t)) for t in c.terms if all(i in c.head for i in t) and sorted(c.kind.get(c.head[i], "?") for i in t) == sorted(k)}  # noqa: E731
    trip = [(F[a - 1], FC[i - 1], h) for (a, i), h in HAI.items()] + [(F[2], FC[2], H33)]
    s = lambda *x: tuple(sorted(x))  # noqa: E731
    return {
        "Q u H": heads("Q", "u", "H") == {s(f[0], x[0], h[0]) for f, x, h in trip},
        "Q d L": heads("Q", "d", "L") == {s(f[0], x[1], h[1]) for f, x, h in trip},
        "L L e": heads("L", "L", "e") == {s(f[1], x[2], h[1]) for f, x, h in trip},
        "L H neutrino": {s(f[1], x[3], h[0]) for f, x, h in trip} <= heads("L", "H", "n"),
    }


def coupling(c, sign, x):
    """Singular values of Y[Q, L] for the light d = {field: amplitude}."""
    t = c.tensor(sign, Q, D3, LD)
    v = np.array([x.get(c.head[i], 0) for i in c.states(D3)], complex)
    return np.linalg.svd(np.einsum("qdl,d->ql", t, v), compute_uv=False)


def heavy_partners(c, sign, z):
    """(L that stay without mass at cubic order, d the same): null spaces for the vevs z of neutral fields."""
    out = []
    for a in (LD, D3):
        w = c.mass(sign, z, a)[0]
        u, s, _ = np.linalg.svd(w)
        out.append(u[:, int((s > 1e-9).sum()) :].conj())
    return out


def light_table(c, sign, z):
    """Size of the cubic Q d (any light doublet) and number of independent doublets in it, for the exact light d."""
    l, d = heavy_partners(c, sign, z)
    t = c.tensor(sign, *OPS["QdL"])
    y = np.einsum("qdl,dm,ln->qmn", t, d, l)
    return {"light d": d.shape[1], "light L": l.shape[1], "doublets coupled": int(np.linalg.matrix_rank(y.reshape(-1, l.shape[1]), tol=1e-8)), "size": float(np.linalg.norm(y))}


def F_neutral(c, sign, z):
    """Cubic F of every neutral state, at vevs z of neutral states."""
    f = {}
    ne = set(c.m.ne)
    for t in c.terms:
        if set(t) <= ne:
            for k in range(3):
                a, b = t[:k] + t[k + 1 :], sign[t]
                if a[0] in z and a[1] in z:
                    f[t[k]] = f.get(t[k], 0) + b * z[a[0]] * z[a[1]]
    return f


def neutrino_ranks(c, sign):
    """Matter parity (all Fc and mirrors even, sextets odd): rank of the cubic masses even d x odd D and odd d x even D, for each neutrino and mirror switched on alone."""
    out = {}
    even_d, even_D = {x[1] for x in FC}, {x[1] for x in FB}
    for n in [x[3] for x in FC] + [x[3] for x in FB]:
        w = c.mass(sign, {n: 1.0}, D3)[0]
        r, q = [c.head[i] in even_d for i in c.states(D3)], [c.head[i] in even_D for i in c.states(neg(D3))]
        r, q = np.array(r), np.array(q)
        assert np.abs(w[np.ix_(r, q)]).max() < 1e-9 and np.abs(w[np.ix_(~r, ~q)]).max() < 1e-9
        out[n] = (int(np.linalg.matrix_rank(w[np.ix_(r, ~q)])), int(np.linalg.matrix_rank(w[np.ix_(~r, q)])))
    return out


def selected(c, sign, nu3, n):
    """Doublet bottom with the vevs 279, 396, 455, 422, 255, 404 on the branch that F129 = F205 = 0 enforces, and the bidoublet masses 91, 15 = n.  Couplings of the light d to Q and the light doublets."""
    z = {396: nu3, 455: 0.5, 404: 0.4, 255: 0.2}
    for s2, sa in ((a, b) for a in (1, -1) for b in (1, -1)):
        z[279] = s2 * z[255] * z[404] / z[455]
        z[422] = sa * nu3 * z[255] / z[279]
        if max(map(abs, F_neutral(c, sign, z).values())) < 1e-12:
            break
    else:
        raise AssertionError
    l, _ = heavy_partners(c, sign, z | {91: n[0], 15: n[1]})
    w = c.mass(sign, z, D3)[0]
    i = [c.head[a] for a in c.states(D3)]
    sub = [i.index(a) for a in (220, 267, 379)]  # s0, delta_2, x3: only these feel D11, D119, D414
    u, s, _ = np.linalg.svd(w[sub])
    d = np.zeros((12, 3 - int((s > 1e-9).sum())), complex)
    d[sub] = u[:, int((s > 1e-9).sum()) :].conj()
    y = np.einsum("qdl,dm,ln->qmn", c.tensor(sign, *OPS["QdL"]), d, l)
    assert d.shape[1] == 1
    delta = float(np.linalg.norm(d[i.index(267)]))
    return {"delta": delta, "couplings": np.linalg.svd(y[:, 0], compute_uv=False)[:2].tolist(), "expected": [delta, delta * nu3 / (nu3**2 + n[0] ** 2 + n[1] ** 2) ** 0.5]}


if __name__ == "__main__":
    m = Model(km.DATA / "t3_vacuum_table.json.gz")
    c = Cubic(m)
    sign = c.signs()
    rng = np.random.default_rng(0)
    out = {"multiplets": multiplets(c), "colour signs": bool(colour_signs(c, sign).any())}
    x = rng.normal(size=12) + 1j * rng.normal(size=12)
    x = dict(zip([c.head[i] for i in c.states(D3)], x / np.linalg.norm(x), strict=True))
    r = (abs(x[226]) ** 2 + abs(x[267]) ** 2) ** 0.5
    out["generic d"] = {"singular values": coupling(c, sign, x).tolist(), "expected": sorted([r, r, abs(x[379])], reverse=True)}
    out["d379 alone"] = coupling(c, sign, {379: 1.0}).tolist()
    out["ranks (even d with odd D, odd d with even D) of the seven neutrinos"] = {str(k): v for k, v in neutrino_ranks(c, sign).items()}
    out["class G, vevs 396 75 455"] = light_table(c, sign, {396: 0.7, 75: 0.4, 455: 0.8})
    out["class G with vev 15 of a bidoublet mass"] = light_table(c, sign, {396: 0.7, 75: 0.4, 455: 0.8, 15: 0.3})
    out["doublet bottom, one combination made heavy by the bidoublet masses"] = [selected(c, sign, a, b) for a, b in ((0.3, (0.0, 0.0)), (0.3, (0.3, 0.2)), (0.03, (0.3, 0.2)))]
    print(json.dumps(out, indent=1))
    if len(sys.argv) > 1:
        Path(sys.argv[1]).write_text(json.dumps(out, indent=1))
