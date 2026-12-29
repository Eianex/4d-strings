# ruff: noqa: E501
"""M14, class 61: the charged leptons that W leaves without mass get one from the mixing with the extra L pairs, of relative size m_S / (mass of the pair) (task m14-vacuum).

Classes only, random numbers of order one, no vacuum: H (Ha; Hb x 3), L (La x 3, Lb x 2, Lc x 2).  W: Ha Lb and Hb Lc of size 1 (units of the pair mass); K: Hb La of size x = m_S / m_pair.
Light states: null spaces of the 4 x 7 matrix.  H_d is the partner of the light H_u in K.  Printed: singular values of the lepton matrix, of the neutrino pattern L L H_u H_u, and the size of
Qa Qa Qa Lc and Qa da La with the light leptons, for several x.
Run: python FILE OUT.json
"""

import json
import sys

import numpy as np


def case(x, seed):
    r = np.random.default_rng(seed)
    z = lambda *s: r.uniform(0.5, 1.5, s) * np.exp(1j * r.uniform(-np.pi, np.pi, s))  # noqa: E731
    a, b, c = slice(0, 3), slice(3, 5), slice(5, 7)                   # La, Lb, Lc
    m = np.zeros((4, 7), complex)                                    # rows Ha, Hb1, Hb2, Hb3
    m[0, b], m[1:, c], m[1:, a] = z(2), z(3, 2), x * z(3, 3)
    u, s, w = np.linalg.svd(m)
    hd = w[3].conj()                                                 # the pair of least mass (of order x) is the Higgs pair: H_d
    light = w[4:].conj().T
    y = np.zeros((7, 7, 3), complex)                                 # L L' e, e = (eb, eb, ec); H_d is one of the two L
    y[a, c, :2] = z(3, 2, 2)
    y[a, b, 2] = z(3, 2)
    y = y - y.transpose(1, 0, 2)
    lep = np.einsum("i,ija,jk->ka", hd, y, light)
    nu = np.zeros((7, 7), complex)
    nu[b, b], nu[a, c] = z(2, 2), z(3, 2)
    nu = light.T @ (nu + nu.T) @ light
    return {"pairs": s, "leptons": np.linalg.svd(lep, compute_uv=False), "neutrinos": np.linalg.svd(nu, compute_uv=False), "Lc in the light leptons (QQQL)": np.linalg.norm(light[c]), "La in the light leptons (Q d L)": np.linalg.norm(light[a])}


def main(out):
    res = {}
    for x in (1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 0.0):
        v = [case(x, s) for s in range(50)]
        res[str(x)] = {k: np.median([q[k] for q in v], 0).tolist() for k in v[0]}
        print(x, {k: np.array2string(np.array(z), precision=2) for k, z in res[str(x)].items()})
    with open(out, "w") as f:
        json.dump(res, f)


if __name__ == "__main__":
    main(*sys.argv[1:])
