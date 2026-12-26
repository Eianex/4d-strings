# ruff: noqa: E501
r"""Whole diagonal label group of content 28 with the half turn added (task a2cubed-28-z4r).

M = Z^35 / relations: 34 lattice generators and the twisted ground state t; relations: P = NP, odd kernel = 0, T_F = 0,
flat fermions = 0, twisted two-point function = 0. Characters of M are the diagonal symmetries (gauge, sector,
H-momentum and right-momentum rules together). Smith form gives labels (free part Z^15, torsion) of the 263 fields
and of W. The half turn g0 adds eta(i) (order from the lift) and the exchange of field pairs, diagonalised.
Run: python FILE F28.pkl SYM.json OUT.pkl     (SYM.json from a2cubed_28_z4r_symmetry.py)
"""

import json
import pickle
import sys
from fractions import Fraction as Fr

import numpy as np
from a2cubed_28_z4r_symmetry import setup
from higher_couplings_algebra import DIM, S


def smith(a):
    """U a V = D over the integers (object arrays); returns D diagonal, V, V^-1 (column operations)."""
    a = a.astype(object).copy()
    m, n = a.shape
    v, vi = np.eye(n, dtype=object), np.eye(n, dtype=object)
    d = []
    r = 0
    while r < min(m, n):
        sub = [(abs(a[i, j]), i, j) for i in range(r, m) for j in range(r, n) if a[i, j]]
        if not sub:
            break
        _, i, j = min(sub)
        a[[r, i]] = a[[i, r]]
        a[:, [r, j]] = a[:, [j, r]]
        v[:, [r, j]] = v[:, [j, r]]
        vi[[r, j]] = vi[[j, r]]
        p = a[r, r]
        clean = True
        for i in range(r + 1, m):
            q = a[i, r] // p
            if q:
                a[i] = a[i] - q * a[r]
            clean &= not a[i, r]
        for j in range(r + 1, n):
            q = a[r, j] // p
            if q:
                a[:, j] = a[:, j] - q * a[:, r]
                v[:, j] = v[:, j] - q * v[:, r]
                vi[r] = vi[r] + q * vi[j]
            clean &= not a[r, j]
        if not clean:
            continue
        x = next(((i, j) for i in range(r + 1, m) for j in range(r + 1, n) if a[i, j] % p), None)
        if x:
            a[r] = a[r] + a[x[0]]
            continue
        d.append(abs(p))
        r += 1
    return d, v, vi


def labels(amp):
    al = amp.al
    ext = lambda k, t=0: np.array([*map(int, k), t], dtype=object)  # noqa: E731
    one = np.eye(al.rank, dtype=np.int64)
    rel = [ext(one[i] - al.NN[i]) for i in range(al.rank)] + [ext(one[i]) for i in range(al.ns, al.rank)]
    rel += [ext(k) for _, k, _ in amp.pco]
    for j, sg in ((28, S), (28, -S), (29, S), (29, -S)):
        v = np.zeros(DIM)
        v[j], v[33] = sg, -S
        rel.append(ext(al.coef(v)))
    qp, qm = amp.Q[1][1], amp.Q[-1][1]
    ket = {i: amp.tket(i, -1)[0] for i in amp.T}
    sec = {i: al.sect(ket[i]) for i in amp.T}
    for a in amp.T:
        for b in amp.T[:3]:
            n = amp.section(amp.K0 - amp.tket(a, 1)[0] - ket[b])
            rel.append(ext(n + sec[a] - qm + qp + sec[b], 2))
    d, v, _ = smith(np.array(rel, dtype=object))
    lab = [ext(sec[i] - qm, 1) if t else ext(al.coef(al.vec(i))) for i, t in enumerate(al.tw)]
    lab.append(ext(-qp - qm))                                # W: sum over the fields of any term
    y = np.array([x @ v for x in lab], dtype=object)
    n = len(d)
    tors = [(k, m) for k, m in enumerate(d) if m > 1]
    free = y[:, n:].astype(np.int64)
    tor = np.array([[int(r[k] % m) for k, m in tors] for r in y], dtype=np.int64).reshape(len(y), len(tors))
    root = []
    for pl in amp.simple:
        w = np.zeros(DIM)
        w[:22] = next(432 * x for x, _ in amp.vec if np.abs(216 * x + 216 * x @ al.N[:22, :22] - pl).max() < 1e-6)
        root.append(ext(al.coef(w)) @ v)
    root = np.array(root, dtype=object)
    return free, tor, [m for _, m in tors], root[:, n:].astype(np.int64), np.array([[int(r[k] % m) for k, m in tors] for r in root])


def main(path, sym, out):
    amp = setup(path)
    amp.vec = pickle.load(open(path, "rb"))["vec"]
    c = json.load(open("data/a2cubed_check_fields.json"))["content 28"]
    amp.simple = np.array(c["simple roots (over 432): a, b (colour), w (weak), hidden A1"], dtype=float)
    free, tor, mod, rf, rt = labels(amp)
    print("free rank", free.shape[1], "torsion", mod, "W label", free[-1], tor[-1])
    g = next(iter(json.load(open(sym)).values()))
    img, ph = g["image"], [Fr(x) for x in g["phase"]]
    # diagonal basis: phi_i, phi_j = g phi_i / phase -> eigenvalues +- sqrt(phase_i phase_j)
    eta, partner = [], []
    for i, j in enumerate(img):
        partner.append(j)
        if i == j:
            eta.append(ph[i])
        else:
            assert img[j] == i
            assert (free[i] == free[j]).all() and (tor[i] == tor[j]).all(), "exchanged fields with other labels"
            e = ((ph[i] + ph[j]) % 1) / 2
            eta.append((e + (Fr(1, 2) if i > j else 0)) % 1)
    print("eta denominators", sorted({x.denominator for x in eta}), "exchanged", [(i, j) for i, j in enumerate(img) if i < j])
    terms = pickle.load(open(path, "rb"))["terms"]
    for n, t in terms.items():
        t = np.array(t)
        assert not (free[t].sum(1) - free[-1]).any() and not ((tor[t].sum(1) - tor[-1]) % np.array(mod)).any()
        print("order", n, len(t), "terms all neutral under the label group")
    pickle.dump({"free": free, "tor": tor, "mod": mod, "eta": eta, "etaW": Fr(g["W"]), "partner": partner, "root free": rf, "root tor": rt}, open(out, "wb"))


if __name__ == "__main__":
    main(*sys.argv[1:])
