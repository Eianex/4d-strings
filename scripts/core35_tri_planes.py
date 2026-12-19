"""D4 + E7 + E8 point with the untwisted planes and the exact untwisted cubic (core-35, R670-).

Author: opus-5.5-high (2026-12-17). Note: notes/core-35.md. Only the primes 2 and 3.

Rebuilds the chi-free spectrum of the D4 + E7 + E8 point exactly as core_thirty.
build_trinification_data (~10-30 min) and adds, for every state:
  * the untwisted plane j (1, 2, 3; 0 for twisted states), from the block structure of
    core_twentysix.chiral_weights (untwisted = E_1 + E_2 + E_3 in that order);
  * for every triple of untwisted states in the three different planes with h0 weights summing
    to zero, the coefficient B(X_1, [X_2, X_3]) of the left current algebra (B the invariant form
    with B(h_i, h_j) = gram, B(e^a, e^-a) = eps(a, -a)), in two normalisations: (4th entry) X
    normalised in the Hermitian form with root parts orthonormal and Cartan part the gram (frame
    dependent: the eigenvectors of a generic h0 element mix h_L and the roots); (5th entry) the
    frame-independent |y|, y^2 = B(X1,[X2,X3]) B(X1~,[X2~,X3~]) / prod B(Xi, Xi~), Xi~ the state
    of weight -w in the conjugate eigenspace E_-j (invariant under rescaling each pair). |y| is
    the untwisted Yukawa coupling in units of the 4D gauge coupling g.
The weights are re-matched to the frozen core30_trinification.json (same code; the script checks
that the q12 rows, labels and sectors agree, else stores its own copy).

    python scripts/core35_tri_planes.py      # writes tests/data/core35_tri.json
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from strings4d import core_thirty as c30  # noqa: E402

OUT = ROOT / "tests" / "data" / "core35_tri.json"


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def untwisted_vectors(m, key, seed: int = 11):
    """core_twentyone.untwisted_h0_weights with the eigenvectors (same seed: same order)."""
    from strings4d.rootless_spectrum import e

    ct = m.ct
    ca = ct.current_algebra(key)
    ga = ct.gauge_algebra(key)
    ads = ct.fixed_subalgebra(key)["ads"]
    cart = ga["cartan"]
    stack = np.array(ads)

    def ad_of(x):
        return np.tensordot(x, stack, axes=(0, 0))

    adc = [ad_of(cart[:, i]) for i in range(cart.shape[1])]
    w, vecs = np.linalg.eig(ca["sigma"])
    rng = np.random.default_rng(seed)
    x = cart @ (rng.normal(size=cart.shape[1]) + 1j * rng.normal(size=cart.shape[1]))
    adx = ad_of(x)
    out = {}
    for j in (1, 2, 3, -1, -2, -3):
        q, _ = np.linalg.qr(vecs[:, np.abs(w - e(np.sign(j) * ct.V[abs(j)])) < 1e-8])
        mm = np.linalg.lstsq(q, adx @ q, rcond=None)[0]
        _, v = np.linalg.eig(mm)
        xs = [q @ v[:, i] for i in range(v.shape[1])]
        wts = [np.array([np.vdot(y, a @ y) / np.vdot(y, y) for a in adc]) for y in xs]
        out[j] = (xs, wts)
    return out


def dual_of(uv, j: int, i: int):
    """The state of weight -w in the conjugate eigenspace e(-V_j) (the antiparticle direction):
    B pairs E_j only with E_-j, and weight w only with -w."""
    w0 = uv[j][1][i]
    d = [np.linalg.norm(w1 + w0) for w1 in uv[-j][1]]
    k = int(np.argmin(d))
    assert d[k] < 1e-6 and sorted(d)[1] > 1e-6
    return uv[-j][0][k]


def structure(m, key):
    """Sparse structure constants (out, i, k, c): [b_i, b_k] = sum c b_out, from ad_matrices;
    the invariant form B and the Hermitian form H as matrices on the basis."""
    ct = m.ct
    ca = ct.current_algebra(key)
    ads = ct.fixed_subalgebra(key)["ads"]
    n, nh = ca["n"], ca["nh"]
    rows = []
    for i, a in enumerate(ads):
        o, k = np.nonzero(a)
        rows.append(np.stack([o, np.full_like(o, i), k]).T)
        rows[-1] = (rows[-1], a[o, k])
    idx = np.concatenate([r for r, _ in rows])
    coef = np.concatenate([c for _, c in rows])
    b = np.zeros((n, n), dtype=complex)
    b[:nh, :nh] = ca["gram_l"]
    roots, ridx = ca["roots"], ca["idx"]
    for j, a in enumerate(roots):
        neg = tuple(-x for x in a)
        b[nh + j, nh + ridx[neg]] = ca["eps"](a, neg)
    h = np.zeros((n, n), dtype=complex)
    h[:nh, :nh] = ca["gram_l"]
    h[nh:, nh:] = np.eye(n - nh)
    return idx, coef, b, h


def bracket(idx, coef, n, x, y):
    out = np.zeros(n, dtype=complex)
    np.add.at(out, idx[:, 0], coef * x[idx[:, 1]] * y[idx[:, 2]])
    return out


def main():
    from strings4d import core_trinification as tri

    t0 = time.time()
    tri.levels()
    sp_ = tri.spectrum()
    m = sp_["m"]
    log("spectrum", round(time.time() - t0))
    d = c30.build_trinification_data()            # cached spectrum: only the metric is new
    log("data", round(time.time() - t0))
    uv = untwisted_vectors(m, tri.K)
    nu = [len(uv[j][0]) for j in (1, 2, 3)]
    cw_un = sp_["cw"]["untwisted"]
    flat = [w for j in (1, 2, 3) for w in uv[j][1]]
    assert len(flat) == len(cw_un) and all(np.allclose(a, b, atol=1e-6)
                                           for a, b in zip(flat, cw_un, strict=True))
    planes = [j for j in (1, 2, 3) for _ in range(nu[j - 1])]
    planes += [0] * (len(d["sectors"]) - len(planes))
    d["planes"] = planes
    log("untwisted per plane", nu)
    frozen = json.loads(c30.TRI_DATA.read_text())
    same = (frozen["q12"] == d["q12"] and frozen["labels"] == d["labels"]
            and frozen["sectors"] == d["sectors"])
    d["same_as_core30"] = bool(same)
    log("same as core30_trinification.json:", same)
    idx, coef, b, h = structure(m, tri.K)
    n = b.shape[0]
    # invariance check on random elements: B([x, y], z) = B(x, [y, z])
    rng = np.random.default_rng(3)
    xs = [rng.normal(size=n) + 1j * rng.normal(size=n) for _ in range(3)]
    lhs = bracket(idx, coef, n, xs[0], xs[1]) @ b @ xs[2]
    rhs = xs[0] @ b @ bracket(idx, coef, n, xs[1], xs[2])
    d["invariance_check"] = float(abs(lhs - rhs) / max(abs(lhs), 1))
    log("invariance", d["invariance_check"])
    vec = [y / np.sqrt(np.real(np.vdot(y, h @ y))) for j in (1, 2, 3) for y in uv[j][0]]
    raw_vec = [y for j in (1, 2, 3) for y in uv[j][0]]
    dual = [dual_of(uv, j, i) for j in (1, 2, 3) for i in range(len(uv[j][0]))]
    q12 = np.array(d["q12"])
    off = [0, nu[0], nu[0] + nu[1]]
    cub = []
    for a in range(nu[0]):
        for c in range(nu[1]):
            tgt = -(q12[off[0] + a] + q12[off[1] + c])
            for e3 in range(nu[2]):
                k = off[2] + e3
                if np.array_equal(q12[k], tgt):
                    i, j = off[0] + a, off[1] + c
                    val = vec[i] @ b @ bracket(idx, coef, n, vec[j], vec[k])
                    t1 = raw_vec[i] @ b @ bracket(idx, coef, n, raw_vec[j], raw_vec[k])
                    t2 = dual[i] @ b @ bracket(idx, coef, n, dual[j], dual[k])
                    nrm = np.prod([raw_vec[t] @ b @ dual[t] for t in (i, j, k)])
                    inv = np.sqrt(abs(t1 * t2 / nrm))
                    cub.append([i, j, k, round(float(abs(val)), 8), round(float(inv), 8)])
    d["untwisted_cubics"] = cub
    log("untwisted cubic triples", len(cub), "nonzero", sum(c[3] > 1e-6 for c in cub),
        "invariant values", sorted({round(c[4], 4) for c in cub}))
    d["note"] = ("core-35: core30_trinification data + untwisted planes + exact untwisted cubic "
                 "coefficients |B(X1,[X2,X3])| (scripts/core35_tri_planes.py)")
    OUT.write_text(json.dumps(d))
    log("wrote", OUT, round(time.time() - t0))


if __name__ == "__main__":
    main()
