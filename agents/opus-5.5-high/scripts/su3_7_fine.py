# ruff: noqa: E501
"""Refinement in 80 digits of a generic D = F = 0 point of the embedding CNcNNW (colour = Y1 + Y3bar, weak = X3,
right = X1, family = X2), written with explicit tensors apart from su3_7_vacuum.py (task su3-7-breaking).

Unknowns: A = delta x v, B1 B2 B3 C D2 with weak index 3 and right index 2 or 3, E2, F2 full, P1 = block (1 | 2 x 2),
P2 full, P3 = p diag(1, 1, -2).  D = 0 for all 48 generators, F = 0 for all components of all fields.
Run: python FILE            (writes data/su3_7_point.json)
"""

import json
from pathlib import Path

import mpmath as mp
import numpy as np
import su3_7_embed as se
import su3_7_flat as sf
import su3_7_read as sr
import su3_7_vacuum as sv

DATA = Path(__file__).parent.parent / "data"
mp.mp.dps = 80
EP = [(p, int(sv.EPS[p])) for p in np.ndindex(3, 3, 3) if sv.EPS[p]]
NAMES = ["A", "B1", "B2", "B3", "C", "D2", "E2", "F2", "P1", "P2", "P3"]


def zeros(shape, like):
    return np.full(shape, mp.mpc(0), dtype=object) if like else np.zeros(shape, complex)


def conj(x):
    return np.array([mp.conj(v) for v in x.ravel()], dtype=object).reshape(x.shape) if x.dtype == object else x.conj()


def unpack(x, m):
    """Real vector -> fields.  Matrices P are sum p_t T_t with kinetic term 2 tr P P^dagger."""
    n = len(x) // 2
    z = np.array([mp.mpc(a, b) for a, b in zip(x[:n], x[n:], strict=True)], dtype=object) if m else x[:n] + 1j * x[n:]
    it = iter(z)
    f = {"A": zeros((3, 3, 3), m)}
    v = [next(it) for _ in range(3)]
    for a in range(3):
        for j in range(3):
            f["A"][a, j, a] = v[j]
    for nm in ("B1", "B2", "B3", "C"):
        f[nm] = zeros((3, 3, 3), m)
        for p in (1, 2):
            for q in range(3):
                f[nm][p, q, 2] = next(it)
    f["D2"] = zeros((3, 3, 3), m)
    for j in range(3):
        for p in (1, 2):
            f["D2"][j, p, 2] = next(it)
    for nm in ("E2", "F2"):
        f[nm] = zeros((3, 3), m)
        for j in range(3):
            for q in range(3):
                f[nm][j, q] = next(it)
    a, b, c, d = (next(it) for _ in range(4))
    f["P1"] = zeros((3, 3), m)
    f["P1"][0, 0], f["P1"][1, 1], f["P1"][2, 2], f["P1"][1, 2], f["P1"][2, 1] = -2 * a, a + b, a - b, c, d
    f["P2"] = zeros((3, 3), m)
    for i in range(3):
        for j in range(3):
            if (i, j) != (2, 2):
                f["P2"][i, j] = next(it)
    f["P2"][2, 2] = -f["P2"][0, 0] - f["P2"][1, 1]
    a = next(it)
    f["P3"] = zeros((3, 3), m)
    f["P3"][0, 0] = f["P3"][1, 1] = a
    f["P3"][2, 2] = -2 * a
    assert next(it, None) is None
    return f


SIZE = 3 + 24 + 6 + 18 + 4 + 8 + 1


def moments(f, m):
    """Hermitian 3 x 3 matrices M_i = sum over fields of (phi phi^dagger), sign - and transposed for 3bar."""
    out = [zeros((3, 3), m) for _ in range(6)]
    use = {"A": ((0, 1), (1, 1), (2, 1)), "B1": ((3, 1), (4, 1), (5, 1)), "B2": ((3, 1), (4, 1), (5, 1)), "B3": ((3, 1), (4, 1), (5, 1)),
           "C": ((3, -1), (4, -1), (5, -1)), "D2": ((1, -1), (3, -1), (5, -1)), "E2": ((1, -1), (4, 1)), "F2": ((1, 1), (4, -1))}
    for nm, legs in use.items():
        x = f[nm]
        for ax, (i, s) in enumerate(legs):
            y = np.moveaxis(x, ax, 0).reshape(3, -1)
            g = y.dot(conj(y).T)
            out[i] = out[i] + (g if s > 0 else -g.T)
    for nm, i in (("P1", 3), ("P2", 4), ("P3", 5)):
        p, q = f[nm], conj(f[nm]).T
        out[i] = out[i] + 2 * (p.dot(q) - q.dot(p))
    for g in out:
        t = (g[0, 0] + g[1, 1] + g[2, 2]) / 3
        for k in range(3):
            g[k, k] = g[k, k] - t
    return out


def tri(x, y, m):
    out = zeros((3, 3, 3), m)
    for a, s in EP:
        for b, t in EP:
            for c, u in EP:
                out[a[0], b[0], c[0]] += s * t * u * x[a[1], b[1], c[1]] * y[a[2], b[2], c[2]]
    return out


def cof(e, m):
    out = zeros((3, 3), m)
    for a, s in EP:
        for b, t in EP:
            out[a[0], b[0]] += s * t * e[a[1], b[1]] * e[a[2], b[2]]
    return out / 2


def fterms(f, co, m):
    b, c = f["B3"], f["C"]
    out = [co["BBB"] * tri(f["B2"], b, m), co["BBB"] * tri(f["B1"], b, m)]
    f3, fc = co["BBB"] * tri(f["B1"], f["B2"], m), zeros((3, 3, 3), m)
    for i, nm in enumerate(("P1", "P2", "P3")):
        g, p = co[f"BCP{i + 1}"], f[nm]
        # P_{x x'} C_{x} B_{x'}
        f3 = f3 + g * np.moveaxis(p.T.dot(np.moveaxis(c, i, 0).reshape(3, 9)).reshape(3, 3, 3), 0, i)
        fc = fc + g * np.moveaxis(p.dot(np.moveaxis(b, i, 0).reshape(3, 9)).reshape(3, 3, 3), 0, i)
        k = g * np.moveaxis(c, i, 0).reshape(3, 9).dot(np.moveaxis(b, i, 0).reshape(3, 9).T)
        if i == 1:
            h = co["PEF2"]
            k = k + h * f["F2"].T.dot(f["E2"])
            out += [co["EEE2"] * cof(f["E2"], m) + h * f["F2"].dot(p), h * f["E2"].dot(p.T)]
        t = (k[0, 0] + k[1, 1] + k[2, 2]) / 3
        for r in range(3):
            k[r, r] = k[r, r] - t
        out.append(k)
    return [*out, f3, fc]


def residual(x, co, m=False, scale=1):
    f = unpack(x, m)
    r = [g.ravel() for g in moments(f, m)] + [g.ravel() for g in fterms(f, co, m)]
    r = np.concatenate(r)
    n = sum(abs(v) ** 2 for nm in NAMES for v in f[nm].ravel())
    if m:
        return np.array([v.real for v in r] + [v.imag for v in r] + [n - scale], dtype=object)
    return np.concatenate([r.real, r.imag, [n - scale]])


def pack(md, phi):
    """Field vector of su3_7_flat (basis of generators for P) -> real vector of the unknowns, by a linear fit."""
    want = []
    for nm in NAMES:
        at, _, d = md.blocks[nm]
        y = phi[at : at + int(np.prod(d))]
        want.append((sum(p * t for p, t in zip(y, sf.GM, strict=True)) if nm[0] == "P" else y).ravel())
    want = np.concatenate(want)
    cols = []
    for k in range(SIZE):
        e = np.zeros(2 * SIZE)
        e[k] = 1
        f = unpack(e, False)
        cols.append(np.concatenate([f[nm].ravel() for nm in NAMES]))
    c, *_ = np.linalg.lstsq(np.array(cols).T, want, rcond=None)
    print("fit of the fields by the explicit pattern:", np.abs(np.array(cols).T @ c - want).max())
    return np.concatenate([c.real, c.imag])


def main():
    md = sf.Model()
    sup = sv.Super(md)
    emb, ys = sr.pick(2)
    pr = sv.Problem(md, sup, emb, ys)
    assert "".join(emb) == "CNcNNW" and len(pr.tags) == SIZE
    rng = np.random.default_rng(5)
    z, r = pr.solve(rng.normal(size=SIZE) + 1j * rng.normal(size=SIZE))
    x = pack(md, pr.basis @ z)
    co = sup.co
    scale = float(residual(x, co, scale=0)[-1])
    print("start: |D, F| in the first code", r, "in this one", np.abs(residual(x, co, scale=scale)).max())
    jac = np.array([(residual(x + e, co, scale=0) - residual(x - e, co, scale=0)) / 2 for e in np.eye(2 * SIZE)]).T
    s = np.linalg.svd(jac, compute_uv=False)
    rank = int((s > 1e-9).sum())
    print("Jacobian rank", rank, "of", 2 * SIZE, "real unknowns; smallest kept and largest dropped", s[rank - 1], s[rank] if rank < len(s) else None)
    inv = np.linalg.pinv(jac, rcond=1e-10)
    xm = np.array([mp.mpf(float(v)) for v in x], dtype=object)
    com = {k: mp.mpf(v) for k, v in co.items()}
    im = np.array([[mp.mpf(float(v)) for v in row] for row in inv], dtype=object)
    for k in range(12):
        rm = residual(xm, com, True, mp.mpf(scale))
        v = sum(a * a for a in rm)
        print("step", k, "V =", mp.nstr(v, 5), flush=True)
        if v < mp.mpf(10) ** -110:
            break
        xm = xm - im.dot(rm)
    # masses again at the refined point (double precision of a point correct to 80 digits)
    f = unpack(np.array([float(v) for v in xm]), False)
    phi = np.zeros(md.dim, complex)
    for nm in NAMES:
        at, _, d = md.blocks[nm]
        phi[at : at + int(np.prod(d))] = [2 * np.trace(t @ f[nm]) for t in sf.GM] if nm[0] == "P" else f[nm].ravel()
    cnt, sv_, _ = sv.light(md, sup, emb, ys, phi)
    ub, s1 = sf.unbroken(md, phi, 1e-9)
    print("unbroken", sf.structure(ub), "next singular value", s1[s1 > 1e-9].min(), "| massless:", sv.pretty(sv.multiplets(cnt)), "| gap", sv_[sv_ > 1e-9].min(), sv_[sv_ < 1e-9].max())
    (DATA / "su3_7_point.json").write_text(json.dumps({
        "what": "generic D = F = 0 point (all cubic terms, drawn coefficients), embedding CNcNNW; unknowns in the order of su3_7_fine.unpack", "coefficients": co, "V": mp.nstr(v, 5),
        "x": [mp.nstr(v, 60) for v in xm], "levels": [str(k) for k in se.levels(emb, ys)], "massless": sv.pretty(sv.multiplets(cnt)), "Jacobian rank": rank}, indent=0))


if __name__ == "__main__":
    main()
