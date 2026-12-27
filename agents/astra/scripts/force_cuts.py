"""Fixed-draw numerical diagnostic, B565 class 23. See notes/astra-force-rank.md."""

import json
import sys

import b565_top_rule_walk as tw
import mpmath as mp
import numpy as np
import relations_point as rp
import sym_invariants as si


def residual(m, v):
    q = mp.matrix(m.Q.tolist())
    f = [mp.mpc(0)] * len(v)
    for e, c in zip(m.x, m.c, strict=True):
        inds = np.repeat(np.arange(len(v)), e)
        if sum(v[i] == 0 for i in inds) > 1:
            continue
        for a, i in enumerate(inds):
            f[i] += complex(c) * mp.fprod(v[j] for b, j in enumerate(inds) if a != b)
    r = (
        [x.real for x in f]
        + [x.imag for x in f]
        + list((q.T * mp.matrix([abs(x) ** 2 for x in v]) - mp.matrix(m.xi.tolist())) / mp.sqrt(2))
    )
    for o in m.op:
        a = sum(
            v[i].conjugate() * complex(o[i, j]) * v[j] for i, j in zip(*np.nonzero(o), strict=True)
        )
        r.extend([a.real, a.imag])
    return r


def refine(m, v):
    mp.mp.dps = 55
    x = [mp.mpc(complex(a)) for a in v]
    on = np.flatnonzero(abs(v) > 0)
    for _ in range(4):
        f = residual(m, x)
        V = mp.fsum(a * a for a in f)

        if V < mp.mpf("1e-56"):
            break
        y = np.array(x, complex)
        j = m.residual(np.r_[y.real, y.imag], 9)[1][:, np.r_[on, on + len(x)]]
        dz = np.linalg.lstsq(j, -np.array(f, float), rcond=1e-12)[0]
        for i, a, b in zip(on, *np.split(dz, 2), strict=True):
            x[i] += complex(a, b)
    assert V < mp.mpf("1e-50")
    return x, float(V)


def project(d, m, p):
    c = rp.bz.ce.pr.Vac(d["key"]).ru
    vac = rp.bz.ce.pr.Vac(d["key"])
    val = rp.bz.al.even(vac.c, np.array(d["chi"]), 2)[0]
    d["parity"] = {k: int(val[i]) for k, i in vac.c.top.items()}
    gens = None
    mono, slots = si.table_monos(d, c, lambda t: tw.legs_of(d, c, t), gens, 9)
    sym = si.Sym(c, gens, mono, slots)
    at = {tuple(x): a for x, a in zip(m.x.tolist(), m.c, strict=True)}
    w = {}
    for i in np.flatnonzero(d["ten"] == d["names"].index("W")):
        if mono[i] is not None:
            x = d["pos"][i]
            w[int(i)] = at.pop(tuple(np.bincount(x[x < d["n"]], minlength=d["n"])), 0)
    assert not at
    fams = list(sym.families(9))
    a = p.c.copy()
    for family in fams:
        rows = family.rows
        vals, *_ = family.fit({}, {i: w[i] for i in rows if i in w}, a[rows])
        a[rows] = vals
    return a


def run(path, cut):

    d, m, p = rp.bz.setup(path, 9)
    r = json.loads((rp.bz.ru.DATA / "b565_vacua.json").read_text())[
        "B565D9970A05 class 23, seed 1, degree 8"
    ]
    m.draw(np.random.default_rng(1))
    p.draw(np.random.default_rng(100))
    v = np.array([complex(*z) for z in r["v"]])
    z = rp.wk.real(v)
    p.c = project(d, m, p)

    p.c[
        (d["pos"] < d["n"]).sum(1)
        + np.array([len(d["shape"][d["names"][i]]) if i else 0 for i in d["ten"]])
        > 9
    ] = 0
    a = {}
    for i in np.flatnonzero(d["ten"] == 0):
        x = d["pos"][i]
        e = tuple(np.bincount(x[x < d["n"]], minlength=d["n"]))
        if sum(e) <= 9 and abs(p.c[i]) > 1e-12:
            a[e] = p.c[i]
    m.x = np.array(list(a))
    m.c = np.array(list(a.values()))
    v[cut] = 0
    z = rp.wk.real(v)
    idx = np.flatnonzero(np.tile(v != 0, 2))
    for _ in range(60):
        f, j = m.residual(z, 9)
        if f @ f < 1e-24:
            break
        b = j[:, idx]
        norm = np.maximum(np.linalg.norm(b, axis=1), 1e-13)
        dz = np.linalg.lstsq(b / norm[:, None], -f / norm, rcond=1e-8)[0]
        z[idx] += dz

    v = z[: m.n] + 1j * z[m.n :]

    assert f @ f < 1e-22
    v0, V = refine(m, v)
    print(
        "cut",
        cut,
        "V",
        V,
        "small fields",
        [(i, float(abs(v0[i]))) for i in r["fields on"] if abs(v0[i]) < 1e-10],
    )


if __name__ == "__main__":
    run(sys.argv[1], int(sys.argv[2]))
