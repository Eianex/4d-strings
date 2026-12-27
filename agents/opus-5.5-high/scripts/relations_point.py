# ruff: noqa: E501
r"""The two neutral holomorphic numbers J1, J2 at a vacuum of B565D9970A05 with every pair massive and three massive families (task relations).

J1 = mu det Ye  Prod(M_L) Prod(M_e) M_W / ( det Yd Prod(M_d) Prod(M_Q) M_8^4 |g1| |g2| )            (g1, g2: the two eaten e directions; their product is the square of the mass of the broken vector)
J2 = K det of Q Q Q L x mu^4 Prod(M_L) Prod(M_Q) M_W^2 / ( det Yu det Yd Prod(M_u) Prod(M_d) M_8^3 ),   K = Tr k1 [k2, k3],  k_a the octet of flavour made of the coefficient of Q Q Q L_a (direct + triplets)
All masses in units of the string scale (1/sqrt(alpha')).
Three tests: (1) complexified gauge transformations of the vevs (every hidden charge, also those not kept by D = 0): all factors move, J1 and J2 must not;
(2) draws of the couplings that are not calculated; (3) a walk along the vacua of one W.
Run: python FILE T23.pkl OUT.json [WALK STEPS]
"""

import json
import sys
import time

import a2cubed_28_joint_walk as wk
import a2cubed_alist_walk as aw
import a2cubed_b8_walk as bw
import b565_walk as bz
import numpy as np

EPS = np.zeros((3, 3, 3))
for a, b, c in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
    EPS[a, b, c], EPS[a, c, b] = 1, -1
ln = lambda x: float(np.log(np.abs(x)).sum())  # noqa: E731


def cubic(k):
    """Tr k1 [k2, k3] of k_ijk,a (i, j symmetric): the flavour invariant with every Q three times and every L once."""
    k = (k + k.transpose(1, 0, 2, 3)) / 2
    m = [np.einsum("ljk,ijk->li", EPS, k[:, :, :, a]) for a in range(3)]
    return np.trace(m[0] @ (m[1] @ m[2] - m[2] @ m[1]))


def logs(p, v, t=None, g=None):
    """{name: ln} of every factor of J1 and J2 at the vevs V, or from the tensors T and the eaten directions G."""
    d, t = p.d, p.tensors(v) if t is None else t
    ph = d["phase"]
    sv = lambda m: np.linalg.svd(m, compute_uv=False)  # noqa: E731
    od, ev, ob, eb = p.co["d"] == ph["d"], p.co["d"] != ph["d"], p.r["d"] == ph["d"], p.r["d"] != ph["d"]
    lq, mo, me = bw.null(t["MQ"], 3), t["Md"][np.ix_(ob, od)], t["Md"][np.ix_(eb, ev)]
    ld = bw.null(mo, 3)
    g1, g2 = g or (d["vec"][0][0] @ v, d["vec"][0][1] @ v)
    m = t["Me"]
    p2, p1 = aw.perp([g1], m.shape[1], 1), aw.perp([g2], m.shape[0], 1)
    m = p1.T @ m @ p2
    le = p2 @ bw.null(m, m.shape[1] - m.shape[0])
    ml = t["ML"]
    hu, hd, mu, rest, _ = p.higgs(ml[np.ix_(p.oh, p.ol)])
    mm = ml[np.ix_(p.r["L"] != ph["Hu"], p.co["L"] == ph["L"])]
    ll = bw.null(mm, 3)
    yu, yd, ye = np.einsum("abc,ai,c->ib", t["yu"], lq, hu), np.einsum("abc,ai,bj,c->ij", t["yd"], lq, ld, hd), np.einsum("abc,ai,bj,c->ij", t["ye"], ll, le, hd)
    a = t["A"] + t["A"].transpose(1, 0, 2) * (1 - np.eye(len(t["A"]))[:, :, None])
    ff = t["F"] + t["F"].transpose(1, 0, 2, 3) * (1 - np.eye(len(t["F"]))[:, :, None, None])
    ex = np.einsum("abd,ds,cls,ai,bj,ck,lm->ijkm", a, np.linalg.pinv(me).T, t["B"], lq, lq, lq, ll) if t["B"].shape[2] == me.shape[0] else None
    fd = np.einsum("abcl,ai,bj,ck,lm->ijkm", ff, lq, lq, lq, ll)
    k = fd - ex if ex is not None else fd
    return {"mu": ln(mu), "det Yu": ln(sv(yu)), "det Yd": ln(sv(yd)), "det Ye": ln(sv(ye)), "L": ln(rest) + ln(sv(mm)), "e": ln(sv(m)), "d": ln(sv(mo)) + ln(sv(me)), "Q": ln(sv(t["MQ"])),
            "octet": ln(2 * t["Moctet"].ravel()), "W": ln(2 * t["MW3"].ravel()), "vector^2": ln(np.linalg.norm(g1)) + ln(np.linalg.norm(g2)), "QQQL": ln(cubic(k)), "largest QQQL": float(np.log(np.abs(k).max())), "smallest pair": float(np.log(min(sv(mm).min(), sv(m).min(), sv(mo).min(), sv(me).min())))}


LEGS = {"MQ": ("Qb", "Q"), "Md": ("db", "d"), "Me": ("eb", "e"), "ML": ("H", "L"), "MW3": ("W", "W"), "Moctet": ("8", "8"), "yu": ("Q", "u", "Hu"), "yd": ("Q", "do", "Hd"), "ye": ("Ll", "e", "Hd"), "A": ("Q", "Q", "dbe"), "B": ("Q", "Ll", "de"), "F": ("Q", "Q", "Q", "Ll")}


def exact(p, v, rng):
    """Change of ln J1 and ln J2 under a complexified gauge transformation with a random direction in the space of hidden charges, with the two approximations of `logs` removed: the Higgs
    block made exactly singular (mu = 0; its value counts apart) and the masses and Yukawas of e made exactly zero on the eaten directions (random charged couplings do not know the broken root).
    The weights of the charged fields are read off the change of every entry of every tensor (additive to 1e-12), not taken from a list."""
    d, m, ph = p.d, p.m, p.d["phase"]
    th = rng.normal(size=m.Q.shape[1])
    t0, t1 = p.tensors(v), p.tensors(v * np.exp(m.Q @ th / np.abs(m.Q @ th).max() * 1.5))
    sub = {"Hu": ("H", p.oh), "Hd": ("L", p.ol), "Ll": ("L", np.flatnonzero(p.co["L"] == ph["L"])), "do": ("d", np.flatnonzero(p.co["d"] == ph["d"])), "de": ("d", np.flatnonzero(p.co["d"] != ph["d"])), "dbe": ("db", np.flatnonzero(p.r["d"] != ph["d"]))}
    size = {"Q": 4, "Qb": 1, "u": 3, "d": len(p.co["d"]), "db": len(p.r["d"]), "e": len(p.co["e"]), "eb": len(p.r["e"]), "L": len(p.co["L"]), "H": len(p.r["L"]), "W": 1, "8": 1}
    at = dict(zip(size, np.cumsum([0, *size.values()])[:-1], strict=True))
    row, y = [], []
    for k, legs in LEGS.items():
        for i in np.argwhere((np.abs(t0[k]) > 1e-30) & (np.abs(t1[k]) > 1e-30)):
            r = np.zeros(sum(size.values()))
            for x, z in zip(i, legs, strict=True):
                f, at_x = (z, x) if z not in sub else (sub[z][0], sub[z][1][x])
                r[at[f] + at_x] += 1
            row.append(r)
            y.append(np.log(np.abs(t1[k][tuple(i)] / t0[k][tuple(i)])))
    row, y = np.array(row), np.array(y)
    s = np.linalg.lstsq(row, y, rcond=None)[0]
    miss = float(np.abs(row @ s - y).max())
    a = t0["ML"][np.ix_(p.oh, p.ol)]
    q, sg, w = np.linalg.svd(a)
    mu = sg[-1]
    t0["ML"][np.ix_(p.oh, p.ol)] = a - mu * np.outer(q[:, -1], w[-1])
    g = [z @ v for z in d["vec"][0]]
    for b, side in ((g[0], 1), (g[1], 0)):
        n = b / np.linalg.norm(b)
        t0["Me"] = t0["Me"] - np.outer(t0["Me"] @ n, n.conj()) if side else t0["Me"] - np.outer(n.conj(), n @ t0["Me"])
        if side:
            t0["ye"] = t0["ye"] - np.einsum("abc,b,d->adc", t0["ye"], n, n.conj())
    f = {k: s[at[k] : at[k] + size[k]] for k in size}
    t2 = {}
    for k, legs in LEGS.items():
        z = t0[k].copy()
        for ax, x in enumerate(legs):
            w = f[x] if x not in sub else f[sub[x][0]][sub[x][1]]
            z = z * np.exp(w).reshape([-1 if i == ax else 1 for i in range(z.ndim)])
        t2[k] = z
    out = []
    for t, gg in ((t0, g), (t2, [g[0] * np.exp(-f["e"]), g[1] * np.exp(-f["eb"])])):
        x = logs(p, v, t, gg)
        x["mu"] = 0.0
        out.append(x)
    q0, _, w0 = np.linalg.svd(t0["ML"][np.ix_(p.oh, p.ol)])
    q2, _, w2 = np.linalg.svd(t2["ML"][np.ix_(p.oh, p.ol)])
    out[1]["mu"] = float(np.log(abs(q2[:, -1].conj() @ (np.exp(f["H"][p.oh])[:, None] * np.outer(q0[:, -1], w0[-1]) * np.exp(f["L"][p.ol])) @ w2[-1].conj())))
    return {"additive to": miss, "moved": {k: out[1][k] - out[0][k] for k in out[0]}, "J": [b - a for a, b in zip(j(out[0]), j(out[1]), strict=True)]}


W1 = {"mu": 1, "det Ye": 1, "L": 1, "e": 1, "W": 1, "det Yd": -1, "d": -1, "Q": -1, "octet": -4, "vector^2": -1}
W2 = {"QQQL": 1, "mu": 4, "L": 1, "Q": 1, "W": 2, "det Yu": -1, "det Yd": -1, "d": -1, "octet": -3}


def j(x):
    return [sum(w[k] * x[k] for k in w) for w in (W1, W2)]


def main(path, out, steps=60):
    t0 = time.time()
    d, m, p = bz.setup(path, 8)
    r = json.loads((bz.ru.DATA / "b565_vacua.json").read_text())["B565D9970A05 class 23, seed 1, degree 8"]
    m.draw(np.random.default_rng(r["seed"]))
    v = np.array([complex(*z) for z in r["v"]])
    V = float((m.residual(wk.real(v), 8)[0] ** 2).sum())
    print("V as stored", V, "tensors", {k: s for k, s in d["shape"].items()}, "| fields on", int((np.abs(v) > 0).sum()), flush=True)
    res = {"V": V}
    p.draw(np.random.default_rng(100))
    base, rows = logs(p, v), []
    print("point", {k: round(x, 2) for k, x in base.items()}, "ln J1, J2", j(base))
    rng = np.random.default_rng(1)
    for _ in range(5):                                                      # (1)
        rows.append(exact(p, v, rng))
        print("complexified gauge", {k: round(z, 2) for k, z in rows[-1]["moved"].items()}, "| change of ln J", rows[-1]["J"], "additive to", rows[-1]["additive to"], flush=True)
    res["gauge"], rows = rows, []
    for s in range(100, 130):                                               # (2)
        p.draw(np.random.default_rng(s))
        x = logs(p, v)
        rows.append(x | {"J": j(x), "forces": float(np.min(p.numbers(v)["forces"]))})
    res["draws"] = rows
    show("draws of the couplings", rows)
    p.draw(np.random.default_rng(100))
    rows, y, on = [], v.copy(), np.abs(v) > 0                                # (3)
    size, z = 0.1, wk.real(v)
    for s in range(int(steps)):
        f, ja = m.residual(z, 8)
        _, sg, w = np.linalg.svd(ja)
        k = int((sg > 1e-9 * sg[0]).sum())
        g = np.r_[on, on].astype(float)
        nul = w[k:]
        u = nul.T @ (nul @ (rng.normal(size=len(z)) * g * np.maximum(np.abs(z), 0.01)))
        new = z + size * u / np.abs(u).max() * np.abs(z).max()
        for _ in range(40):
            f, ja = m.residual(new, 8)
            if (f**2).sum() < 1e-31:
                break
            new = new - np.linalg.pinv(ja, rcond=1e-9) @ f
        if (f**2).sum() > 1e-29 or np.abs(new).max() > 0.6:
            size /= 1.5
            continue
        z, n = new, len(new) // 2
        y = z[:n] + 1j * z[n:]
        x = logs(p, y)
        rows.append(x | {"J": j(x), "forces": float(np.min(p.numbers(y)["forces"])), "V": float((f**2).sum()), "largest vev": float(np.abs(y).max())})
        if s % 10 == 0:
            print("walk", s, round(size, 4), "J", [round(q, 2) for q in j(x)], "forces", round(rows[-1]["forces"], 2), f"{time.time() - t0:.0f} s", flush=True)
    res["walk"] = rows
    show("walk along the vacua", rows)
    json.dump(res, open(out, "w"))


def show(name, rows):
    f = lambda z: f"{np.mean(z):.1f} +- {np.std(z):.1f}"  # noqa: E731
    print(name, len(rows), "| ln J1", f([r["J"][0] for r in rows]), "| ln J2", f([r["J"][1] for r in rows]), "| forces", f([r["forces"] for r in rows]), "|", {k: f([r[k] for r in rows]) for k in rows[0] if k not in ("J", "forces", "V")}, flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
