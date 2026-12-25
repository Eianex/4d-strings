# ruff: noqa: E501
r"""Task tuned-higgs: the walked point of 551D40AD725A (matter parity, character 39, a2cubed-filters-91 @ ee601730) solved again and judged with one tuned doublet.

Model, F and D: a2cubed_filters_walk.py (Fayet-Iliopoulos term with the octet counted right in that commit). First Newton back to F = D = 0 from the stored vevs with the same
coefficients of W; then draws of the mass and Yukawa coefficients, one entry of H_u - H_d changed so that its determinant is zero, and the points 5 to 8 of the report.
Protons: triplet exchange QQQL and uude at tree level, in units of sqrt(alpha'); the direct terms are NOT computed. Forces: two loops, chosen copies by tuned_higgs_count.least;
the string thresholds of this content are unknown, those of B8CDD4279DA2 are used. Run in the scripts folder of that commit: python FILE WALKS.json NAME DRAWS OUT.json [K of W] [natural: judge also the draws where no entry can be tuned by a factor 1/3 to 3, with mu as it comes]
"""

import itertools
import json
import sys

import a2cubed_filters_all as al
import a2cubed_filters_protect as pr
import a2cubed_filters_walk as wa
import numpy as np
import tuned_higgs_count as tc
import tuned_higgs_draws as td

GEV = 1.22e18 * 1.12
TYPE = {"octet octet": "8", "sixb six": "6", "W3 W3": "T", "Qb Q": "Q", "db d": "d", "ub u": "u", "eb e": "e", "H L": "L", "Xb X": "X"}
EPS = {p: np.linalg.det(np.eye(3)[list(p)]) for p in itertools.permutations(range(3))}
PROTON = {"Q Q db": (("Q", (0, 1, 1)), ("Q", (1, -1, -1)), ("db", (-1, 0, 0))), "u e db": (("u", (0, -1, 0)), ("e", (0, 0, 0)), ("db", (0, 1, 0))),
          "u d d": (("u", (0, -1, 0)), ("d", (-1, 1, 0)), ("d", (1, 0, 0)))}


def tensors(m, con, km, rng, vv):
    """Couplings of two light fields to a heavy triplet, all terms up to km vevs."""
    out, ix = {}, {j: n for n, j in enumerate(con.neutral[a] for a, _ in m.even)}
    pos = {i: n for n, i in enumerate(m.on)}
    for o, w in PROTON.items():
        lg = [[(k, con.comp(k, *z)) for k in con.by[r]] for r, z in w]
        x = np.zeros([len(z) for z in lg], complex)
        for t in np.ndindex(*x.shape):
            if sum(m.val[m.v.c.top[lg[a][i][0]]] for a, i in enumerate(t)) % m.p:
                continue
            for n in range(km + 1):
                for z in m.f.terms([lg[a][i][1] for a, i in enumerate(t)], n):
                    p = [pos.get(ix[j]) for j in z]
                    if None not in p:
                        x[t] += np.exp(rng.uniform(-np.log(3), np.log(3)) + 2j * np.pi * rng.random()) * vv[p].prod()
        out[o] = x
    return out


def main(walks, name, draws, out, kw=6, natural=""):
    r0 = json.load(open(walks, encoding="utf8"))[name]
    key, p, km = r0["key"], 2, r0["KM"]
    c = pr.Vac(key).c
    chi, h, el = next(z for z in al.characters(c, p) if z[0].tolist() == r0["chi"] and al.TYPE.get((p, *z[1:])) == r0["symmetry"])
    m = wa.Model(key, p, chi, h, el, int(kw), km, r0["seed"], 1e16)
    con = m.v.ru
    keys = [list(m.even[i][0]) for i in range(m.N)]
    m.on = [keys.index(k) for k in r0["on"]]
    m.n = len(m.on)
    m.table(con, {con.neutral[a]: n for n, (a, _) in enumerate(m.even)}, km)
    y0 = np.array(r0["v"]).T.ravel()
    res, _ = m.eq(y0)
    print("stored point: |F|", f"{np.linalg.norm(res[: 2 * m.N]):.1e}", "|D|", f"{np.linalg.norm(res[2 * m.N :]):.1e}", "FI term", f"{np.linalg.norm(m.b) / 2**0.5:.1e}")
    y, v = y0, np.inf
    for i in range(400):  # Model.newton stops at 1e-22, which leaves false masses of size sqrt(V); here V < 1e-30 is asked for
        r, j = m.eq(y)
        v = float((r**2).sum())
        if v < 1e-32:
            break
        d = np.linalg.pinv(j, rcond=1e-8 if i < 200 else 1e-6) @ r
        y = y - d * min(1, 0.1 / np.abs(d).max())
    size = lambda y: np.hypot(y[: m.n], y[m.n :])  # noqa: E731
    z = size(y)
    info = {"stored: |F|, |D|, FI": [float(np.linalg.norm(res[: 2 * m.N])), float(np.linalg.norm(res[2 * m.N :])), float(np.linalg.norm(m.b) / 2**0.5)], "V after Newton": v, "degree of W": int(kw),
            "largest |v| before, after": [float(size(y0).max()), float(z.max())], "largest change of one vev": float(np.abs(y - y0).max()), "fields on (above 1e-4 of the largest)": int((z > 1e-4 * z.max()).sum()),
            "U(1) broken": int(np.linalg.matrix_rank(m.a[:, np.array(m.on)[z > 1e-4 * z.max()]], 1e-7)), "needed": m.v.c.rk - 4}
    print(info, flush=True)
    if v > 1e-30:
        print("V above 1e-30: the point is not used")
        json.dump(info, open(out, "w", encoding="utf8", newline="\n"), indent=1, default=float)
        return
    vc = np.r_[y[: m.n] + 1j * y[m.n :], 1]
    rng = np.random.default_rng(7328)
    s0, sh = m.slot["H L"], m.shape["H L"]
    ph = [np.array([m.val[i] % p for i in z[1]]) for z in m.legs["H L"]]
    a, b = np.flatnonzero(ph[0] == m.hu), np.flatnonzero(ph[1] == m.hd)
    deg = (m.mono < m.n).sum(1)
    q0 = m.slot["Q u H"]
    cubic = (deg == 0) & (m.where >= q0) & (m.where < q0 + np.prod(m.shape["Q u H"]))
    rec = []
    tries = tuned = 0
    while len(rec) < int(draws) and tries < 30 * int(draws):
        tries += 1
        co = np.exp(rng.uniform(-np.log(3), np.log(3), len(m.where)) + 2j * np.pi * rng.random(len(m.where)))
        co[cubic] *= 2 ** (1 / 3) / 2**0.5 / np.abs(co[cubic])
        x = co * vc[m.mono].prod(1)
        hl = np.zeros(m.size, complex)
        np.add.at(hl, m.where, x)
        hl = hl[s0 : s0 + sh[0] * sh[1]].reshape(sh)[np.ix_(a, b)]
        t = td.tune(hl, rng)
        if t is None and not natural:
            continue
        f = 1.0
        if t is not None:
            _, f, n, (i, j) = t
            co[m.where == s0 + a[i] * sh[1] + b[j]] *= f
            tuned += 1
        ma, yk = m.numbers(y, co)
        yk = {k: [1.12 * q for q in w] for k, w in yk.items()}
        d = {"natural mu": float(np.linalg.svd(hl, compute_uv=False)[-1] * GEV), "after": ma.pop("mu")[0] * GEV, "factor": abs(f), "masses": {TYPE[o]: sorted(q * GEV for q in w) for o, w in ma.items() if len(w)}, **yk}
        low = min(q for o, w in d["masses"].items() if o not in "8T" for q in w)
        j_ = {"5 masses": low > 2.5e3, "6 top": yk["up"][0] >= 0.4, "7a up": yk["up"][1] / yk["up"][0] <= 0.03 and yk["up"][2] / yk["up"][0] <= 1e-3, "7b bottom": 1e-3 <= yk["down"][0] / yk["up"][0] <= 0.1,
              "7c tau/bottom": 0.1 <= yk["lepton"][0] / yk["down"][0] <= 10, "7d rank 3": min(w[2] for w in yk.values()) > 1e-9}
        # triplet exchange
        te = tensors(m, con, min(km, 4), rng, vc)
        ten = np.zeros(m.size, complex)
        np.add.at(ten, m.where, co * vc[m.mono].prod(1))
        g = lambda o: ten[m.slot[o] : m.slot[o] + int(np.prod(m.shape[o]))].reshape(m.shape[o])  # noqa: B023, E731
        light = {}
        for o, w in (("Qb Q", "Q"), ("ub u", "u"), ("db d", "d"), ("eb e", "e")):
            light[w] = np.linalg.svd(g(o))[2][-3:].conj() if o in m.slot else np.eye(3)
        inv = np.linalg.pinv(g("db d"), rcond=1e-14)  # (d, db)
        odd = np.array([m.val[m.v.c.top[k]] % 2 for k in con.by["L"]]) == m.l
        ll = np.zeros((3, sh[1]), complex)
        i0 = np.flatnonzero(ph[0] == -m.l % p)
        j0 = np.flatnonzero(odd)
        ll[:, j0] = np.linalg.svd(g("H L")[np.ix_(i0, j0)])[2][-3:].conj() if len(i0) else np.eye(3, len(j0))
        qq = np.einsum("ijk,ai,bj->abk", te["Q Q db"], light["Q"], light["Q"])
        ql = np.einsum("idl,ai,cl->acd", g("Q d L"), light["Q"], ll)
        c5 = np.einsum("abk,dk,ced->abce", qq, inv, ql)
        ue = np.einsum("iek,ai,ce->ack", te["u e db"], light["u"], light["e"])
        ud = np.einsum("ide,ai,bd->abe", te["u d d"], light["u"], light["d"])
        r5 = np.einsum("ack,dk,bed->acbe", ue, inv, ud)
        d["QQQL by triplets"], d["uude by triplets"] = float(np.abs(c5).max()), float(np.abs(r5).max())
        d["judge"] = {k: bool(q) for k, q in j_.items()}
        rec.append(d)
    n = len(rec)
    info |= {"draws": tries, "tunable": tuned, "judged": n, "entries of the block by size, last draw": np.abs(hl).round(12).tolist()}
    if n:
        info["pass"] = {k: round(float(np.mean([d["judge"][k] for d in rec])), 3) for k in rec[0]["judge"]}
        info["5 to 7 together"] = float(np.mean([all(d["judge"].values()) for d in rec]))
        q = {k: td.quart([d[k] for d in rec]) for k in ("natural mu", "after", "factor", "QQQL by triplets", "uude by triplets")}
        q |= {f"{k} {i + 1}": td.quart([d[k][i] for d in rec]) for k in ("up", "down", "lepton") for i in range(3)}
        q |= {f"lightest {k} (GeV)": td.quart([d["masses"][k][0] for d in rec]) for k in rec[0]["masses"]}
        info["quantiles 5, 25, 50, 75, 95 %"] = q
        fo = [tc.least({1.0: {k: np.array(w) / GEV for k, w in d["masses"].items()}}, td.B8, 2) for d in rec[:20]]
        info["chosen copies needed, 20 draws"] = [next((j for j, w in enumerate(z) if w[0] <= 0.5), 99) for z in fo]
        info["examples"] = [z[-1] for z in fo[:4]]
    json.dump(info, open(out, "w", encoding="utf8", newline="\n"), indent=1, default=float)
    print(json.dumps(info, indent=1, default=float))


if __name__ == "__main__":
    main(*sys.argv[1:])
