# ruff: noqa: E501
r"""Masses, forces, proton couplings of dimension 5 and neutrinos at a zero of m1_exact_full.py, several draws of the coefficients that are not calculated (task m1-exact).

Heavy colour triplets are integrated out exactly (all d and db together); the light neutrino matrix comes from the whole mass matrix of the neutral fields.  Forces: every mass as it comes out, no mass free;
the grid runs over the Peccei-Quinn-like scale x and m_S of a2cubed_28_joint.Forces (two scales, both told).
Bound used for the proton: kappa / (M_s m_S) x 2.7e-3 <= 1e-31 GeV^-2 (reports/local-wide2-chosen.md).
Run: python FILE LABELS.pkl FIELDS.pkl CACHE.json HIGH.json FULL.json DRAW TAG OUT.json CHARGED_DRAWS [MASS YUK]
"""

import json
import sys
import time

import a2cubed_28_joint as jt
import m1_exact_full as fu
import m1_exact_high as hi
import m1_exact_zeros as ez
import m1_m4_physics as ph
import m1_m4_score as sc
import numpy as np
import wide2_chosen_checks as wc

MS = 1.12 * 1.217e18
PIN = [("Q", "Qb"), ("d", "db"), ("e", "eb"), ("L", "H")]


class Point:
    def __init__(self, labels, p, y, seed, nm, ny):
        n = p.t.n
        self.p, self.nm, self.ny = p, nm, ny
        x = self.x = ph.Physics(labels, None, 0, seed, True, p)
        x.x = np.exp(y[:n] + 1j * y[n : 2 * n])
        self.m, self.c, self.b = p.ct.m, x.c, p.ct.m.lattice(p.t.on)
        self.st = {t: [j for j, z in enumerate(self.c.type) if z == t] for t in set(self.c.type)}
        self.red = lambda v: ez.reduce(self.b, v)
        self.li, self.mass = {}, {}
        for a, b in PIN:
            self.mass[a] = self.t(a, b, most=nm)
        self.light()

    def light(self, least=1e-12):
        for a, b in PIN:
            s = self.mass[a]
            for z, side in ((s.T, self.st[a]), (s, self.st[b])):
                cl, cols = [self.red(self.m.x[j]) for j in side], []
                for v in dict.fromkeys(cl):
                    ix = [i for i, w in enumerate(cl) if w == v]
                    q = ph.null(z[:, ix], least)
                    w = np.zeros((len(side), q.shape[1]), complex)
                    w[ix] = q
                    cols.append(w)
                self.li[self.c.type[side[0]]] = np.hstack(cols)
        self.li["u"] = np.eye(len(self.st["u"]))

    def t(self, *types, most):
        return self.x.tensor([self.st[k] for k in types], most, self.b).sum(0)


def late(q, types, s, light, high, most, keep=6, first=2):
    """Terms of the tensor S of the fields TYPES beyond MOST vevs, for the entries between light fields that are still zero: least monomials (integer programme). Adds them to S; [(fields, vevs)]."""
    p, m, x, out = q.p, q.m, q.x, []
    li = hi.List(m, p.t.on)
    for ix in np.ndindex(s.shape):
        f = [q.st[t][i] for t, i in zip(types, ix, strict=True)]
        if s[ix] or q.red(sum(m.x[j] for j in f)) != q.red(m.t) or any(z is not None and np.abs(z[i]).max(initial=0) < 1e-9 for z, i in zip(light, ix, strict=True)):
            continue
        key = " ".join(q.c.name[z] for z in f)
        if key not in high:
            mon, how = li.many(f, keep, seconds=90)
            high[key] = {"words": [e.tolist() for e in mon], "search": how}
        for e in high[key]["words"]:
            r = np.repeat(np.arange(p.t.n), e)
            if len(r) > most and p.t.ok([*f, *(p.t.on[z] for z in r)]):
                s[ix] += x.coef([*f, *(p.t.on[z] for z in r)], first) * np.prod(x.x[r])
                out.append((key, len(r)))
    return sorted(set(out), key=lambda z: z[1])


def top(z):
    return float(np.abs(z).max(initial=0))


def proton(q, hd, up=None):
    """Sizes of uude and QQQL among the light fields (string units), direct and through the heavy triplets.  UP: light up Yukawa matrix (Q, u); then also the entries without the top."""
    li, x = dict(q.li), {}
    if up is not None:                                                  # mass basis of the up quarks, the top first
        a, _, b = np.linalg.svd(up)
        li["Q"], li["u"] = li["Q"] @ a.conj(), b.conj().T
    lep = np.delete(li["L"], hd, 1)
    k = 3
    inv = np.linalg.pinv(q.mass["d"], rcond=1e-13)                      # rows db, columns d
    uude = np.einsum("abcd,ai,bj,ck,dl->ijkl", q.t("u", "u", "d", "e", most=k), li["u"], li["u"], li["d"], li["e"])
    x["uude direct"] = top(uude - uude.swapaxes(0, 1)) / 2
    x["QQQL direct"] = top(np.einsum("abcd,ai,bj,ck,dl->ijkl", q.t("Q", "Q", "Q", "L", most=k), li["Q"], li["Q"], li["Q"], lep))
    k = q.ny
    ue = np.einsum("abh,ai,bj->ijh", q.t("u", "e", "db", most=k), li["u"], li["e"])
    ud = np.einsum("abh,ai,bj->ijh", q.t("u", "d", "d", most=k), li["u"], li["d"])
    qq = np.einsum("abh,ai,bj->ijh", q.t("Q", "Q", "db", most=k), li["Q"], li["Q"])
    ql = np.einsum("abh,ai,bj->ijh", q.t("Q", "L", "d", most=k), li["Q"], lep)
    x["u e T, u d T, Q Q T, Q L T"] = [top(z) for z in (ue, ud, qq, ql)]
    r, w = np.einsum("ijh,hg,klg->ijkl", ue, inv, ud), np.einsum("ijh,hg,klg->ijkl", qq, inv, ql)
    r = (r - r.transpose(2, 1, 0, 3)) / 2                               # u e u d: antisymmetric in the two u (colour)
    x["uude by triplets"], x["QQQL by triplets"] = top(r), top(w)
    if up is not None:
        x["the same without the top"] = [top(r[1:, :, 1:]), top(w[1:, 1:, 1:])]
    x["dimension 4: u d d, Q L d, L L e"] = [top(np.einsum("ijh,hk->ijk", ud, li["d"])), top(np.einsum("ijh,hk->ijk", ql, li["d"])), top(np.einsum("abh,ai,bj,hk->ijk", q.t("L", "L", "e", most=k), lep, lep, li["e"]))]
    big = max(x[z] for z in ("uude direct", "QQQL direct", "uude by triplets", "QQQL by triplets"))
    x["least m_S of the bound, GeV"] = big * 2.7e-3 / 1e-31 / MS
    return x


def neutrinos(q, hu, hd):
    """Rank and sizes of L H_u N, masses of the N that couple, and the light matrix -Y M^+ Y^T v^2 in eV (tan beta large)."""
    neu, m = list(q.p.ct.neu), q.m
    lep = np.delete(q.li["L"], hd, 1)
    lc = {q.red(m.x[j]) for i, j in enumerate(q.st["L"]) if np.abs(lep[i]).max(initial=0) > 1e-9}
    h = q.st["H"][int(np.abs(q.li["H"][:, hu]).argmax())]
    need = {q.red(m.t - m.x[h] - np.array(v)) for v in lc}
    t = q.red(m.t)
    n0 = [j for j in neu if q.red(m.x[j]) in need]
    n1 = [j for j in neu if q.red(m.t - m.x[j]) in need]
    ns = sorted(set(n0) | set(n1))
    out = {"N that couple by classes": len(n0), "partners": len(n1), "L H_u allowed in K": sum(q.red(m.x[h] + np.array(v)) == q.red(0 * m.t) for v in lc), "L H_u allowed in W": sum(q.red(m.x[h] + np.array(v)) == t for v in lc)}
    if not n0:
        return out
    y = np.einsum("abc,ai,b->ic", q.x.tensor([q.st["L"], q.st["H"], ns], q.ny, q.b).sum(0), lep, q.li["H"][:, hu])
    mm = q.x.tensor([ns, ns], min(q.nm, 5), q.b).sum(0)
    mm = (mm + mm.T) / 2
    s = np.linalg.svd(mm, compute_uv=False)
    out |= {"Y": ph.numbers(y), "Majorana or pair masses, GeV": [float(f"{v * MS:.2g}") for v in s if v > 1e-13], "neutral fields without mass": int((s <= 1e-13).sum())}
    nul = ph.null(mm, 1e-12)
    out["coupling to neutral fields without mass"] = ph.numbers(y @ nul)
    out["light masses, eV"] = [float(f"{v * 174**2 / MS * 1e9:.3g}") for v in np.linalg.svd(y @ np.linalg.pinv(mm, rcond=1e-12) @ y.T, compute_uv=False)]
    return out


def forces(fo, masses, nothing=()):
    f = wc.forces_fit(fo, [("T" if k == "W" else k, max(v * MS, 1e3)) for k, z in masses.items() for v in z if not (k == "L" and v < 1e-10)], list(nothing), 1e3)
    return {"miss of 1/alpha": round(f[0], 2), "x": f[1], "m_S": float(f"{f[2]:.2g}"), "masses": f[3]}


def main(labels, fields, cache, high, src, draw, tag, out, draws, nm=7, ny=5):
    d, t0 = json.load(open(src)), time.time()
    ten = isinstance(d, list)                                           # a point of m1_exact_ten.py: TAG is its limit
    if ten:
        d = {"key": "3:35:[2, 2, 1]:u2.0:l6", "names": json.load(open(high))["3:35:[2, 2, 1]:u2.0:l6"]["names"], "draws": [z | {tag: z} for z in d if z["limit"] == float(tag)]}
    r = next(z for z in d["draws"] if z["draw"] == int(draw))
    v = np.array(r[tag]["vevs"])
    y = np.r_[v[:, 0], v[:, 1]]
    p = ez.problem(labels, fields, cache, d["names"], int(draw), 10 if ten else 8)
    fu.full(p, json.load(open(high))[d["key"]]["late equations"], int(draw))
    if ten:
        fu.drop(p, "4.2")
    assert np.abs(p.every(y)[0]).max() < 1e-9
    b = p.ct.m.lattice(p.t.on)
    _, light = p.ct.massless(b)
    res = {"key": d["key"], "names": d["names"], "vevs": r[tag]["vevs"], "couplings by classes, least number of vevs": [sc.proton(p.ct, p.ct.m, [list(p.ct.neu).index(j) for j in p.t.on], b, light, h) for h in light["H"]], "draws": []}
    print(res["couplings by classes, least number of vevs"], flush=True)
    fo, mons = jt.Forces(), {}
    c, red = p.t.c, lambda v: ez.reduce(b, v)
    (hc,) = light["H"]                                                  # the class of the only light H to every degree
    for s in range(int(draws)):
        q = Point(labels, p, y, 100 + s, int(nm), int(ny))
        added = {}
        for k in "QdeL":
            pr = next(z for z in PIN if z[0] == k)
            added[k] = late(q, pr, q.mass[k], [q.li[z] for z in pr], mons, int(nm))
        q.light(1e-15)
        hu = [i for i in range(q.li["H"].shape[1]) if red(p.ct.m.x[q.st["H"][int(np.abs(q.li["H"][:, i]).argmax())]]) == hc]
        hd = [i for i in range(q.li["L"].shape[1]) if red(p.ct.m.x[q.st["L"][int(np.abs(q.li["L"][:, i]).argmax())]]) == red(-np.array(hc))]
        assert len(hu) == 1 and len(hd) == 1, (hu, hd)
        hu, hd = hu[0], hd[0]
        lep = np.delete(q.li["L"], hd, 1)
        yuk, mat = {}, {}
        for tag, ty, l3 in (("up", ("Q", "u", "H"), [q.li["Q"], None, q.li["H"][:, [hu]]]), ("down", ("Q", "d", "L"), [q.li["Q"], q.li["d"], q.li["L"][:, [hd]]]), ("leptons", ("L", "e", "L"), [lep, q.li["e"], q.li["L"][:, [hd]]])):
            z = q.t(*ty, most=int(ny))
            cut = [w if w is None else np.where(np.abs(w).max(1, keepdims=True) > 1e-6, w, 0) for w in l3]
            added[tag] = late(q, ty, z, cut, mons, int(ny), 4, 3)
            w = [np.eye(z.shape[1]) if w is None else w for w in l3]
            mat[tag] = np.einsum("abc,ai,bj,c->ij", z, w[0], w[1], w[2][:, 0])
            yuk[tag] = ph.numbers(mat[tag])
        masses = {}
        for k in "QdeL":
            v = np.linalg.svd(q.mass[k], compute_uv=False)
            masses[k] = [float(z) for z in v[: len(v) - (k == "L")]]
        for k in ("W", "8"):
            j = p.ct.blocks[k][0]
            z = q.x.tensor([j, j], int(nm), b).sum(0)
            added[k] = late(q, (c.type[j[0]],) * 2, z, [None, None], mons, int(nm), 8)
            masses[k] = [2 * float(abs(z.sum()))]
        o = {"draw": 100 + s, "light": {k: v.shape[1] for k, v in q.li.items()}, "masses, GeV": {k: [float(f"{z * MS:.3g}") for z in w] for k, w in masses.items()}, **yuk, "H_u": [c.name[q.st["H"][i]] for i in np.flatnonzero(np.abs(q.li["H"][:, hu]) > 1e-6)], "H_d": [c.name[q.st["L"][i]] for i in np.flatnonzero(np.abs(q.li["L"][:, hd]) > 1e-6)],
             "terms beyond the first tensors": {k: [z[0] + f" ({z[1]} vevs)" for z in v[:8]] for k, v in added.items() if v}, "forces": forces(fo, masses), "proton": proton(q, hd, mat["up"]), "neutrinos": neutrinos(q, hu, hd)}
        res["draws"].append(o)
        print(json.dumps(o), f"{time.time() - t0:.0f} s", flush=True)
        json.dump(res, open(out, "w"))


if __name__ == "__main__":
    main(*sys.argv[1:])
