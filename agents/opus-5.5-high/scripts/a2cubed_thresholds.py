# ruff: noqa: E501
"""One-loop string thresholds of the a2cubed models (right part A2^3, theta of Z6-I, phi (1/3, -1/3, 0)).

Delta_a = int_F d^2 tau / tau_2 (B_a - b_a), B_a = -2 str r0^2 (Q_a^2 - t_a^2 / (4 pi tau_2)), t_a^2 = k_a / 2
(hep-th/9205070; N = 1). The model (lattice, shifts, constants c(g, h) of the 324 pairs) is class Model of
a2cubed_check_engine.py, whose spectra are the confirmed ones; the partition function is written here. There
every right rotation is a shift, except the swap N of two simple roots in planes 1 and 2. With U_g the
shift of g and jets (1, Q, Q^2) in the charges:
  g even, h even  sum over Gamma + U_g of e(U_h.(P - U_g / 2)), 24 left and 12 right free bosons
  g even, h odd   only the P kept by N; every reversed boson gives eta(t) / eta(2 t), not 1 / eta(t)
  g odd,  h even  the projections, d times; every reversed boson gives eta(t) / eta(t / 2)
  g odd,  h odd   the previous case for (g, h - g) at tau + 1
Left sums: product of block theta functions, summed over the glue words (prefix tree). Left and right are
joined by the class in Z3^3. Vectors up to norm BOUND, grouped by norm; nothing is fitted. Families of
sectors, each modular invariant: 0: N = 1; 1, 2, 3: g and h leave right plane 1, 2 or 3 fixed (N = 2).
The integral and the modular test are those of z3xz6_thresholds.py.

Files needed on PYTHONPATH: a2cubed_check_*.py (branch local-a2cubed-check), z3xz6_thresholds.py (branch
local-z3xz6-thresholds). Run: python FILE DEFINITIONS.json CONTENT:ORDER:TORSION:LIFT OUT.json
"""

import itertools
import json
import sys
import time

import a2cubed_check_engine as ce
import a2cubed_check_left as cl
import a2cubed_check_models as cm
import numpy as np
import z3xz6_thresholds as zt
from local_thresholds import eta

BOUND = 13.0
BATCH = 8


def norms(x, g):
    return np.einsum("ni,ij,nj->n", x, g, x)


class Partition:
    """raw(), full(), t2 and d are what zt.integrate and zt.modular_error use."""

    def __init__(self, model, dirs, bound=BOUND):
        self.m, self.lat, self.bound = model, model.lat, bound
        self.dirs = np.array(dirs, float).reshape(-1, 22)
        assert np.abs(self.dirs @ self.lat.nu - self.dirs).max(initial=0) < 1e-7
        self.d = len(self.dirs)
        self.t2 = np.einsum("ni,ij,nj->n", self.dirs, self.lat.gram, self.dirs)
        self.trees = {k: self.tree(k) for k in ("all", "fix", "half")}
        self.memo = {}

    # ---------------------------------------------------------------- glue words
    def tree(self, kind):
        """([blocks of one factor], [(parent, class) for each level], label of the last level)."""
        lat = self.lat
        w = np.array(list(itertools.product(range(3), repeat=len(lat.words)))) @ lat.words % 3
        w = w.reshape(-1, len(lat.kinds))
        lab = np.array(self.m.label(np.array([lat.word(x) for x in w])))
        if kind == "all":
            orb = [(i,) for i in range(len(lat.kinds))]
        else:
            orb = lat.orb
        if kind == "fix":
            ok = np.ones(len(w), bool)
            for i, p in enumerate(lat.perm):
                ok &= w[:, p] == lat.sign[i] * w[:, i] % 3
            w, lab = w[ok], lab[ok]
        if kind == "half":
            x = np.zeros((len(w), len(orb)), int)
            for j, o in enumerate(orb):
                if len(o) == 2:
                    x[:, j] = (w[:, o[0]] + lat.sign[o[1]] * w[:, o[1]]) % 3
                elif lat.sign[o[0]] == 1:
                    x[:, j] = w[:, o[0]]
            if self.m.nr:
                lab = lab[:, 2:]
            y = np.unique(np.hstack([x, lab]), axis=0)
            assert len(y) == len(np.unique(x, axis=0)), "the label is not a function of the image"
            w, lab = y[:, : len(orb)], y[:, len(orb) :]
        else:
            w = w[:, [o[0] for o in orb]]
        o = np.lexsort(w.T[::-1])
        w, lab = w[o], lab[o]
        levels, prev = [], np.zeros(len(w), int)
        for j in range(len(orb)):
            _, first, inv = np.unique(w[:, : j + 1], axis=0, return_index=True, return_inverse=True)
            levels.append((prev[first], w[first, j]))
            prev = inv.ravel()
        assert len(levels[-1][0]) == len(w)
        keys = sorted({tuple(x) for x in lab.tolist()})
        return orb, levels, keys, np.array([keys.index(tuple(x)) for x in lab.tolist()])

    # ---------------------------------------------------------------- left movers
    def tables(self, kind, a, ws):
        """One dictionary {class: Table} for each factor of the tree."""
        lat, out, bd = self.lat, [], self.bound
        for o in self.trees[kind][0]:
            i, k = o[0], lat.kinds[o[0]]
            at, g = lat.at[i], cl.cartan(k).astype(float)
            aa, ww, uu = a[at], ws[:, at] @ g, self.dirs[:, at] @ g
            tab = {}
            for c in range(1 if k == "8" else 3):
                off, scale, factor = aa + c * cl.CLASS1[k], 1, 1
                if len(o) == 2:  # p = (x, x nu) or half of it
                    scale = 2
                    if kind == "half":
                        off, factor = 2 * aa + c * cl.CLASS1[k], 0.5
                elif lat.sign[i] == -1 and kind != "all":
                    if c:
                        continue
                    n = cl.RK[k]
                    if kind == "fix":  # x = x flip: orbit sums of the simple roots
                        q = cl.echelon((np.eye(n) + np.eye(n)[cl.FLIP[k]]).astype(int))
                        q = np.array([r if (r % 2).any() else r // 2 for r in q], float)
                        assert abs(np.round(q) - q).max() == 0
                    else:
                        p = (np.eye(n) + np.eye(n)[cl.FLIP[k]]) / 2
                        q = cl.echelon(np.round(6 * np.vstack([p, cl.CLASS1[k] @ p])).astype(int))
                        q = q.astype(float) / 6
                    co = np.linalg.lstsq(q.T, aa, rcond=None)[0]
                    assert np.abs(co @ q - aa).max() < 1e-7
                    y = cl.closest(q @ g @ q.T, co, bd) @ q
                    tab[c] = zt.Table(y, norms(y, g), ww, uu)
                    continue
                y = cl.closest(g, off, bd / scale / factor**2) * factor
                tab[c] = zt.Table(y, scale * norms(y, g), scale * ww, scale * uu)
            out.append(tab)
        return out

    def left(self, g, ws, one, kind, tau):
        """{label: [len(ws), points, 1 + D]}, jets (1, Q^2)."""
        key = (g, one, kind)
        if key not in self.memo:
            self.memo.clear()
            self.memo[key] = self.tables(kind, self.m.shift(g)[:22], ws)
        tabs, (_, levels, keys, lab) = self.memo[key], self.trees[kind]
        t, d, n = tau + 1 if one else tau, self.d, self.lat.n
        val = [{c: x(t) for c, x in tab.items()} for tab in tabs]
        out = np.zeros((len(keys), len(ws), len(t), 1 + 2 * d), complex)
        for i in range(len(ws)):
            x = None
            for (par, cls), v in zip(levels, val, strict=True):
                f = np.zeros((3, len(t), 1 + 2 * d), complex)
                for c, y in v.items():
                    f[c] = y[i]
                x = f[cls] if x is None else zt.times(x[par], f[cls], d)
            for k in range(len(keys)):
                out[k, i] = x[lab == k].sum(0)
        e = eta(t)
        osc = e**-24.0
        if kind == "fix":
            osc = osc * (e**2 / eta(2 * t)) ** n
        if kind == "half":
            osc = osc * self.m.d * (e**2 / eta(t / 2)) ** n
        out = np.concatenate([out[..., :1], out[..., 1 + d :]], -1) * osc[None, None, :, None]
        return dict(zip(keys, out, strict=True))

    # ---------------------------------------------------------------- right movers
    def right(self, g, ws, one, kind, tau):
        """{label: [len(ws), points]}: planes times (V - S) with r0^2, before conjugation."""
        t, m = tau + 1 if one else tau, self.m
        u, pl = m.shift(g)[22:], []
        for i in range(3):
            a, w = u[2 * i : 2 * i + 2], ws[:, 22 + 2 * i : 24 + 2 * i] @ cl.A2
            if m.sw[i] and kind != "all":
                k = np.arange(-40, 41) / (2 if kind == "half" else 1) + a[0]
                y = np.stack([k, k], 1)
                y = {0: y[norms(y, cl.A2) <= self.bound]}
            else:
                y = {
                    c: cl.closest(cl.A2.astype(float), a + c * ce.W1, self.bound) for c in range(3)
                }
            pl.append({c: zt.Table(x, norms(x, cl.A2), w)(t)[..., 0] for c, x in y.items()})
        box = np.array(list(itertools.product(range(-4, 6), repeat=4)), float) - np.round(u[6:])
        vec, spin = box[box.sum(1) % 2 == 1], box - 0.5
        spin = spin[np.round(spin.sum(1)) % 2 == 0]
        r = np.vstack([vec, spin]) + u[6:]
        sg = np.r_[np.ones(len(vec)), -np.ones(len(spin))] * r[:, 0] ** 2
        nr = (r**2).sum(1)
        ok = (nr <= self.bound) & (sg != 0)
        f = np.exp(2j * np.pi * (ws[:, 28:] @ r[ok].T)) * sg[ok]
        f = f @ np.exp(1j * np.pi * np.outer(nr[ok], t)) / eta(t) ** 12
        if kind == "fix":
            f = f * (eta(t) ** 2 / eta(2 * t)) ** m.nr
        if kind == "half":
            f = f * (eta(t) ** 2 / eta(t / 2)) ** m.nr
        out = {}
        if kind == "half" and m.nr:
            return {(c,): f * pl[0][0] * pl[1][0] * pl[2][c] for c in range(3)}
        for lb, cs in m.right["glue"].items():
            for c in cs:
                if all(c[i] in pl[i] for i in range(3)):
                    x = pl[0][c[0]] * pl[1][c[1]] * pl[2][c[2]]
                    out[lb] = out.get(lb, 0) + f * x
        return out

    # ---------------------------------------------------------------- sums over sectors
    def family(self, g, h):
        r = np.array([self.m.W[0][28:], self.m.W[1][28:]])
        a = np.array([g, h]) @ r[:, 1:]
        fixed = [i for i in range(3) if np.abs(a[:, i] - np.round(a[:, i])).max() < 1e-7]
        return None if len(fixed) == 3 else fixed[0] + 1 if fixed else 0

    def raw(self, tl, tr=None, half=True):
        """[4 families, points, 1 + D] of -2 str r0^2 (1, Q^2); arguments as in z3xz6_thresholds.py.
        `half`: one of each pair of sectors g, g^-1 (the terms of (g, h) and of the inverses agree)."""
        avg, met = tr is not None, self.m.met
        rt = tr.ravel() if avg else tl
        out = np.zeros((4, tr.shape[1] if avg else len(tl), 1 + self.d), complex)
        for g in ce.G18:
            gi = (-g[0] % 6, -g[1] % 3)
            if half and gi < g:
                continue
            mult = 2 if half and gi != g else 1
            for odd in (0, 1):
                hs = [h for h in ce.G18 if h[0] % 2 == odd]
                hs = [(h, f) for h in hs if (f := self.family(g, h)) is not None]
                if not hs:
                    continue
                one = bool(odd and g[0] % 2)
                kind = "half" if g[0] % 2 else "fix" if odd else "all"
                ug = self.m.shift(g)
                ws = np.array([self.m.shift(h) - (ug if one else 0) for h, _ in hs])
                pre = [self.m.c[g, h] for h, _ in hs] - ws @ met @ ug / 2
                pre = -2 * mult / 18 * np.exp(2j * np.pi * pre)
                right = self.right(g, ws, one, kind, rt)
                fam = np.array([f for _, f in hs])
                for s in range(0, len(tl), BATCH):
                    cut = slice(s, s + BATCH)
                    left = self.left(g, ws, one, kind, tl[cut])
                    for lb, x in left.items():
                        y = right.get(lb)
                        if y is None:
                            continue
                        y = y.conj()
                        for f in set(fam.tolist()):
                            i = np.flatnonzero(fam == f)
                            if avg:
                                z = y[i].reshape(len(i), *tr.shape)[:, cut]
                                out[f] += np.einsum("w,wzk,wzt->tk", pre[i], x[i], z) / len(tl)
                            else:
                                out[f, cut] += np.einsum("w,wzk,wz->zk", pre[i], x[i], y[i, cut])
        return out

    full = zt.Partition.full

    def coefficients(self, hs, bs, mult=6):
        """B(h, hbar): [4 families, g even or odd, len(hs), len(bs), 1 + D], the coefficient of
        q^h conj(q)^hbar in raw(), h and hbar in sixths. Discrete Fourier transform with 6 mult
        points; left movers at Im tau = 3/2, right movers at 1."""
        n = 6 * mult
        tl, tr = 6 * np.arange(n) / n + 1.5j, 6 * np.arange(n) / n + 1j
        wl = np.exp(-2j * np.pi * np.outer(np.array(hs) / 6, tl)) / n
        wr = np.exp(-2j * np.pi * np.outer(np.array(bs) / 6, tr)) / n
        met = self.m.met
        out = np.zeros((4, 2, len(hs), len(bs), 1 + self.d), complex)
        for g in ce.G18:
            gi = (-g[0] % 6, -g[1] % 3)
            if gi < g:
                continue
            for odd in (0, 1):
                hh = [h for h in ce.G18 if h[0] % 2 == odd]
                hh = [(h, f) for h in hh if (f := self.family(g, h)) is not None]
                if not hh:
                    continue
                one = bool(odd and g[0] % 2)
                kind = "half" if g[0] % 2 else "fix" if odd else "all"
                ug = self.m.shift(g)
                ws = np.array([self.m.shift(h) - (ug if one else 0) for h, _ in hh])
                pre = [self.m.c[g, h] for h, _ in hh] - ws @ met @ ug / 2
                pre = -2 * (1 if gi == g else 2) / 18 * np.exp(2j * np.pi * pre)
                right = self.right(g, ws, one, kind, tr)
                left = {}
                for s in range(0, n, BATCH):
                    x = self.left(g, ws, one, kind, tl[s : s + BATCH])
                    for lb, y in x.items():
                        z = np.einsum("hz,wzk->whk", wl[:, s : s + BATCH], y)
                        left[lb] = left.get(lb, 0) + z
                for lb, x in left.items():
                    if lb in right:
                        y = (right[lb] @ wr.T).conj()
                        for i, (_, f) in enumerate(hh):
                            out[f, g[0] % 2] += pre[i] * x[i][:, None] * y[i][None, :, None]
        return out


# -------------------------------------------------------------------- models and directions


def directions(sp, fr, sm_only=False):
    """Names, vectors t with charge = p.t, levels 2 t^2: colour, weak, Y, the hidden
    SU(2)s and an orthogonal basis of the other U(1)s (level 1); all in I x Q."""
    lat = sp.lat
    a, b, w, f = fr
    y = f - (4 * a + 2 * b) / 3 - w
    names, out = ["colour", "weak", "Y"], [a / lat.ip(a, a), w / lat.ip(w, w), y]
    if sm_only:
        out = np.array(out)
        return names, out, np.array([2, 2, 10 / 3])
    r = np.array([q for q in sp.gauge if any(q)], float).reshape(-1, 22) / cm.U
    hid = r[(np.abs(lat.ip(r, a)) + np.abs(lat.ip(r, b)) + np.abs(lat.ip(r, w))) < 1e-6]
    while len(hid):
        z = hid[0]
        near = np.abs(lat.ip(hid, z)) > 1e-6
        assert near.sum() == 2, "hidden factor larger than SU(2)"
        names.append("hidden SU(2)")
        out.append(z / lat.ip(z, z))
        hid = hid[~near]
    span = [*out, b]
    for v in lat.I:
        s = np.array(span)
        v = v - np.linalg.solve(lat.ip(s, s), lat.ip(s, v)) @ s
        if lat.ip(v, v) > 1e-6:
            v = v / np.sqrt(2 * lat.ip(v, v))
            span.append(v)
            names.append(f"U1 {len(out)}")
            out.append(v)
    out = np.array(out)
    lev = 2 * np.einsum("ni,ij,nj->n", out, lat.gram, out)
    return names, out, lev


def spectrum_b(sp, dirs):
    """sum of Q^2 over the chiral multiplets minus 3 times the same over the vectors."""
    n = np.array(list(sp.chiral.values()), float)
    v = np.array(list(sp.gauge), float) / cm.U @ sp.lat.gram @ np.array(dirs).T
    b = np.array([n @ sp.dots(t) ** 2 for t in dirs])
    return b - 3 * np.array(list(sp.gauge.values()), float) @ v**2


def load(path, spec):
    row, order, tor, lift = map(int, spec.split(":"))
    _, m, mod, fr = next(iter(cm.models(path, row, (order,), (tor,), (lift,))))
    return m, mod, fr


def analyse(name, mod, sp, names, dirs, lev, fine=True):
    t0 = time.time()
    p = Partition(mod, dirs)
    chir = spectrum_b(sp, dirs)
    err, _ = zt.modular_error(p)
    print(name, "modular errors T", err[0], "S", err[1], f"{time.time() - t0:.0f} s", flush=True)
    b, d, u, c0 = zt.integrate(p)
    print("  b error", np.abs(b.sum(0) - chir).max(), f"{time.time() - t0:.0f} s", flush=True)
    res = {
        "directions": names,
        "level": lev.tolist(),
        "b": chir.tolist(),
        "b by family": b.tolist(),
        "Delta/k": (d.sum(0) / lev).tolist(),
        "Delta/k by family": (d / lev).tolist(),
        "common part of Delta/k by family (-1/(8 pi tau_2) term)": (u / 2).tolist(),
        "neutral massless part by family": c0.tolist(),
        "vectors, chirals": [sum(sp.gauge.values()), sum(sp.chiral.values())],
        "modular errors T, S": err,
        "b error": float(np.abs(b.sum(0) - chir).max()),
    }
    if fine:
        _, d2, _, _ = zt.integrate(p, (14, 14, 12, 28), 60.0)
        res["mesh change of Delta/k"] = float(np.abs((d2 - d).sum(0) / lev).max())
    for i, nm in enumerate(names):
        print(
            f"  {nm:13s} k {lev[i]:.5f} b {chir[i]:.4f} Delta/k {res['Delta/k'][i]:.8f} families",
            np.round(d[:, i] / lev[i], 6),
            "b/k",
            np.round(b[:, i] / lev[i], 5),
        )
    print(
        "  neutral", np.round(c0, 6), "common", u / 2, "mesh", res.get("mesh change of Delta/k"),
        f"{time.time() - t0:.0f} s {cl.memory():.0f} MB", flush=True,
    )  # fmt: skip
    return res


def main(path, spec, out):
    m, mod, fr = load(path, spec)
    sp = cm.Spectrum(mod)
    names, dirs, lev = directions(sp, fr)
    res = analyse(f"content {spec}", mod, sp, names, dirs, lev)
    try:
        with open(out, encoding="utf8") as fo:
            old = json.load(fo)
    except FileNotFoundError:
        old = {}
    old[f"content {spec}"] = {"case": m["case"], "n": mod.lat.n, **res}
    with open(out, "w", encoding="utf8", newline="\n") as fo:
        json.dump(old, fo, indent=1)
        fo.write("\n")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf8")
    main(*sys.argv[1:])
