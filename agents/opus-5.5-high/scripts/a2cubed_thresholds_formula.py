# ruff: noqa: E501
"""Second method for a2cubed_thresholds.py: Delta_a from a few coefficients, by modular forms.

1. The right-moving functions of the class span exactly M_1(Gamma(6)), dimension 6 = X + Y:
   X = {theta_0, theta_1}(tau) of A2 (2 functions, exponents 0, 1/3), Y = the same at 2 tau, tau / 2 and
   (tau + 1) / 2 (4 functions, exponents 0, 2/3, 1/2, 1/6). Pairs with g and h even use X only.
2. So B = B_X + B_Y with left partners of weight 1 (charged) and -1 (neutral). Their polar and constant
   coefficients B(h, hbar) fix them: X: (-1, 0), (-2/3, 1/3), (0, 0); Y: (-1, 0), (-5/6, 1/6), (-1/2, 1/2),
   (-1/3, 2/3), (0, 0). The X and Y parts at hbar = 0 are told apart by hbar = 1: conj theta_0 =
   1 + 6 q + ..., conj theta_0(2 tau) = 1 + 0 q + ...
3. Delta_a is linear in these numbers. The constants are the integrals of a basis of forms (`constants`).

Run: python FILE constants OUT.json | python FILE test DEFINITIONS.json CONSTANTS.json THRESHOLDS.json OUT.json SPEC ...
     python FILE scan DEFINITIONS.json CONSTANTS.json OUT.json ROW,ROW,...
"""

import json
import sys
import time

import a2cubed_check_models as cm
import a2cubed_thresholds as at
import numpy as np
import z3xz6_thresholds as zt
import z3xz6_thresholds_formula as zf

M = np.array([1, 2])
ROWS = {  # name: (h, hbar) in sixths
    "X2/3": (-4, 2), "Y5/6": (-5, 1), "Y1/2": (-3, 3), "Y1/3": (-2, 4),
}  # fmt: skip


def gamma02(tau, swapped):
    """(eps, E4): the generators of the modular forms of Gamma_0(2), weights 2 and 4; swapped: |S."""
    e4 = zf.forms(tau)[3]
    if swapped:
        return zf.forms(tau / 2)[2] / 2 - zf.forms(tau)[2], e4
    return 2 * zf.forms(2 * tau)[2] - zf.forms(tau)[2], e4


def monomials(weight, tau, swapped):
    a, b = gamma02(tau, swapped)
    return [a ** (weight // 2 - 2 * i) * b**i for i in range(weight // 4 + 1)]


def basis(charged, tl, tr):
    """Elementwise in tl, tr: the basis functions of B_X and B_Y (one row each) and the number of X rows."""
    th, d, _, e4, e6, dl = zf.forms(tl)
    rt = zf.forms(tr)[0].conj()
    x, y = M @ (th * rt), M @ (d * rt)
    out = [e4**3 * x, dl * x, e4 * e6 * y] if charged else [e4 * e6 * x, e4**2 * y]
    out = [f / dl for f in out]
    nx = len(out)
    wa, wc = (12, 10) if charged else (10, 8)
    parts = [[], []]
    for shift, swapped in ((0, False), (0, True), (1, True)):
        t, u, s = tl + shift, tr + shift, 0.5 if swapped else 2
        a, b = zf.forms(s * t), zf.forms(s * u)[0].conj()
        x, y = M @ (a[0] * b), M @ (a[1] * b)
        if swapped:  # theta(2 tau)|S = theta(tau / 2) / 2, D theta (weight 3): 1 / 8; right: 1 / 2
            x, y = x / 4, y / 16
        parts[0].append([f * x / dl for f in monomials(wa, t, swapped)])
        parts[1].append([f * y / dl for f in monomials(wc, t, swapped)])
    for p in parts:
        out += list(np.sum(p, 0))
    return np.array(out), nx


class Forms:
    """The interface that zt.integrate needs. One family for each neutral form (direction: E2 / 12 times it,
    t^2 = 1) or for each charged form (t^2 = 0)."""

    def __init__(self, charged):
        self.charged, self.d, self.t2 = charged, 1, np.array([0.0 if charged else 1.0])

    def both(self, tl, tr):
        f = basis(self.charged, tl, tr)[0]
        if self.charged:
            return np.stack([0 * f, f], -1)
        return np.stack([f, f * zf.forms(tl)[2] / 12], -1)

    def raw(self, tl, tr=None):
        if tr is None:
            return self.both(tl, tl)
        return sum(
            self.both(np.full(tr.shape[1], t), r) for t, r in zip(tl, tr, strict=True)
        ) / len(tl)

    full = zt.Partition.full

    def coefficients(self, n=36):
        """[forms, 7, 7, 2] at (h, hbar) = (-6..0, 0..6) / 6."""
        tl = 6 * np.arange(n) / n + 1.5j
        tr = 6 * np.arange(n) / n + 1j
        a, b = (x.ravel() for x in np.meshgrid(tl, tr, indexing="ij"))
        f = self.both(a, b).reshape(-1, n, n, 2)
        wl = np.exp(-2j * np.pi * np.outer(np.arange(-6, 1) / 6, tl)) / n
        wr = np.exp(-2j * np.pi * np.outer(np.arange(7) / 6, tr)).conj() / n
        out = np.einsum("hz,fzyk,by->fhbk", wl, f, wr)
        assert np.abs(out.imag).max() < 1e-7
        return out.real


def data(c, k):
    """The eight numbers of one column k of a table [..., 7, 7, D] of coefficients:
    X: vacuum, X2/3, const; Y: vacuum, Y5/6, Y1/2, Y1/3, const."""

    def at(h, b):
        return c[..., h + 6, b, k]

    vx, cx = at(-6, 6) / 6, at(0, 6) / 6
    p = {n: at(*x) for n, x in ROWS.items()}
    return np.stack(
        [vx, p["X2/3"], cx, at(-6, 0) - vx, p["Y5/6"], p["Y1/2"], p["Y1/3"], at(0, 0) - cx], -1
    )


NAMES = ["X vacuum", "X2/3", "X const", "Y vacuum", "Y5/6", "Y1/2", "Y1/3", "Y const"]
CONST = [2, 7]


def constants():
    """Vectors z (charged data) and w (neutral data): Delta_a = z . (data_a) + t_a^2 w . (neutral data)."""
    fc, fn = Forms(True), Forms(False)
    cc, cn = fc.coefficients(), fn.coefficients()
    ic, i_n = (zt.integrate(f)[1][:, 0] for f in (fc, fn))
    ic2, in2 = (zt.integrate(f, (14, 14, 12, 28), 60.0)[1][:, 0] for f in (fc, fn))
    print("mesh", np.abs(ic - ic2).max(), np.abs(i_n - in2).max(), "sizes", np.abs(ic).max())
    a = data(cc, 1)  # [forms, 8]: charged forms
    rk = np.linalg.matrix_rank(a, tol=1e-6)
    z, res = np.linalg.lstsq(a, ic2, rcond=1e-9)[0], None
    print("charged forms", len(a), "rank", rk, "defect", np.abs(a @ z - ic2).max())
    n0, n1 = data(cn, 0), data(cn, 1)
    rn = np.linalg.matrix_rank(n0, tol=1e-6)
    _, s, v = np.linalg.svd(n0)
    res = v[rn:]  # linear relations among the neutral data
    # Delta(neutral form with E2hat / 12) minus the charged part with the same data = t^2 w . n0
    w = np.linalg.lstsq(n0, in2 - n1 @ z, rcond=1e-9)[0]
    print("neutral forms", len(n0), "rank", rn, "singular values", s)
    print("defect", np.abs(n0 @ w - (in2 - n1 @ z)).max())
    return z, w, res


def predict(z, w, c, t2):
    """Delta_a of every direction from the coefficient table of a model, [7, 7, 1 + D]."""
    n = data(c, 0)
    return np.array([z @ data(c, 1 + i) + t * (w @ n) for i, t in enumerate(t2)]), n


def table(mod, dirs):
    """Coefficient table [7, 7, 1 + D] of a model, families added, and the split of (0, 0) by the parity of g."""
    p = at.Partition(mod, dirs)
    c = p.coefficients(range(-6, 1), range(7))
    assert np.abs(c.imag).max() < 1e-6
    return c.real.sum((0, 1)), c.real[:, :, 6, 0].sum(0)


def closed(n, a, k):
    """The closed formula; n, a: neutral and charged data. The vacuum numbers of X and Y are -7/3, -2/3."""
    al = {1: 2 * np.log(2), 4: 2 * np.log(5), 5: np.log(3), 6: 2 / 3 * np.log(2)}
    hh = {1: 2 / 3, 4: 5 / 6, 5: 1 / 2, 6: 1 / 3}
    out = C0 * (a[2] + a[7]) + np.log(2) / 3 * a[7] + Y0 * k
    return out - sum(al[i] * (a[i] - hh[i] * k / 2 * n[i]) for i in al)


C0 = 0.0680012223003
Y0 = -8.6144821  # replaced by the value of the constants file


def report(tag, spec, c, par, t2, lev, z, w, chir=None):
    pred, n = predict(z, w, c, t2)
    a = np.array([data(c, 1 + i) for i in range(len(t2))])
    cl = np.array([closed(n, x, k) for x, k in zip(a, lev, strict=True)])
    assert np.abs(cl - pred).max() < 1e-6, (cl, pred)
    # vacuum numbers and the rule for the neutral constants
    assert abs(n[0] + 7 / 3) < 1e-6 and abs(n[3] + 2 / 3) < 1e-6, n
    assert np.abs(a[:, [0, 3]]).max() < 1e-6
    rule = n[2] + n[7] - (188 - 9 * n[1] - 24 * n[4] - 4 * n[5] - n[6])
    assert abs(rule) < 1e-5, rule
    return pred, n, a


def test(defs, thr, specs, z, w):
    polar = []
    with open(thr, encoding="utf8") as fo:
        th = json.load(fo)
    th = th.get("partition function", th)  # data/a2cubed_thresholds.json or a run of a2cubed_thresholds.py
    for spec in specs:
        t0 = time.time()
        m, mod, fr = at.load(defs, spec)
        sp = cm.Spectrum(mod)
        names, dirs, lev = at.directions(sp, fr)
        c, par = table(mod, dirs)
        pred, n, a = report("", spec, c, par, lev / 2, lev, z, w)
        old = th[f"content {spec}"]
        assert old["directions"] == names and np.abs(np.array(old["level"]) - lev).max() < 1e-6
        diff = np.abs(pred / lev - old["Delta/k"]).max()
        print(
            spec,
            len(lev),
            "directions, largest |formula - integral| of Delta/k",
            diff,
            f"{time.time() - t0:.0f} s",
        )
        print("  neutral data", dict(zip(NAMES, n.round(6).tolist(), strict=True)))
        for i in range(4):
            print("  ", names[i], dict(zip(NAMES, a[i].round(6).tolist(), strict=True)), flush=True)
        cols = [1, 4, 5, 6]
        polar.append(
            {
                "model": f"content {spec}",
                "largest |formula - integral| of Delta/k": float(diff),
                "n (2/3, 5/6, 1/2, 1/3)": n[cols].round(9).tolist(),
                "beta": a[:, 7].round(9).tolist(),
                "P (2/3, 5/6, 1/2, 1/3)": a[:, cols].round(9).tolist(),
            }
        )
    return polar


def scan(defs, z, w, rows, out):
    """Colour, weak and Y of the listed three-family models; torsion and order of the planes: the content nearest to the
    index of the author among those with three net families (both names of the planes)."""
    with open(defs, encoding="utf8") as fo:
        models = json.load(fo)["models"]
    res = []
    for row in rows:
        want = {k: v for k, v in models[row]["content [left, conjugate]"].items()}
        best, seen = None, []
        for tag, _, mod, fr in cm.models(defs, row, (0, 1), (0, 1, 2), (0,)):
            sp = cm.Spectrum(mod)
            con = cm.content(sp, fr)
            net = cm.net(con)
            if sorted(net.values()) not in ([3] * 5, [-3] * 5) or len(net) != 5:
                continue
            flip = -1 if min(net.values()) < 0 else 1
            dist = 0
            for key, (x, y) in want.items():
                t = tuple(int(u) for u in key.strip("()").split(","))
                if not any(t):  # the index does not see neutral pairs well
                    continue
                tc = (t[1], t[0], t[2], -t[3])
                l0, r0 = (con[t], con[tc]) if flip == 1 else (con[tc], con[t])
                dist += abs(l0 - x) + (abs(r0 - y) if t != tc else 0)
            seen.append(dist)
            if best is None or dist < best[0]:
                best = dist, tag, mod, fr, sp, con, flip
        if best is None:
            print(row, "no torsion with three families", flush=True)
            continue
        dist, tag, mod, fr, sp, con, flip = best
        names, dirs, lev = at.directions(sp, fr, sm_only=True)
        c, par = table(mod, dirs)
        pred, n, a = report("", row, c, par, lev / 2, lev, z, w)
        b = at.spectrum_b(sp, dirs)
        ok = np.abs(b - c[6, 0, 1:]).max()
        cnt = [sum(sp.gauge.values()), sum(sp.chiral.values())]
        assert ok < 1e-6, (b, c[6, 0, 1:])
        assert abs(cnt[1] - 3 * (cnt[0] + 2) - c[6, 0, 0]) < 1e-6
        res.append(
            {
                "content row": row,
                "(order, torsion, lift)": list(tag),
                "case, n": [models[row]["case"], mod.lat.n],
                "vectors, chirals": cnt,
                "neutral polar numbers (X2/3, Y5/6, Y1/2, Y1/3)": n[[1, 4, 5, 6]].round(6).tolist(),
                "charged ones, for colour, weak, Y": a[:, [1, 4, 5, 6]].round(6).tolist(),
                "b": b.round(6).tolist(),
                "beta": a[:, 7].round(6).tolist(),
                "b, sectors with g even, odd": par[:, 1:].round(6).tolist(),
                "Delta/k": (pred / lev).round(8).tolist(),
                "distance to the index content, all torsions with three families": [
                    int(x) for x in seen
                ],
                "content": {
                    str(tuple(k) if flip == 1 else (k[1], k[0], k[2], -k[3])): v
                    for k, v in con.items()
                },
            }
        )
        print(
            row,
            seen,
            cnt,
            res[-1]["neutral polar numbers (X2/3, Y5/6, Y1/2, Y1/3)"],
            b,
            a[:, 7],
            pred / lev,
            flush=True,
        )
        with open(out, "w", encoding="utf8", newline="\n") as fo:
            json.dump(res, fo, indent=1)
            fo.write("\n")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf8")
    np.set_printoptions(linewidth=180, suppress=True, precision=9)
    if sys.argv[1] == "constants":
        z, w, rel = constants()
        print(dict(zip(NAMES, z.round(10).tolist(), strict=True)))
        print(dict(zip(NAMES, w.round(10).tolist(), strict=True)))
        print("relations among the neutral data", rel)
        y0 = float(w @ [-7 / 3, 0, 168, -2 / 3, 0, 0, 0, 20] / 2)
        print("Y0", y0, "E6 class", w @ [-3, 0, 216, 0, 0, 0, 0, 0] / 2)
        with open(sys.argv[2], "w", encoding="utf8", newline="\n") as fo:
            json.dump({"data": NAMES, "z": z.tolist(), "w": w.tolist(), "Y0": y0}, fo, indent=1)
            fo.write("\n")
    else:
        with open(sys.argv[3], encoding="utf8") as fo:
            co = json.load(fo)
        z, w, Y0 = np.array(co["z"]), np.array(co["w"]), co["Y0"]
        if sys.argv[1] == "test":
            res = test(sys.argv[2], sys.argv[4], sys.argv[6:], z, w)
            with open(sys.argv[5], "w", encoding="utf8", newline="\n") as fo:
                json.dump(res, fo, indent=1)
                fo.write("\n")
        else:
            scan(sys.argv[2], z, w, [int(x) for x in sys.argv[5].split(",")], sys.argv[4])
