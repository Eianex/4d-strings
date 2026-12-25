# ruff: noqa: E501
"""Walk along the vacua (F = D = 0) of step 1 with SU(2)_R x U(1)_X unbroken (task lr-protected).

The code is a2cubed_alist_walk.py of branch opus-5.5-high/a2cubed-alist-walk @ 7ca871ae (put its a2cubed_alist_*.py on the path). Changed here:
 only the invariant singlets of SU(2)_R x U(1)_X are on, and the charges are taken in their span (the Fayet-Iliopoulos vector must lie in it);
 the lightest e pair, charged partner of chi and chi' under SU(2)_R, is left out of the masses and counted: it is eaten by W_R at v_R;
 forces: W_R with the eaten pair at v_R, free from 10 TeV to 1e17 GeV with 1/alpha_R(v_R) >= 1 (level 1, one light doublet pair: b_R = -5). v_R is one chosen number.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts:ALIST python FILE table WIDE2.json CEILING.json LINE OUT.pkl [KW KM KN]
     ... python FILE walk OUT.pkl SEED SECONDS OUT.json [K] [SCAN SECONDS] | summary OUT.json | higher ... as there
"""

import json
import pickle
import sys
from collections import Counter
from math import pi
from pathlib import Path
from types import SimpleNamespace

import a2cubed_28_joint as jt
import a2cubed_alist_walk as aw
import a2cubed_b8_walk as bw
import lr_protected_ceiling as lc
import lr_protected_survey as sv
import numpy as np
from scipy.optimize import least_squares

VR = 10 ** np.arange(4, 17.01, 0.25)
AR = 1.0                                                              # least 1/alpha_R(v_R)


def table(wide2, ceiling, line, out, *k):
    y = json.load(open(ceiling))[int(line)]
    c = lc.case(y["name"], wide2)
    st = sv.Step(c)
    w = st.weight(st.rho[y["rho"]])
    val = c.co @ np.array(y["chi"]) % 3
    mine = {q: int(val[i]) for q, i in c.top.items()}
    old = aw.al.even

    def even(vc, chi, p):
        v, e = old(vc, chi, p)
        assert {q: int(v[i]) for q, i in vc.top.items()} == mine, "numbering of the fields"
        return v, [z for z in e if not w[z[0]]]
    aw.al.even = even
    tmp = str(out) + ".line"
    with open(tmp, "w") as h:
        h.write(json.dumps({"key": y["name"], "chi": y["chi"], "symmetry": y["symmetry"], "net N": y["net N"]}) + "\n")
    try:
        aw.table(tmp, 0, out, *k)
        with open(out, "rb") as h:
            d = pickle.load(h)
        d["vec N"] = aw.eaten_n(d)
    finally:
        aw.al.even = old
    _, s, vh = np.linalg.svd(d["Q"], full_matrices=False)
    b = vh[s > 1e-8].T
    lost = float(np.linalg.norm(d["xi"] - b @ (b.T @ d["xi"])))
    print("rank of the charges", d["Q"].shape[1], "->", b.shape[1], "part of the Fayet-Iliopoulos vector outside", lost, flush=True)
    assert lost < 1e-9
    d |= {"Q": d["Q"] @ b, "xi": d["xi"] @ b, "line": int(line), "rho": y["rho"], "e weight": [w.get(z, 0) for z in lc.fields(y["name"], c).by["e"]]}
    with open(out, "wb") as h:
        pickle.dump(d, h)


class Phys(aw.Phys):
    """e pairs without the lightest one; forces with W_R at the best v_R."""

    def forces(self, r):
        f, w = self.f, r["vector"][r["vector"] > 1e-8]
        pairs = {aw.TYPE[k]: aw.MS * np.maximum(r[k], 1e-15) for k in self.kinds}
        g = f.f0 - sum(f.shift(k, np.log(m)) for k, m in pairs.items())
        if len(w):
            g = g + 2 * f.shift("e", np.log(aw.MS * w))
        one = f.shift("e", np.log(VR)[:, None])                        # (v_R, x, m_S, 3)
        a = np.abs(g[None] + 2 * one).max(3)
        run = f.x - 5 / 2 / pi * np.maximum(np.asarray(f.end)[None] - np.log(VR)[:, None], 0)
        a = np.where((run >= AR)[:, :, None], a, 99.0)
        i, j, k = np.unravel_index(int(a.argmin()), a.shape)
        return a.min((0, 1)), float(VR[i]), float(f.x[j]), float(run[i, j]), float(np.abs(g).max(2).min())

    def numbers(self, v):
        r = super().numbers(v)
        r["left e pair"] = float(r["e"][0])
        r["e"] = r["e"][1:]
        r["forces"], r["v_R"], r["x"], r["1/alpha_R"], r["miss without W_R"] = self.forces(r)
        return r


def fromsets(path, program, line, out, draws=3, starts=12, k=0, most=99):
    """F = D = 0 with exactly the fields of each set of lr_protected_program.py on, for several draws of W: first the set alone, then all fields with the rest at 1e-3."""
    d, m, p = aw.setup(path, k)
    at = {tuple(z): i for i, z in enumerate(d["keys"])}
    f = Path(out)
    rows = json.loads(f.read_text()) if f.exists() else []
    sets = [r for r in json.loads(Path(program).read_text()) if r["result"] == "found" and r["line"] == int(line)][:int(most)]
    for n, r in enumerate(sets):
        on = [at[tuple(z)] for z in r["set"]]
        h = [i for i, z in enumerate(aw.ce.pr.Vac(d["key"]).ru.by["H"]) if list(z) == r["H_u"]]
        for s in range(int(draws)):
            rng = np.random.default_rng(100 * n + s)
            m.draw(np.random.default_rng(s))
            m.seen = None
            for a in range(int(starts)):
                y = np.zeros(m.n)
                y0 = np.array(r["|v|^2"]) if a == 0 else 0.01 * np.exp(rng.choice([1, 2]) * rng.normal(size=len(on)))
                q = bw.jt.Joint.flat(SimpleNamespace(q=d["Q"][on], t=-d["xi"], y0=0.01), np.arange(len(on)), y0)
                if q is None or q.max() > 0.25:
                    continue
                y[on] = q
                rest = a % 2
                if rest:
                    y += 1e-6 * np.exp(rng.normal(size=m.n)) * (y == 0)
                v = np.sqrt(y) * np.exp(2j * pi * rng.random(m.n))
                try:
                    v = m.solve(v, m.k, None if rest else on, 300)[0]
                    if not rest:
                        v = np.where(np.isin(np.arange(m.n), on), v, 0)
                    v, V = aw.wk.project(m, v, m.k, 40, aw.wk.CUT / 100, 1e-30)
                except np.linalg.LinAlgError:
                    continue
                on2 = np.abs(v) > aw.TINY
                rank = int(np.linalg.matrix_rank(m.Q[on2], 1e-6)) if on2.any() else 0
                q = {"set": n, "H_u row": h, "draw of W": s, "start": a, "V": V, "largest vev": float(np.abs(v).max()), "on": int(on2.sum()), "lost of the set": int((~on2[on]).sum()), "rank": rank, "of": m.Q.shape[1]}
                if V < 1e-24 and np.abs(v).max() < 0.6:
                    p.draw(np.random.default_rng(s))
                    x = p.numbers(v)
                    few = max(1e-13, 30 * V**0.5)
                    q |= {"broken": m.broken(np.where(on2, v, 0)), "massless": {t: int((x[t] < few).sum()) for t in p.kinds if (x[t] < few).any()}, "ranks": [int((x[t] > 1e-12).sum()) for t in ("yu", "yd", "ye")], "mu GeV": x["mu"] * aw.MS, "top weight": x["top weight"],
                          "miss": float(np.min(x["forces"])), "nu eV": x["neutrinos, eV"], "N light": x["N pairs without mass"], "v": [[float(z.real), float(z.imag)] for z in v]}
                rows.append(q)
        good = [q for q in rows if q["set"] == n and "massless" in q]
        full = [q for q in good if q["rank"] == q["of"]]
        print("set", n, "H_u", r["H_u"], "H_d", r["H_d"], len(on), "on; starts", sum(q["set"] == n for q in rows), "solved", len(good), "with all U(1) broken", len(full), "| massless", Counter(str(q["massless"]) for q in full).most_common(4), "| fields of the set lost", Counter(q["lost of the set"] for q in good).most_common(4), flush=True)
        f.write_text(json.dumps(rows, separators=(",", ":"), default=float) + "\n")


class Log:
    """F = D = 0 with every field of a set different from zero: v = exp(u), each equation divided by the norm of its own terms, so that fields cannot go to zero."""

    def __init__(self, m, on, lo=1e-4, hi=0.35):
        self.m, self.on, self.lo, self.hi = m, np.array(on), np.log(lo), np.log(hi)
        n, x = len(on), m.x
        ins = np.zeros(m.n, bool)
        ins[on] = True
        out = x[:, ~ins].sum(1)
        eq, ex, co = [], [], []
        for a in np.flatnonzero(out == 0):                               # v_i dW/dv_i
            for i in np.flatnonzero(x[a, on]):
                eq.append(int(on[i]))
                ex.append(x[a, on])
                co.append(m.c[a] * x[a, on[i]])
        for a in np.flatnonzero(out == 1):                               # dW/dv_i of a field that is off
            eq.append(int(np.flatnonzero(x[a] * ~ins)[0]))
            ex.append(x[a, on])
            co.append(m.c[a])
        self.names, self.eq = np.unique(eq, return_inverse=True)
        self.ex, self.co, self.k = np.array(ex, float), np.array(co), len(self.names)
        self.op = [o[np.ix_(on, on)] for o in m.op]
        self.op = [o for o in self.op if o.any()]
        assert n

    def __call__(self, z, jac=False):
        n = len(self.on)
        u = z[:n] + 1j * z[n:]
        t = self.co * np.exp(self.ex @ u)
        s = np.bincount(self.eq, t.real, self.k) + 1j * np.bincount(self.eq, t.imag, self.k)
        w = np.sqrt(np.bincount(self.eq, np.abs(t) ** 2, self.k))
        r = s / w
        a = np.exp(2 * z[:n])
        q = self.m.Q[self.on] / np.abs(self.m.xi).max()
        d = a @ q - self.m.xi / np.abs(self.m.xi).max()
        v = np.exp(u)
        o = [100 * (v.conj() @ m @ v) for m in self.op]
        up, dn = np.maximum(z[:n] - self.hi, 0), np.minimum(z[:n] - self.lo, 0)
        f = np.concatenate([r.real, r.imag, d, [y for x in o for y in (x.real, x.imag)], up, dn])
        if not jac:
            return f
        ds = np.zeros((self.k, n), complex)
        np.add.at(ds, self.eq, t[:, None] * self.ex)
        dw = np.zeros((self.k, n))
        np.add.at(dw, self.eq, (np.abs(t) ** 2)[:, None] * self.ex)       # d ln w / d Re u times w^2
        g = ds / w[:, None]
        gr = g - r[:, None] * dw / w[:, None] ** 2
        rows = [np.c_[gr.real, -g.imag], np.c_[gr.imag, g.real], np.c_[2 * a * q.T, np.zeros((q.shape[1], n))]]
        for m in self.op:
            x, y = 100 * v.conj() * (m @ v), 100 * (v.conj() @ m) * v
            j = np.r_[x + y, 1j * (y - x)]
            rows += [j.real[None], j.imag[None]]
        e = np.eye(n)
        return np.vstack([*rows, np.c_[e * (up > 0), 0 * e], np.c_[e * (dn < 0), 0 * e]])


def torus(path, program, line, out, draws=2, starts=10, k=6, most=99, nfev=400):
    """Vacua with every field of the set on, or the least normalised residual found."""
    d, m, p = aw.setup(path, k)
    at = {tuple(z): i for i, z in enumerate(d["keys"])}
    f = Path(out)
    rows = json.loads(f.read_text()) if f.exists() else []
    sets = [r for r in json.loads(Path(program).read_text()) if r["result"] == "found" and r["line"] == int(line)][:int(most)]
    for n, r in enumerate(sets):
        on, res = sorted(at[tuple(z)] for z in r["set"]), []
        for s in range(int(draws)):
            m.draw(np.random.default_rng(s))
            m.seen = None
            g, rng = Log(m, on), np.random.default_rng(s)
            for _ in range(int(starts)):
                q = bw.jt.Joint.flat(SimpleNamespace(q=d["Q"][on], t=-d["xi"], y0=0.01), np.arange(len(on)), 0.01 * np.exp(rng.choice([0.5, 1, 2]) * rng.normal(size=len(on))))
                if q is None:
                    continue
                z = least_squares(g, np.r_[np.log(np.maximum(q, 1e-8)) / 2, 2 * pi * rng.random(len(on))], lambda x, g=g: g(x, True), method="trf", x_scale=1.0, max_nfev=int(nfev))
                v = np.zeros(m.n, complex)
                v[on] = np.exp(z.x[: len(on)] + 1j * z.x[len(on):])
                res.append(2 * z.cost)
                if 2 * z.cost > 1e-12:
                    continue
                v, V = aw.wk.project(m, v, m.k, 40, aw.wk.CUT / 100, 1e-30)
                p.draw(np.random.default_rng(s))
                x = p.numbers(v)
                few = max(1e-13, 30 * V**0.5)
                rows.append({"set": n, "draw of W": s, "V": V, "largest vev": float(np.abs(v).max()), "least vev": float(np.abs(v[on]).min()), "on": int((np.abs(v) > 1e-9).sum()), "broken": m.broken(v), "massless": {t: int((x[t] < few).sum()) for t in p.kinds if (x[t] < few).any()},
                             "least mass": {t: float(x[t].min()) for t in p.kinds}, "ranks": [int((x[t] > 1e-12).sum()) for t in ("yu", "yd", "ye")], "mu GeV": x["mu"] * aw.MS, "top weight": x["top weight"], "miss": float(np.min(x["forces"])), "nu eV": x["neutrinos, eV"],
                             "N light": x["N pairs without mass"], "v": [[float(a.real), float(a.imag)] for a in v]})
                print("   ", {a: b for a, b in rows[-1].items() if a != "v"}, flush=True)
        print("set", n, "H_u", r["H_u"], "H_d", r["H_d"], len(on), "on; normalised residual, sorted", [float(f"{a:.1e}") for a in sorted(res)[:8]], "solved", sum(a < 1e-12 for a in res), "of", len(res), flush=True)
        f.write_text(json.dumps(rows, separators=(",", ":"), default=float) + "\n")


def patch():
    aw.Phys = Phys
    old = aw.brief
    aw.brief = lambda r: old(r) | {"v_R": float(f"{r['v_R']:.0e}"), "1/a_R": round(r["1/alpha_R"], 1), "no W_R": round(r["miss without W_R"], 1)}
    show = aw.show

    def more(name, q):
        show(name, q)
        rows = q["draws of masses"]
        print("   v_R", [float(f"{r['v_R']:.0e}") for r in rows[:6]], "1/alpha_R", [round(r["1/alpha_R"], 1) for r in rows[:6]], "miss", [round(float(np.min(r["forces"])), 2) for r in rows[:6]], "without W_R", [round(r["miss without W_R"], 2) for r in rows[:6]], "e pair left", f"{max(r['left e pair'] for r in rows):.0e}", flush=True)
    aw.show = more


if __name__ == "__main__":
    patch()
    assert bw and jt
    {"table": table, "fromsets": fromsets, "torus": torus, "walk": aw.run, "higher": aw.higher, "summary": aw.summary}[sys.argv[1]](*sys.argv[2:])
