# ruff: noqa: E501
"""Stored vacua solved again with 113-bit numbers, equation by equation (task vacua-recheck, part 1).

A vacuum is a zero of F and D. V = sum |F|^2 + sum D^2 / 2 does not see an equation whose terms are all small, so every equation is divided here by the sum of the moduli of its own
terms (`Zero.system`); the unknowns are log v of the fields that are on, the fields that are off are exactly zero and their equations are kept. Numbers: np.longdouble (113 bits on aarch64),
steps from the pseudoinverse in double precision. The coefficients are first made invariant under the hidden root generators to 1e-30 (`sharp`, from su3_551d_walk.py of 551d-su3).
Verdicts: holds (same fields on, V < 1e-50, relative residual < 1e-15, no |v| moves by more than 0.01), changes (such a zero within 0.05, but fields go off or move more), falls (none found).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE 28 TABLE.pkl CACHE9.pkl OUT.json      tables: a2cubed_28_joint_table.py, a2cubed_28_tuned.py cache
     ... python FILE b565 T23.pkl T24.pkl OUT.json | c14c T154.pkl T177.pkl OUT.json | b8 DIR FS.json OUT.json | 551d OUT.json
"""

import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import lsmr

LD, CL = np.longdouble, np.clongdouble
assert np.finfo(LD).nmant > 100
DATA = Path(__file__).resolve().parents[1] / "data"
LOWS = (1e-13, 1e-11, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3)


def sharp(x, c, ops):
    """Coefficients invariant under the root generators OPS to 1e-30 (they come projected in double precision)."""
    c = np.asarray(c).astype(CL)
    if not len(ops):
        return c, 0.0
    at, r, q, w = {}, [], [], []
    for a, o in enumerate(ops):
        o = np.asarray(o)
        for t, e in enumerate(x):
            for i in np.flatnonzero(e):
                for j in np.flatnonzero(o[:, i]):
                    y = e.copy()
                    y[i] -= 1
                    y[j] += 1
                    r.append(at.setdefault((a, y.tobytes()), len(at)))
                    q.append(t)
                    w.append(e[i] * o[j, i])
    if not r:
        return c, 0.0
    r, q, w = np.array(r), np.array(q), np.array(w)
    big, best = csr_matrix((w.astype(complex), (r, q)), shape=(len(at), len(x))), None
    for _ in range(12):
        f = np.zeros(len(at), CL)
        np.add.at(f, r, w.astype(CL) * c[q])
        z = np.abs(f).max()
        if best is None or z < best[0]:
            best = z, c
        if z < 1e-31:
            break
        c = c - z * lsmr(big, (f / z).astype(complex), atol=1e-15, btol=1e-15, maxiter=4000)[0].astype(CL)
    return best[1], float(best[0])


def exact_d(q, xi, ids, charges):
    """The D terms (n x r, r) in quadruple precision: r independent integer charges of the neutral fields IDS times the double matrix that gives the basis Q. With rounded charges an
    unbroken combination of the Cartan and root generators would leave a residue of 1e-15 that no vevs can remove."""
    a, tot = np.asarray(charges)[ids].astype(np.int64), np.asarray(charges).astype(np.int64).sum(0)
    r, cols = np.linalg.matrix_rank(a.astype(float), 1e-9), []
    for j in range(a.shape[1]):
        if np.linalg.matrix_rank(a[:, [*cols, j]].astype(float), 1e-9) > len(cols):
            cols.append(j)
    assert len(cols) == r == q.shape[1]
    e, t = a[:, cols].astype(LD) / 432, -tot[cols].astype(LD) / 432 / 48 / (4 * np.arctan(LD(1))) ** 2
    m = np.linalg.lstsq(e.astype(float), np.asarray(q), rcond=None)[0].astype(LD)
    assert np.abs(e @ m - q).max() < 1e-12 and np.abs(t @ m - xi).max() < 1e-14, (float(np.abs(e @ m - q).max()), float(np.abs(t @ m - xi).max()))
    return e @ m, t @ m


def least(j, r, tol):
    """Least-norm d with J d = -r, all in quadruple precision: rows orthogonalised with pivoting; rows with less than TOL left are taken as dependent. Needed when a generator is broken
    only by tiny vevs: its D term is then a difference of 1e-15 between large numbers."""
    j, r, d = np.array(j, LD), np.array(r, LD), np.zeros(j.shape[1], LD)
    free, base = np.ones(len(j), bool), []
    for _ in range(min(j.shape)):
        z = np.where(free, (j**2).sum(1), 0)
        i = int(z.argmax())
        if z[i] < tol**2:
            break
        b, t = j[i].copy(), r[i]
        for q, s in base:                                                # once more against the rows used before
            a = b @ q
            b, t = b - a * q, t - a * s
        a = np.sqrt(b @ b)
        b, t = b / a, t / a
        base.append((b, t))
        d -= t * b
        free[i] = False
        a = np.where(free, j @ b, 0)
        j, r = j - a[:, None] * b, r - a * t
    return d


class Zero:
    """The equations of one draw. x: exponents, c: coefficients of W, q, xi: Cartan D terms, ops: hidden root generators, all asked for as D terms; act: those that W respects (all)."""

    def __init__(self, x, c, q, xi, ops, act=None, twin=None):
        self.x, self.n = np.asarray(x).astype(int), np.asarray(x).shape[1]
        ops = [np.asarray(o) for o in ops]
        up = [o for o in ops if np.abs(o).max() > 0]
        self.c, self.left = sharp(self.x, c, up if act is None else act)
        if twin is not None:                                             # c(m) = e c(image of m), exact: equations tied by this symmetry stay dependent in quadruple precision
            self.c = (self.c + twin[1] * self.c[twin[0]]) / 2
        self.q, self.xi, self.ops, self.deg = np.asarray(q).astype(LD), np.asarray(xi).astype(LD), up, self.x.sum(1)
        k = int(self.deg.max())
        self.pos = np.array([np.r_[np.repeat(np.arange(self.n), r), np.full(k - r.sum(), self.n)] for r in self.x], dtype=np.int32)

    def value(self, v, k):
        """V, plain."""
        on = v != 0
        ok = (self.deg <= k) & (self.x[:, ~on].sum(1) <= 1)
        e = np.append(v.astype(CL), 1)[self.pos[ok]]
        f, c = np.zeros(self.n + 1, CL), self.c[ok]
        for a in range(e.shape[1]):
            np.add.at(f, self.pos[ok][:, a], c * np.delete(e, a, 1).prod(1))
        d = (np.abs(v.astype(CL)) ** 2) @ self.q - self.xi
        return float((np.abs(f[:-1]) ** 2).sum() + (d**2).sum() / 2 + sum(np.abs(v.conj() @ o @ v) ** 2 for o in self.ops))

    def system(self, v, k, quad=False):
        """(residuals, jacobian in (log |v|, phase) of the fields that are on, labels of the F equations)."""
        kind, real = (CL, LD) if quad else (complex, float)
        off = v == 0
        on = np.flatnonzero(~off)
        n = len(on)
        ok = (self.deg <= k) & (self.x[:, off].sum(1) <= 1)
        x, od = self.x[ok], self.x[ok][:, off].sum(1)
        u = np.append(np.where(off, 1, v).astype(CL), 1)
        t = self.c[ok] * u[self.pos[ok]].prod(1)
        a, rr, jj, lab = np.abs(t), [], [], []
        z = od == 0
        xo, to, ao = x[z][:, on], t[z], a[z]
        s = (ao[:, None] * xo).sum(0) if z.any() else np.zeros(n)
        y = s > 0
        if y.any():
            rr.append((to[:, None] * xo[:, y]).sum(0) / s[y])
            jj.append((xo[:, y].T[:, :, None] * to[None, :, None] * xo[None]).sum(1) / s[y][:, None] if quad else (((xo * (to / ao.max()).astype(complex)[:, None]).T @ xo)[y] / (s[y] / ao.max()).astype(float)[:, None]))
            lab += on[y].tolist()
        z = ~z
        if z.any():
            ids, inv = np.unique(np.argmax(x[z] * off, 1), return_inverse=True)
            s, r = np.zeros(len(ids), LD), np.zeros(len(ids), CL)
            np.add.at(s, inv, a[z])
            np.add.at(r, inv, t[z])
            w = (t[z] / s[inv]).astype(kind)
            q = np.zeros((len(ids), n), kind)
            np.add.at(q, inv, w[:, None] * x[z][:, on])
            rr.append(r / s)
            jj.append(q)
            lab += ids.tolist()
        r, j = np.concatenate(rr) if rr else np.zeros(0, CL), np.vstack(jj) if jj else np.zeros((0, n), kind)
        self.nF = len(r)
        a2, e = np.abs(v[on].astype(CL)) ** 2, np.abs(self.xi).max()
        res, jac = [r.real, r.imag, (a2 @ self.q[on] - self.xi) / e], [np.c_[j.real, -j.imag], np.c_[j.imag, j.real], np.c_[(2 * (self.q[on] * a2[:, None]).T / e).astype(real), np.zeros((self.q.shape[1], n))]]
        for g in self.ops:
            w = v[on].astype(CL).conj()[:, None] * g[np.ix_(on, on)].astype(CL) * v[on].astype(CL)[None]
            s = np.abs(w).sum()
            if s > 0:
                o, da, db = w.sum() / s, ((w.sum(1) + w.sum(0)) / s).astype(kind), (CL(1j) * (w.sum(0) - w.sum(1)) / s).astype(kind)
                res.append(np.array([o.real, o.imag]))
                jac.append(np.array([np.r_[da.real, db.real], np.r_[da.imag, db.imag]]))
        return np.concatenate(res), np.vstack(jac), lab, on

    stay = 0.05

    def newton(self, v, k, steps=80, cut=1e-10):
        """(v, largest relative residual); stops when a vev has moved by more than STAY. Near a zero the linear algebra is done in quadruple precision too."""
        v0, v, hist = np.abs(v), v.astype(CL), []
        best, quad, fine = (v, 9.0), False, 0
        for s in range(steps + 1):
            r, j, _, on = self.system(v, k, quad)
            e = float(np.abs(r).max())
            if e < best[1]:
                best = v, e
            hist.append(e)
            if e < 1e-31 or s == steps or fine > 45 or (s > 20 and hist[-1] > 0.5 * hist[-11]) or (fine > 9 and hist[-1] > 0.3 * hist[-9]):
                break
            if quad:
                d, fine = least(j, r, LD(cut) ** 2 * LD(1e-6)), fine + 1
                quad = float(np.abs(d).max()) < 3
            else:
                if not np.isfinite(j).all():
                    break
                try:
                    u, w, h = np.linalg.svd(j, full_matrices=False)
                except np.linalg.LinAlgError:
                    break
                g = w > cut * w[0]
                z = np.abs(r).max()
                d = -(h[g].T @ ((u[:, g].T @ (r / z).astype(float)) / w[g])).astype(LD) * z
                quad = fine < 45 and (e < 1e-10 or (np.abs(r[: 2 * self.nF]).max(initial=0) < 1e-10 and s > 3))
            m, n = float(np.abs(d).max()), len(on)
            d, v = d * min(1.0, 0.5 / max(m, 1e-300)), v.copy()
            v[on] = v[on] * np.exp(d[:n] + CL(1j) * d[n:])
            if not np.isfinite(np.abs(v).astype(float)).all() or np.abs(np.abs(v).astype(float) - v0).max() > self.stay:
                break
        return best

    def zero(self, x, k):
        """Best of three cuts of the pseudoinverse."""
        best = x, 9.0
        for cut in (1e-10, 1e-7, 1e-13):
            y, e = self.newton(x, k, cut=cut)
            if e < best[1]:
                best = y, e
            if e < 1e-28:
                break
        return best

    def left_over(self, v):
        """(generators, those that the vevs leave unbroken) of the hidden group; alignment to 1e-7 counts as unbroken."""
        v = np.asarray(v, complex)
        t = np.array([*(self.q.astype(float).T * v), *(m @ v for m in self.ops), *(m.T @ v for m in self.ops)])
        a = np.abs(v)
        near = np.max([a, *(np.abs(m @ v) for m in self.ops), *(np.abs(m.T @ v) for m in self.ops)], 0)
        t = t[:, near > 1e-9] / near[near > 1e-9]
        return [len(t), len(t) - int(np.linalg.matrix_rank(t, 1e-7))]

    def worst(self, y, k):
        """The field to switch off: in the largest term of the F equation with the worst residual, the one with the smallest vev."""
        r, _, lab, _ = self.system(y, k)
        if not lab:
            return None
        f = np.hypot(r[: self.nF].astype(float), r[self.nF: 2 * self.nF].astype(float))
        i, off = lab[int(f.argmax())], y == 0
        z = (self.deg <= k) & (self.x[:, i] > 0) & (self.x[:, off & (np.arange(self.n) != i)].sum(1) == 0) & ((self.x[:, i] == 1) | (not off[i]))
        t = np.abs(self.c[z]) * np.where(off, 1, np.abs(y))[None].repeat(z.sum(), 0).astype(float).__pow__(self.x[z]).prod(1)
        a = self.x[z][int(np.argmax(t))] > 0
        a[i] = a[i] and not off[i]
        j = np.flatnonzero(a)
        return int(j[np.argmin(np.abs(y[j]).astype(float))])

    def refine(self, v, k, fixes=30):
        """Tries the fields above each threshold, and then switches fields off one by one where an equation cannot be solved; keeps the zero within 0.05 with most fields on."""
        v = np.asarray(v, complex)
        lit = lambda low: np.where(np.abs(v) > low, v, 0)                 # noqa: E731
        r = np.abs(self.system(lit(1e-9), k)[0])
        rec = {"V as stored": self.value(v, k), "relative residual as stored": float(r[: 2 * self.nF].max()), "fields on as stored": int((np.abs(v) > 1e-9).sum()), "invariance of W left": self.left, "generators, unbroken as stored": self.left_over(v)}
        seen, tried, best = {}, [], None

        def attempt(x, how):
            nonlocal best
            on = tuple(np.flatnonzero(x).tolist())
            if on in seen or not on:
                return seen.get(on)
            y, e = self.zero(x, k)
            tried.append([how, len(on), e])
            if e < 1e-15 and (V := self.value(y, k)) < 1e-50:
                if best is None or len(on) > best[0]:
                    best = len(on), y, e, V
                seen[on] = None
                return None
            seen[on] = y, e
            return y, e

        for low in LOWS:
            attempt(lit(low), low)
            if best:
                break
        for low in (1e-9, 1e-6):                                         # switching off one by one can keep more fields than a common threshold
            x = lit(low)
            for _ in range(fixes):
                z = attempt(x, "one by one")
                if z is None or np.count_nonzero(x) <= (best[0] if best else 11):
                    break
                j = self.worst(z[0], k)
                if j is None or abs(v[j]) > 0.05:
                    break
                x = x.copy()
                x[j] = 0
        if best is None:
            return rec | {"verdict": "falls", "tried": tried}, None
        n, y, e, V = best
        mv = float(np.abs(np.abs(y) - np.abs(v)).max())
        return rec | {"verdict": "holds" if n >= rec["fields on as stored"] and mv < 0.01 else "changes", "V refined": V, "relative residual": e, "moved": mv, "fields on": n, "generators, unbroken": self.left_over(y), "went off, largest |v|": float(np.abs(v)[y == 0].max(initial=0)), "tried": tried}, y.astype(complex)


def med(rows, f):
    return float(np.median([f(r) for r in rows]))


def summary_pairs(rows, kinds, top="top weight"):
    """Medians over draws: pairs below 1e-12 by type, lightest pair, ranks, top weight, mu."""
    low = {k: int(np.median([(np.atleast_1d(r[k]) < 1e-12).sum() for r in rows])) for k in kinds}
    return {"massless": {k: z for k, z in low.items() if z}, "massless pairs": sum(low.values()), "ranks": [int(np.median([(np.array(r[k]) > 1e-12).sum() for r in rows])) for k in ("yu", "yd", "ye")],
            "top weight": med(rows, lambda r: r[top]), "mu": med(rows, lambda r: r["mu"]), "forces": med(rows, lambda r: float(np.min(r["forces"]))), "y_t": med(rows, lambda r: r["yu"][-1])}


def store(out, name, rec, before, after, v):
    f = Path(out)
    old = json.loads(f.read_text()) if f.exists() else {}
    old[name] = rec | {"before": before, "after": after} | ({"v": [[float(a.real), float(a.imag)] for a in v]} if v is not None else {})
    f.write_text(json.dumps(old, separators=(",", ":"), default=float) + "\n")
    s = lambda z: f"massless {z['massless']} ranks {z['ranks']} top {z['top weight']:.2f} mu {z['mu']:.0e} forces {z['forces']:.1f}" if z else "-"  # noqa: E731
    print(name, "|", rec["verdict"], f"V {rec['V as stored']:.0e} -> {rec.get('V refined', 9):.0e} rel {rec['relative residual as stored']:.0e} -> {rec.get('relative residual', 9):.0e} moved {rec.get('moved', 9):.0e} on {rec['fields on as stored']} -> {rec.get('fields on')} unbroken {rec.get('generators, unbroken as stored')} -> {rec.get('generators, unbroken')}",
          "\n     before", s(before), "\n     after ", s(after), "\n     tried", [(a, b, f"{c:.0e}") for a, b, c in rec["tried"]], flush=True)


# --- content 28 ---

def ops28(m):
    out = []
    for i, j in m.pairs:                                                 # the D term is conj(v_j) v_i
        o = np.zeros((m.n, m.n))
        o[j, i] = 1
        out.append(o)
    return [sum(out)] if out else []                                     # one root generator


def content28(table, cache, out):
    import a2cubed_28_joint as jt
    import a2cubed_28_joint_relax as rx
    import a2cubed_28_joint_walk as wk
    import a2cubed_28_tuned as tu

    J, m, t0 = jt.Joint(table), tu.Light(cache), time.time()
    D = exact_d(m.Q, m.xi, m.e.ids, m.e.m.q)

    def pairs(v):
        rows = []
        for _, r in rx.numbers(J, v, range(100, 106)):
            rows.append(r | {"sextet": r["six, W3"][0], "W3": r["six, W3"][1]})
        return summary_pairs(rows, ("d", "e", "L", "sextet", "W3"))

    todo = []
    for name, q in json.loads((DATA / "a2cubed_28_joint_vacua.json").read_text()).items():
        todo.append(("joint: " + name, q["seed"], q["degree of W"], q["v"], q["V"], "continues" in q and q["degree of W"] == 9 and "best" in name))
    t = json.loads((DATA / "a2cubed_28_tuned.json").read_text())
    for name in ["V24 4", "V24 8", "V24 13", *(k for k in t if k not in ("V24 4", "V24 8", "V24 13"))]:
        for y in t[name]["vacua"]:
            todo.append((f"tuned: {name}, degree {y['degree']}", t[name]["seed"], y["degree"], y["v"], y["V"], False))
    for name, seed, k, v, V, lifted in todo:
        if Path(out).exists() and name in json.loads(Path(out).read_text()):
            continue
        rng = np.random.default_rng(seed)
        m.draw(rng)
        if lifted:                                                       # degree 9 drawn with seed 1000 over the old coefficients
            low, c = m.x.sum(1) <= 8, m.c.copy()
            m.draw(np.random.default_rng(1000))
            m.c[low] = c[low]
            m.seen = None
        v = np.array([complex(*z) for z in v])
        got = float((m.residual(wk.real(v), k)[0] ** 2).sum())
        if lifted and got > 10 * V:                                      # `more` of a2cubed_28_joint_walk.py draws all degrees from the first seed
            m.draw(np.random.default_rng(seed))
            got = float((m.residual(wk.real(v), k)[0] ** 2).sum())
        ok = m.x.sum(1) <= k
        z = Zero(m.x[ok], m.c[ok], *D, ops28(m))
        if not got < 10 * max(V, 1e-31):
            store(out, name, {"verdict": "not reproduced", "V in the file": V, "V as stored": got, "relative residual as stored": 9, "fields on as stored": int((np.abs(v) > 1e-9).sum()), "tried": []}, pairs(v), None, None)
            continue
        rec, y = z.refine(v, k)
        store(out, name, rec | {"V in the file": V}, pairs(v), pairs(y) if y is not None else None, y)
        print("       ", round(time.time() - t0), "s", flush=True)


# --- contents with a table of a2cubed_alist_walk.py or b565_walk.py ---

def from_table(setup, files, source, out, more=""):
    import a2cubed_28_joint_walk as wk
    import a2cubed_alist_ceiling as ce

    for name, q in json.loads((DATA / source).read_text()).items():
        path = next(p for line, p in files.items() if f" {line}, seed" in name)
        k = q["degree of W"]
        d, m, p = setup(path, k)
        m.draw(np.random.default_rng(q["seed"]))
        v = np.array([complex(*z) for z in q["v"]])
        got = float((m.residual(wk.real(v), k)[0] ** 2).sum())
        kinds = [t for t in ("Q", "u", "d", "e", "L", "W3", "octet", "six") if t in p.kinds]

        def pairs(v, p=p, kinds=kinds):
            rows = []
            for s in range(100, 106):
                p.draw(np.random.default_rng(s))
                rows.append(p.numbers(v))
            return summary_pairs(rows, kinds)

        if not got < 10 * max(q["V"], 1e-31):
            store(out, name + more, {"verdict": "not reproduced", "V in the file": q["V"], "V as stored": got, "relative residual as stored": 9, "fields on as stored": 0, "tried": []}, pairs(v), None, None)
            continue
        D = exact_d(m.Q, m.xi, d["ids"], ce.pr.Vac(d["key"]).ru.q)
        rec, y = Zero(m.x, m.c, *D, [o for o, _ in d["ops"]], [o for o, s in d["ops"] if s]).refine(v, k)
        store(out, name + more, rec | {"V in the file": q["V"]}, pairs(v), pairs(y) if y is not None else None, y)


def b565(t23, t24, out):
    import b565_walk as bz

    from_table(bz.setup, {"class 23": t23, "class 24": t24}, "b565_vacua.json", out)


def c14c(t154, t177, out):
    import a2cubed_alist_walk as aw

    for f in ("a2cubed_alist_vacua.json", "a2cubed_alist_vacua_degree8.json"):
        from_table(aw.setup, {"154": t154, "177": t177}, f, out)


# --- B8CDD4279DA2 ---

def b8(path, fs, out, most=20):
    import a2cubed_28_joint_walk as wk
    import a2cubed_51_check_rules as ru
    import a2cubed_b8_walk as bw

    rows = json.loads(Path(fs).read_text())
    full = [i for i, r in enumerate(rows) if r["rank"] == 14]
    full.sort(key=lambda i: (sum(rows[i]["massless Q u d e L"]), i))
    rest = [i for i in range(len(rows)) if i not in full]
    rng = np.random.default_rng(7530)
    pick = full[: int(most) // 2] + sorted(rng.choice(rest, int(most) - int(most) // 2, replace=False).tolist())
    todo = [(f"F_masses, one of 316: number {i}", "chars", 4, rows[i]["draw of W"], 8, rows[i]["V"], rows[i]["v"]) for i in pick]
    d = json.loads((DATA / "a2cubed_b8_walk_vacua.json").read_text())
    for part in ("solved vacua, own starts", "solved vacua, from the set F_masses"):
        todo += [(f"walked: {n}", q["source"], q["index"], q["seed"], q["degree of W"], q["V"], q["v"]) for n, q in d[part].items()]
    mem = {}
    for name, src, idx, seed, k, V, v in todo:
        if (src, idx, k) not in mem:
            t = bw.load(path, src, idx)
            con, u = ru.Content(ru.DATA / f"a2cubed_{bw.KEY}_fields.json"), bw.Pot(t, k)
            ids = np.sort([con.neutral[z] for z in con.by["1"] if not t["x"][z]])
            mem[src, idx, k] = t, u, bw.Phys(t), exact_d(u.Q, u.xi, ids, con.q)
        t, m, p, D = mem[src, idx, k]
        m.draw(np.random.default_rng(int(seed)))
        p.pot = m
        v = np.array([complex(*z) for z in v])
        got = float((m.residual(wk.real(v), k)[0] ** 2).sum())

        def pairs(v, p=p):
            r = []
            for s in range(100, 106):
                p.draw(np.random.default_rng(s))
                r.append(p.numbers(v))
            return summary_pairs(r, tuple(bw.PAIRS))

        if not got < 10 * max(V, 1e-31):
            store(out, name, {"verdict": "not reproduced", "V in the file": V, "V as stored": got, "relative residual as stored": 9, "fields on as stored": 0, "tried": []}, pairs(v), None, None)
            continue
        rec, y = Zero(m.x, m.c, *D, ops28(m)).refine(v, k)
        store(out, name, rec | {"V in the file": V}, pairs(v), pairs(y) if y is not None else None, y)


# --- 551D40AD725A, the point of R7326 ---

def d551(out, name="551D40AD725A matter parity 39 K6 s1"):
    import a2cubed_filters_all as al
    import a2cubed_filters_protect as pr
    import a2cubed_filters_walk as wa

    r0 = json.loads((DATA / "a2cubed_filters_walks2.json").read_text())[name]
    c = pr.Vac(r0["key"]).c
    chi, h, el = next(z for z in al.characters(c, 2) if z[0].tolist() == r0["chi"] and al.TYPE.get((2, *z[1:])) == r0["symmetry"])
    m = wa.Model(r0["key"], 2, chi, h, el, 6, r0["KM"], r0["seed"], 1e16)
    con = m.v.ru
    keys = [list(m.even[i][0]) for i in range(m.N)]
    m.on = [keys.index(k) for k in r0["on"]]
    m.n = len(m.on)
    m.table(con, {con.neutral[a]: n for n, (a, _) in enumerate(m.even)}, r0["KM"])
    y = np.array(r0["v"]).T.ravel()
    for i in range(400):                                                 # as in tuned_higgs_551d.py
        r, j = m.eq(y)
        if (r**2).sum() < 1e-32:
            break
        d = np.linalg.pinv(j, rcond=1e-8 if i < 200 else 1e-6) @ r
        y = y - d * min(1, 0.1 / np.abs(d).max())
    v = np.zeros(m.N, complex)
    v[m.on] = y[: m.n] + 1j * y[m.n:]
    x, co = [], []
    for t in m.t:
        for z, w in zip(m.t[t], m.w[t], strict=True):
            x.append(np.bincount(z, minlength=m.N))
            co.append(w)

    def pairs(v):
        z, rows = np.r_[v[m.on].real, v[m.on].imag], []
        for s in range(100, 106):
            a, yk = m.numbers(z, m.draw(s))
            rows.append({**{o: np.array(w) for o, w in a.items() if o != "mu"}, "mu": a["mu"][0], "yu": yk["up"], "yd": yk["down"], "ye": yk["lepton"], "top weight": float("nan"), "forces": [float("nan")]})
            rows[-1]["yu"] = rows[-1]["yu"][::-1]
        return summary_pairs(rows, [o for o in a if o != "mu"])

    rec, u = Zero(np.array(x), np.array(co), m.a.T, m.b, []).refine(v, 6)
    store(out, name + " (R7326)", rec | {"V in the file": 9.98e-33}, pairs(v), pairs(u) if u is not None else None, u)


if __name__ == "__main__":
    {"28": content28, "b565": b565, "c14c": c14c, "b8": b8, "551d": d551}[sys.argv[1]](*sys.argv[2:])
