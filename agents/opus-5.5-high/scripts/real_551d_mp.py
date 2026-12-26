# ruff: noqa: E501
"""551D40AD725A, character 39, real W (task 551d-real): certificate and physics in multiprecision (mpmath, 80 digits).

Nothing here uses a double-precision threshold to call a state massless. The coefficients of W are the 113-bit numbers of b565_top_rule_true.sharp (invariant
under the hidden root), read exactly; the vevs are refined by Newton steps (double pseudo-inverse, residual in mpmath) until V stops falling. Every mass matrix
is summed in mpmath from the mass coefficients of the draw (doubles, read exactly) and the vevs; singular values and light directions come from mpmath.svd_c.
A state is massless only if its singular value is below ZERO (1e-40) of the largest of its matrix.

cert    X.pkl POINTS.jsonl TAG OUT.json.gz [NAME]   the zero refined and stored as text (70 digits) with the coefficients of W (40 digits, exact binary128)
checks  X.pkl CERT.json.gz NAME OUT.json [DRAWS] [DOUBLE DRAWS] [ORDER]   the thirteen items at the stored zero, both laws, DRAWS in multiprecision against the same draws in double
                                                    precision; forces as computed / octet and W3 chosen / with string thresholds; neutrinos in multiprecision
verify  CERT.json.gz                                V and the relative residuals recomputed from the text alone (no table, no draw)
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE COMMAND ...
"""

import gzip
import json
import os
import sys
import time

import a2cubed_alist_walk as aw
import b565_degree9_solve as so
import b565_degree9_three as th
import b565_top_rule_true as tz
import b565_walk as bk
import chosen_551d_descent as cd
import climb_551d as cl
import climb_551d_nu as cn
import goldstone as gs
import mpmath as mp
import numpy as np
import real_551d as rl

mp.mp.dps = 80
ZERO = mp.mpf("1e-40")
SIX = "-9.890743784352248"   # 1.12^3 times mu = -7.040(31), the same for MW3 and Moctet (data/real_551d_six.json)
EV = 1e9


def exact(x):
    """A double or a 113-bit number as the same mpmath number (no rounding)."""
    x = np.longdouble(x)
    hi = float(x)
    r = x - np.longdouble(hi)
    lo = float(r)
    return mp.mpf(hi) + mp.mpf(lo) + mp.mpf(float(r - np.longdouble(lo)))


def mpc(z):
    return mp.mpc(exact(z.real), exact(z.imag))


def text(z, n=70):
    return [mp.nstr(mp.re(z), n), mp.nstr(mp.im(z), n)]


def read(t):
    return mp.mpc(mp.mpf(t[0]), mp.mpf(t[1]))


def integer_d(d):
    """(integer charges of the 62 fields, sum of the integer charges over the whole content, T): the D terms of the table are
    D_a = sum_A (sum_i q_iA |v_i|^2 + trace_A / 48 pi^2) T_Aa, with Q = q T and xi = -trace T / 48 pi^2 (b565_walk.table). The bracket is exact arithmetic."""
    c = bk.ce.pr.Vac(d["key"]).ru
    chol = np.linalg.cholesky(c.g.astype(float))
    a = c.q / bk.U @ chol
    lst = np.linalg.lstsq(a[d["ids"]], np.asarray(d["Q"]), rcond=None)[0]   # the basis w of the table, recovered from Q = a w (a w is unique on the span of the singlets)
    T = chol @ lst / bk.U
    q, tr = np.asarray(c.q)[d["ids"]].astype(int), np.asarray(c.q).sum(0).astype(int)
    assert np.abs(q @ T - np.asarray(d["Q"])).max() < 1e-12 and np.abs(-(tr @ T) / 48 / np.pi**2 - np.asarray(d["xi"])).max() < 1e-12
    return q, tr, T


class System:
    """F, D and the hidden-root equations of W cut at degree k, in mpmath. x: exponent rows, c: mp coefficients, q, xi: charges and Fayet-Iliopoulos terms, ops: root matrices.
    If `integer` = (integer charges, trace, T) is given, the D terms are computed from the integers (exact), which is needed when a U(1) stays unbroken."""

    def __init__(self, x, c, q, xi, ops, integer=None):
        self.integer = integer
        self.x, self.c, self.n = [np.flatnonzero(r).tolist() for r in x], c, x.shape[1]
        self.e = [[int(r[i]) for i in idx] for r, idx in zip(x, self.x, strict=True)]
        self.q = [[exact(a) for a in row] for row in np.asarray(q)]
        self.xi = [exact(a) for a in np.asarray(xi)]
        self.ops = [[(i, j, exact(o[i, j])) for i, j in zip(*np.nonzero(o), strict=True)] for o in ops]

    def parts(self, y):
        n = self.n
        f, s = [mp.mpc(0)] * n, [mp.mpf(0)] * n
        for idx, ex, c in zip(self.x, self.e, self.c, strict=True):
            off = [i for i in idx if y[i] == 0]
            if not off:
                t = c
                for i, e in zip(idx, ex, strict=True):
                    t *= y[i] ** e
                for i, e in zip(idx, ex, strict=True):
                    z = t * e / y[i]
                    f[i] += z
                    s[i] += abs(z)
            elif len(off) == 1 and ex[idx.index(off[0])] == 1:
                t = c
                for i, e in zip(idx, ex, strict=True):
                    if i != off[0]:
                        t *= y[i] ** e
                f[off[0]] += t
                s[off[0]] += abs(t)
        a2 = [abs(z) ** 2 for z in y]
        nq = len(self.xi)
        if self.integer is None:
            d = [sum(a2[i] * self.q[i][a] for i in range(n)) - self.xi[a] for a in range(nq)]
        else:
            qi, tr, T = self.integer
            dq = [sum(a2[i] * int(qi[i][A]) for i in range(n) if qi[i][A]) + int(tr[A]) / (48 * mp.pi**2) for A in range(len(tr))]
            d = [sum(dq[A] * mp.mpf(float(T[A][a])) for A in range(len(tr))) for a in range(nq)]
        ds = [sum(a2[i] * abs(self.q[i][a]) for i in range(n)) + abs(self.xi[a]) for a in range(nq)]
        o = [sum(mp.conj(y[i]) * w * y[j] for i, j, w in op) for op in self.ops]
        return f, s, d, ds, o

    def measure(self, y):
        f, s, d, ds, o = self.parts(y)
        V = sum(abs(z) ** 2 for z in f) + sum(z**2 for z in d) / 2 + sum(abs(z) ** 2 for z in o)
        rf = max([abs(a) / b for a, b in zip(f, s, strict=True) if b > 0], default=mp.mpf(0))
        rd = max(abs(a) / b for a, b in zip(d, ds, strict=True))
        r = [*(mp.re(z) for z in f), *(mp.im(z) for z in f), *(z * mp.sqrt(mp.mpf(1) / 2) for z in d), *(w for z in o for w in (mp.re(z), mp.im(z)))]
        return V, rf, rd, r, sum(1 for b in s if b > 0)


def refine(m, v, k, steps=10, show=True, integer=None):
    """(system, vevs as mp numbers, V, relative F, relative D): Newton steps from the double-precision point."""
    coef = tz.sharp(m)
    y0 = np.asarray(v, complex)                                          # no cut on small vevs: a field is off only if it is exactly zero
    x = np.asarray(m.x)
    keep = x.sum(1) <= k
    sy = System(x[keep], [mpc(z) for z in coef[keep]], m.Q, m.xi, m.op, integer)
    on = np.flatnonzero(np.abs(y0) > 0)
    y = [mpc(z) if abs(z) > 0 else mp.mpc(0) for z in y0]
    best = None
    for _ in range(int(steps)):
        V, rf, rd, r, _ = sy.measure(y)
        if show:
            print(f"    mp Newton: V {mp.nstr(V, 3)} relative F {mp.nstr(rf, 3)} D {mp.nstr(rd, 3)}", flush=True)
        if best is not None and V >= best[1]:
            break
        best = (list(y), V, rf, rd)
        if V < mp.mpf(10) ** (-2 * mp.mp.dps + 12):
            break
        yd = np.array([complex(z) for z in y])
        j = m.residual(np.r_[yd.real, yd.imag], k)[1]
        j = np.where(np.abs(j) > 1e-60, j, 0)[:, np.r_[on, on + m.n]]
        a, b, hh = np.linalg.svd(j, full_matrices=False)
        g = b > 1e-15 * b[0]
        z = max(abs(t) for t in r)
        dz = hh[g].T @ ((a[:, g].T @ np.array([float(t / z) for t in r])) / b[g])
        for n, i in enumerate(on):
            y[i] = y[i] - z * mp.mpc(float(dz[n]), float(dz[len(on) + n]))
    y, V, rf, rd = best
    return sy, y, V, rf, rd


def exact_span(integer, on):
    """(rank of the integer charges of the fields that are on, rank with the trace vector added), by exact rational elimination."""
    from fractions import Fraction

    def rank(rows):
        a, r = [[Fraction(int(z)) for z in row] for row in rows], 0
        for col in range(len(a[0])):
            piv = next((i for i in range(r, len(a)) if a[i][col] != 0), None)
            if piv is None:
                continue
            a[r], a[piv] = a[piv], a[r]
            for i in range(r + 1, len(a)):
                if a[i][col] != 0:
                    f = a[i][col] / a[r][col]
                    a[i] = [u - f * w for u, w in zip(a[i], a[r], strict=True)]
            r += 1
        return r

    q, tr, _ = integer
    return [rank(q[on].tolist()), rank([*q[on].tolist(), tr.tolist()])]


def cert(path, points, tag, out, name=None):
    """The format of chosen_551d_descent.store (read by b565_degree9_check.py check and by the second code), with 70-digit vevs and the exact 113-bit coefficients."""
    r, v = rl.find(points, tag)
    k = r["degree"]
    d, m, p = rl.build(path, r["variant"], r["wdraw"], k)
    keys = [str(a) for a in d["keys"]]
    free = rl.clean(m, v)
    integer = integer_d(d)
    sy, y, V, rf, rd = refine(m, v, k, 14, integer=integer)
    span = exact_span(integer, [i for i in range(len(y)) if y[i] != 0])
    a, b = m.broken(np.array([complex(z) for z in y]))
    coef = tz.sharp(m)
    x = np.asarray(m.x)
    keep = x.sum(1) <= k
    name = name or r["tag"]
    wkey = f"{r['variant']} {r['wdraw']} degree {k}"
    try:
        c = json.load(gzip.open(out, "rt"))
        assert c["table"]["W_R"] == wkey, "one file for each W"
    except FileNotFoundError:
        c = {"model": d["key"], "class": "character 39 of a2cubed_filters_all (matter parity), data/chosen_551d_class.json", "chi": d["chi"],
             "table": {"W_R": wkey, "variant": r["variant"], "wdraw": r["wdraw"], "degree": k, "call": f"real_551d.build(X.pkl, '{r['variant']}', '{r['wdraw']}', {k})",
                       "what": "exact cubic and quartic terms; the ten computed degree-5 coefficients (variant: Z = tenth zero, N = tenth at its value; 0, +, - = central, +2 sigma, -2 sigma); the 76 level-sum zeros of degree 5 to 9 taken out; "
                               "the rest drawn (A0 = seed 1, high 1002; A<seed> moduli uniform 0.5 to 1.5; B<seed> log-uniform 1/3 to 3) and projected on the hidden invariants; made invariant to 1e-30 (b565_top_rule_true.sharp)",
                       "V": "sum |F|^2 + sum D^2 / 2 + sum |v^dagger O v|^2"},
             "fields": [{"name": str(a), "charges": np.asarray(q).astype(int).tolist()} for a, q in zip(d["keys"], d["charges"], strict=True)], "Q": np.asarray(m.Q).tolist(), "xi": np.asarray(m.xi).tolist(), "xi of the table": np.asarray(d["xi"]).tolist(),
             "D terms": "D_a = sum_A (sum_i q_iA |v_i|^2 + trace_A / (48 pi^2)) T_Aa with q the integer charges of `fields`; Q and xi are the same in double precision", "trace": integer[1].tolist(), "T": integer[2].tolist(),
             "roots": [[[int(i), int(j), float(o[i, j])] for i, j in zip(*np.nonzero(o), strict=True)] for o in m.op],
             "W": {"exponents": [[[int(i), int(row[i])] for i in np.flatnonzero(row)] for row in x[keep]], "coefficients": [[mp.nstr(exact(z.real), 40), mp.nstr(exact(z.imag), 40)] for z in coef[keep]]}, "points": {}}
    ok = bool(V < mp.mpf("1e-50") and rf < 1e-9 and rd < 1e-9 and max(abs(z) for z in y) <= 0.6)
    c["points"][name] = {"v": [text(z) for z in y], "tag": r["tag"], "start": r.get("start"), "digits": mp.mp.dps, "V": mp.nstr(V, 5), "relative residual F": mp.nstr(rf, 5), "relative residual D": mp.nstr(rd, 5),
                         "fields on": int(sum(z != 0 for z in y)), "fields off": [keys[i] for i in range(len(y)) if y[i] == 0], "generators broken, of": [a, b], "largest vev": float(max(abs(z) for z in y)),
                         "least vev": float(min(abs(z) for z in y if z != 0)), "F = D = 0 (V < 1e-50, relative residuals < 1e-9, largest vev <= 0.6)": ok, "every generator broken": bool(a == b), "exact (integer) rank of the charges of the support, and with the trace added (equal: D = 0 is consistent exactly)": span, "unbroken U(1) directions (in the basis of Q)": [u.tolist() for u in free],
                         "xi used": "the stored xi" + (", its rounding noise along the unbroken directions removed" if len(free) else "")}
    with gzip.GzipFile(out, "wb", mtime=0) as h:
        h.write(json.dumps(c, separators=(",", ":")).encode())
    print(name, json.dumps({a: b for a, b in c["points"][name].items() if a != "v"}), flush=True)


def stored(file, name):
    """(record, System, y, field names) from the text of a certificate alone."""
    c = json.load(gzip.open(file, "rt"))
    name = next(n for n in c["points"] if name in n)
    rec = c["points"][name] | {"variant": c["table"]["variant"], "wdraw": c["table"]["wdraw"], "degree": c["table"]["degree"], "name": name}
    keys = [f["name"] for f in c["fields"]]
    x = np.zeros((len(c["W"]["exponents"]), len(keys)), int)
    for t, row in enumerate(c["W"]["exponents"]):
        for i, e in row:
            x[t, i] = e
    ops = []
    for o in c["roots"]:
        a = np.zeros((len(keys), len(keys)))
        for i, j, z in o:
            a[i, j] = z
        ops.append(a)
    integer = (np.array([f["charges"] for f in c["fields"]]), np.array(c["trace"]), np.array(c["T"]))
    sy = System(x, [mp.mpc(mp.mpf(a), mp.mpf(b)) for a, b in c["W"]["coefficients"]], np.array(c["Q"]), np.array(c["xi"]), ops, integer)
    return rec, sy, [read(t) for t in rec["v"]], keys


def verify(file):
    c = json.load(gzip.open(file, "rt"))
    for name in c["points"]:
        rec, sy, y, _ = stored(file, name)
        V, rf, rd, _, neq = sy.measure(y)
        print(c["table"]["W_R"], "|", name, "| V", mp.nstr(V, 3), "relative F", mp.nstr(rf, 3), "D", mp.nstr(rd, 3), "equations with a term", neq, "fields on", sum(z != 0 for z in y), "| a zero:", "YES" if V < mp.mpf("1e-50") and rf < 1e-9 and rd < 1e-9 else "NO", flush=True)


# ---------------------------------------------------------------- physics in multiprecision

def obj(a):
    return np.array(a.tolist(), dtype=object).reshape(a.rows, a.cols)


def svd(a):
    """numpy.linalg.svd(a) for an object array of mp numbers: (U, singular values in decreasing order, Vh)."""
    a = np.asarray(a, dtype=object)
    if 0 in a.shape:
        return np.zeros((a.shape[0], a.shape[0]), object), [], np.zeros((a.shape[1], a.shape[1]), object)
    u, s, w = mp.svd_c(mp.matrix(a.tolist()), full_matrices=True, compute_uv=True)
    s = [s[i] for i in range(len(s))]
    assert all(s[i] >= s[i + 1] for i in range(len(s) - 1))
    return obj(u), s, obj(w)


def sv(a):
    return sorted(svd(a)[1])


def conj(a):
    return np.vectorize(mp.conj, otypes=[object])(a) if np.asarray(a).size else np.asarray(a, dtype=object)


def null(a, k):
    w = svd(a)[2]
    return conj(w).T[:, a.shape[1] - k:]


def cplx(a):
    return np.vectorize(complex, otypes=[complex])(a) if np.asarray(a).size else np.zeros(np.asarray(a).shape, complex)


class Terms:
    """The products of vevs of every term of the mass tensors at one point, in mpmath (computed once; the draws only change the coefficients)."""

    def __init__(self, d, p, y):
        self.d, self.p = d, p
        pos, n = d["pos"], d["n"]
        yy = [*y, mp.mpc(1)]
        on = np.array([z != 0 for z in yy])
        self.live = np.flatnonzero(on[pos].all(1) & (d["ten"] != d["names"].index("W")))
        self.prod = {}
        cache = {}
        for t in self.live:
            key = tuple(sorted(int(a) for a in pos[t] if a < n))
            if key not in cache:
                z = mp.mpc(1)
                for a in key:
                    z *= yy[a]
                cache[key] = z
            self.prod[int(t)] = cache[key]
        # SIX=1: the one mass term of W3 and of the octet with at most 8 vevs takes its computed degree-6 coefficient (real_551d_six.py) instead of a drawn one
        self.six, keys = {}, [str(a) for a in d["keys"]]
        if os.environ.get("SIX"):
            want = sorted(keys.index(f) for f in ("(3, 0)", "(35, 1)", "(48, 0)", "(111, 0)"))
            for t in self.live:
                if d["names"][d["ten"][t]] in ("MW3", "Moctet") and sorted(int(a) for a in pos[t] if a < n) == want:
                    self.six[int(t)] = mp.mpf(SIX)
            print("    computed degree-6 coefficient", SIX, "put in", len(self.six), "terms of MW3 and Moctet", flush=True)

    def tensors(self, c):
        d, out = self.d, {}
        for name in d["names"]:
            if name != "W":
                out[name] = np.full(int(np.prod(d["shape"][name])), mp.mpc(0), dtype=object)
        names, ten, ent = d["names"], d["ten"], d["ent"]
        for t in self.live:
            if int(t) in self.six:
                out[names[ten[t]]][ent[t]] += self.six[int(t)] * self.prod[int(t)]
            elif c[t] != 0:
                out[names[ten[t]]][ent[t]] += mp.mpc(float(c[t].real), float(c[t].imag)) * self.prod[int(t)]
        return {a: b.reshape(d["shape"][a]) for a, b in out.items()}


def neutral(M, D):
    """climb_551d_nu.neutral after its matrices are built: M the Majorana matrix of the N (mp matrix), D the 3 x N Dirac matrix already times v/M_S."""
    size = M.rows
    Z, piv = cn.null(M, low=ZERO)
    kz = len(Z)
    Mp = M.copy()
    for z in Z:
        for i in range(size):
            for j in range(size):
                Mp[i, j] += mp.conj(z[i]) * mp.conj(z[j])
    inv = mp.inverse(Mp) if kz < size else None
    Zm = mp.matrix(size, max(kz, 1))
    for a, z in enumerate(Z):
        for i in range(size):
            Zm[i, a] = z[i]
    DZ = D * Zm if kz else mp.matrix(3, 0)
    see = -(D * inv * D.T) + (DZ * DZ.T if kz else mp.zeros(3))
    eff = mp.matrix(3 + kz, 3 + kz)
    for i in range(3):
        for j in range(3):
            eff[i, j] = see[i, j]
        for a in range(kz):
            eff[i, 3 + a] = DZ[i, a]
            eff[3 + a, i] = DZ[i, a]
    light = sorted(float(x) * aw.MS * EV for x in mp.svd_c(eff, compute_uv=False))
    seesaw = sorted(float(x) * aw.MS * EV for x in mp.svd_c(see, compute_uv=False))
    dirac = sorted(float(x) * aw.MS * EV for x in mp.svd_c(DZ, compute_uv=False)) if kz else []
    return {"N": int(size), "N without mass": kz, "least pivots over the largest": [float(x / piv[0]) for x in piv[-4:]], "lightest N with mass, GeV (pivot)": float(piv[-1] * aw.MS) if piv else None,
            "light states eV": light, "seesaw alone eV": seesaw, "Dirac with the massless N, eV": dirac}


def complement(g, n):
    """Orthonormal columns x with sum conj(g_i) x_i = 0 for every row g (hermitian complement of the eaten directions), by Gram-Schmidt in mpmath."""
    basis = []
    for row in g:
        z = [mp.conj(a) if gs.old() else mp.mpc(a) for a in row]          # until 26 Dec 2026 the conjugate, against the line above (goldstone.py)
        for w in basis:
            c = sum(mp.conj(a) * b for a, b in zip(w, z, strict=True))
            z = [b - c * a for a, b in zip(w, z, strict=True)]
        nz = mp.sqrt(sum(abs(a) ** 2 for a in z))
        if nz > mp.mpf("1e-30"):
            basis.append([a / nz for a in z])
    eaten, cols = len(basis), []
    full = list(basis)
    for i in range(n):
        z = [mp.mpc(1 if j == i else 0) for j in range(n)]
        for w in full:
            c = sum(mp.conj(a) * b for a, b in zip(w, z, strict=True))
            z = [b - c * a for a, b in zip(w, z, strict=True)]
        nz = mp.sqrt(sum(abs(a) ** 2 for a in z))
        if nz > mp.mpf("1e-20"):
            z = [a / nz for a in z]
            full.append(z)
            cols.append(z)
    assert len(cols) == n - eaten, (len(cols), n, eaten)
    return np.array(cols, dtype=object).T, eaten


def numbers(d, p, tm, y, nu=True):
    """b565_walk.Phys.numbers in multiprecision (same formulas, no thresholds): the dict of that function, with floats at the end. p.c is the draw, already cut."""
    t = tm.tensors(p.c)
    ph, out = d["phase"], {}
    od, ev = p.co["d"] == ph["d"], p.co["d"] != ph["d"]
    ob, eb = p.r["d"] == ph["d"], p.r["d"] != ph["d"]
    lq = null(t["MQ"], 3)
    mo, me = t["Md"][np.ix_(ob, od)], t["Md"][np.ix_(eb, ev)]
    ld = null(mo, 3)
    full = {"Q": sv(t["MQ"]), "octet": [abs(2 * z) for z in t["Moctet"].ravel()], "W3": [abs(2 * z) for z in t["MW3"].ravel()]}
    ua, st0, vb = svd(me)
    st = sorted(st0)
    full["d"] = sorted([*sv(mo), *st])
    assert not d["vec"]                                                  # no vector eats an e in this content
    m = t["Me"]
    full["e"], le = sv(m), null(m, m.shape[1] - m.shape[0])
    if le.shape[1] > 3:
        le = le[:, -3:]
    ml = t["ML"]
    a = ml[np.ix_(p.oh, p.ol)]
    u, s, w = svd(a)
    n = min(a.shape)
    hu, hd, mu, rest = conj(u[:, n - 1]), conj(w[n - 1]), s[n - 1], s[: n - 1]
    la, lb = p.r["L"] != ph["Hu"], p.co["L"] == ph["L"]
    mm = ml[np.ix_(la, lb)]
    full["L"], ll = sorted([*rest, *sv(mm)]), null(mm, 3)
    yu = np.einsum("abc,ai,c->ib", t["yu"], lq, hu)
    yd = np.einsum("abc,ai,bj,c->ij", t["yd"], lq, ld, hd)
    ye = np.einsum("abc,ai,bj,c->ij", t["ye"], ll, le, hd)
    big = {k: max([*z, mp.mpf("1e-300")]) for k, z in (("Q", sv(t["MQ"])), ("d", full["d"]), ("e", full["e"]), ("L", [*full["L"], mu]))}
    out["massless in multiprecision"] = {k: int(sum(z < ZERO * big[k] for z in full[k])) for k in ("Q", "d", "e", "L")} | {k: int(sum(z == 0 for z in full[k])) for k in ("W3", "octet")}
    out["mu is zero in multiprecision"] = bool(mu < ZERO * big["L"])
    for k, z in full.items():
        out[k] = np.array([float(x) for x in z])
    out["even d"] = np.array([float(x) for x in st])
    out["vector"] = np.array([np.nan])
    syu, syd, sye = svd(yu), svd(yd), svd(ye)
    out |= {"mu": float(mu), "top weight": float(abs(hu[d["cubic"][0]]) ** 2), "tuned entry times": None, "yu": np.array([float(x) for x in sorted(syu[1])]), "yd": np.array([float(x) for x in sorted(syd[1])]),
            "ye": np.array([float(x) for x in sorted(sye[1])])}
    # forces (logarithms of the masses: double precision from here on)
    pairs = {aw.TYPE[k]: aw.MS * np.maximum(out[k], 1e-15) for k in p.kinds}
    f = p.f.f0 - sum(p.f.shift(k, np.log(x)) for k, x in pairs.items() if k not in "8T")
    g = f - sum(p.f.shift(k, np.log(pairs[k])) for k in "8T")
    out["forces"] = np.abs(g).max(2).min(0)
    h = f[None]
    for one in (p.one8, p.f.one["T"]):
        h = (h[:, None] - one[None]).reshape(-1, *f.shape)
    out["forces, octet and W3 chosen"] = float(np.abs(h).max(3).min())
    out["forces by m_S, octet and W3 chosen"] = np.abs(h).max(3).min((0, 1))
    out["W3 over octet"] = float(full["W3"][0] / full["octet"][0]) if full["octet"][0] != 0 else float("inf")
    # proton: the rotations in multiprecision, the rates in double precision
    A, F = t["A"], t["F"]
    a2 = A + A.transpose(1, 0, 2) * (1 - np.eye(len(A), dtype=int))[:, :, None]
    ff = F + F.transpose(1, 0, 2, 3) * (1 - np.eye(len(F), dtype=int))[:, :, None, None]
    rot, yy = {}, {}
    for k, (q, s, b) in (("u", syu), ("d", syd), ("e", sye)):
        rot[k], yy[k] = (cplx(conj(q[:, ::-1])), cplx(conj(b[::-1]).T)), np.array([float(x) for x in s[::-1]])
    uac, vbc = conj(ua), conj(vb)
    z = {"A": np.einsum("abd,ai,bj,ds->ijs", a2, lq, lq, uac), "Ap": np.einsum("ued,eb,ds->ubs", t["Ap"], le, uac), "B": np.einsum("qld,qi,la,sd->ias", t["B"], lq, ll, vbc),
         "Bp": np.einsum("ucd,ca,sd->uas", t["Bp"], ld, vbc), "F": np.einsum("abcl,ai,bj,ck,lm->ijkm", ff, lq, lq, lq, ll), "R": np.einsum("uvde,da,eb->uvab", t["R"], ld, le)}
    z = {k: cplx(x) for k, x in z.items()} | {"S": np.maximum(np.array([float(x) for x in st0]), 1e-15), "rot": rot, "y": yy}
    with np.errstate(all="ignore"):
        out["p5, p6"] = bk.proton(z)
    out["QQQL and uude, direct"] = [float(np.abs(z["F"]).max()), float(np.abs(z["R"]).max())]
    # neutral fermions
    if nu:
        nn = t["MN"] + t["MN"].T
        gold = [[sum(a[i, j] * y[j] for j in np.flatnonzero(a[i])) for i in range(a.shape[0])] for a in d["vec N"]]
        gold = [g for g in gold if mp.sqrt(sum(abs(x) ** 2 for x in g)) > mp.mpf("1e-30")]
        pr, eaten = complement(gold, len(nn))
        yn = np.einsum("abc,ai,b->ic", t["yn"], ll, hu)
        M, D = mp.matrix((pr.T @ nn @ pr).tolist()), mp.matrix((yn @ pr).tolist()) * mp.mpf(aw.VH) / mp.mpf(aw.MS)
        q = neutral(M, D) | {"eaten": eaten}
        out["neutral"] = q
        out["neutrinos, eV"], out["Dirac, eV"], out["N without mass"], out["lightest N"] = q["seesaw alone eV"], max(q["Dirac with the massless N, eV"], default=0.0), q["N without mass"], (q["lightest N with mass, GeV (pivot)"] or 0.0) / aw.MS
    else:
        out["neutrinos, eV"], out["Dirac, eV"], out["N without mass"], out["lightest N"] = [0.0, 0.0, 0.0], 0.0, -1, 1.0
    return out


def measure(d, p, tm, y, k, seed, nu=True, order=None):
    """chosen_551d_descent.measure with the numbers of multiprecision (same draw, same cut)."""
    if ("c", seed, order or k) not in th.STORE:
        p.draw(np.random.default_rng(seed))
        so.cut(p, d, order or k)
        th.STORE["c", seed, order or k] = p.c.copy()
    p.c = th.STORE["c", seed, order or k].copy()
    r = numbers(d, p, tm, y, nu)
    old = p.numbers
    p.numbers = lambda v, full=False: r
    try:
        q, _ = cd.measure(d, p, np.array([complex(z) for z in y]), order or k, seed)
    finally:
        p.numbers = old
    q["massless in multiprecision"], q["mu is zero in multiprecision"] = r["massless in multiprecision"], r["mu is zero in multiprecision"]
    # the residuals of the forces in the form of task 551d-unify: nothing refitted or octet and W3 fitted; m_S free or at least what proton dimension 5 asks
    need = min(max(q["dim 5"], 9.0), 12.0)
    sel = np.log10(cd.jt.FMS) >= need - 0.21
    q |= {"W3 over octet": r["W3 over octet"], "log10 octet GeV": cd.lg(float(r["octet"][0]) * aw.MS), "log10 W3 GeV": cd.lg(float(r["W3"][0]) * aw.MS), "forces, nothing refitted, m_S free": float(np.min(r["forces"])),
          "forces, nothing refitted, m_S from dimension 5": float(np.min(np.asarray(r["forces"])[sel])), "forces, octet and W3 fitted, m_S free": float(np.min(r["forces by m_S, octet and W3 chosen"])),
          "forces, octet and W3 fitted, m_S from dimension 5": float(np.min(np.asarray(r["forces by m_S, octet and W3 chosen"])[sel]))}
    if nu:
        q["neutral"] = r["neutral"]
    return q


def items(q):
    """The ten items of chosen_551d_descent.items; item 13 by the light spectrum in multiprecision when it is there (climb_551d_nu.passes)."""
    it = cd.items(q)
    if "neutral" in q:
        it[-1] = cn.passes(q["neutral"])
    return it


def summary(rows, its):
    it = np.array(its)
    tot = it.sum(1) + 2
    qs = lambda f: [float(f"{x:.3g}") for x in np.percentile([f(q) for q in rows], [5, 50, 95])]  # noqa: E731
    keys = ("mu GeV", "forces", "forces, octet and W3 chosen", "dim 5", "dim 6", "y_t", "top weight", "charm/top", "up/top", "bottom/top", "strange/bottom", "down/bottom", "tau/bottom", "mu/tau", "e/tau", "least coloured GeV", "least colourless GeV")
    if "W3 over octet" in rows[0]:
        keys = (*keys, "W3 over octet", "log10 octet GeV", "log10 W3 GeV", "forces, nothing refitted, m_S free", "forces, nothing refitted, m_S from dimension 5", "forces, octet and W3 fitted, m_S free", "forces, octet and W3 fitted, m_S from dimension 5")
    out = {"draws": len(rows), "pass by item": dict(zip(cd.ITEMS, it.mean(0).round(3).tolist(), strict=True)), "histogram of the number passed of 13": np.bincount(tot, minlength=14).tolist(),
           "fraction with at least 11, 12, 13": [float((tot >= n).mean()) for n in (11, 12, 13)], "M in at least 5 % and in at least 50 % of the draws": [int(np.sort(tot)[::-1][max(0, int(np.ceil(0.05 * len(tot))) - 1)]), int(np.median(tot))],
           "quantiles 5, 50, 95 %": {key: qs(lambda q, key=key: q[key]) for key in keys},
           "log10 pair masses GeV, median by state": {t: np.round(np.median([q["log pair masses GeV"][t] for q in rows], 0), 2).tolist() for t in rows[0]["log pair masses GeV"]}}
    return out


def checks(path, file, name, out, draws=20, double=200, order=None):
    draws, double = int(draws), int(double)
    rec, sy, y, keys = stored(file, name)
    k = rec["degree"]
    order = int(order) if order else None
    V, rf, rd, _, neq = sy.measure(y)
    res = {"point": rec["name"], "variant": rec["variant"], "wdraw": rec["wdraw"], "degree": k, "order of the masses": order or k, "V": mp.nstr(V, 3), "relative residual F, D": [mp.nstr(rf, 3), mp.nstr(rd, 3)], "equations with a term": neq, "fields on": int(sum(z != 0 for z in y)),
           "fields of monomial A that are off": [f for f in ("(3, 0)", "(35, 1)", "(48, 0)", "(61, 1)", "(64, 0)", "(111, 0)", "(113, 0)", "(123, 0)") if y[keys.index(f)] == 0],
           "zero threshold (relative, multiprecision)": float(ZERO), "digits": mp.mp.dps, "thresholds Delta/k (colour, weak, hypercharge)": cl.THR}
    print(json.dumps(res), flush=True)
    v = np.array([complex(z) for z in y])
    for thr in (False,) if os.environ.get("NOTHR") else (False, True):   # NOTHR=1: only without the string thresholds (they move the forces item alone)
        cl.thresholds(thr)
        d, m, p = rl.build(path, rec["variant"], rec["wdraw"], k, show=False)
        cd.K = k
        tm = Terms(d, p, y)
        for nm in "AB":
            cl.law(nm)
            t0 = time.time()
            key = f"law {nm}, {'with' if thr else 'without'} string thresholds"
            rows2 = [cd.measure(d, p, v, order or k, s)[0] for s in range(100, 100 + double)]
            res[key] = {"double precision": summary(rows2, [cd.items(q) for q in rows2]) | {"massless pairs by the 1e-12 threshold (median)": float(np.median([q["massless"] for q in rows2])),
                                                                                             "N without mass by the 1e-13 threshold (counts)": np.bincount([q["N without mass"] for q in rows2]).tolist(), "Dirac eV, 5 50 95 %": [float(f"{x:.3g}") for x in np.percentile([q["Dirac eV"] for q in rows2], [5, 50, 95])]}}
            rows = [measure(d, p, tm, y, k, s, nu=not thr, order=order) for s in range(100, 100 + draws)]
            its = [items(q) for q in rows]
            if thr:                                                      # the neutral sector does not depend on the thresholds: item 13 from the run without them
                for a, b in zip(its, res[key.replace("with ", "without ")]["multiprecision"]["item 13 by draw"], strict=True):
                    a[-1] = b
            sm = summary(rows, its)
            sm["massless in multiprecision, by draw (type: count)"] = [q["massless in multiprecision"] for q in rows][:3] + ["..."]
            sm["draws with a massless pair in multiprecision"] = int(sum(any(q["massless in multiprecision"].values()) for q in rows))
            sm["massless pairs in multiprecision by type (largest over the draws)"] = {t: int(max(q["massless in multiprecision"][t] for q in rows)) for t in rows[0]["massless in multiprecision"]}
            sm["draws with mu zero in multiprecision"] = int(sum(q["mu is zero in multiprecision"] for q in rows))
            sm["item 13 by draw"] = [bool(a[-1]) for a in its]
            if not thr:
                ne = [q["neutral"] for q in rows]
                qs = lambda f, ne=ne: [float(f"{x:.3g}") for x in np.percentile([f(q) for q in ne], [5, 50, 95])]  # noqa: E731
                sm["neutral"] = {"N": ne[0]["N"], "eaten": ne[0]["eaten"], "N without mass (counts)": np.bincount([q["N without mass"] for q in ne]).tolist(), "lightest N with mass GeV": qs(lambda q: q["lightest N with mass, GeV (pivot)"]),
                                 "least pivot over the largest": qs(lambda q: q["least pivots over the largest"][-1]), "three lightest states eV: lightest, second, third": [qs(lambda q, i=i: q["light states eV"][i]) for i in range(3)],
                                 "heaviest light state of all, eV": qs(lambda q: max(q["light states eV"])), "largest Dirac mass with a massless N, eV": qs(lambda q: max(q["Dirac with the massless N, eV"], default=0.0)),
                                 "seesaw alone, heaviest eV": qs(lambda q: q["seesaw alone eV"][2]), "rows": ne}
            dif = np.array(its) != np.array([cd.items(q) for q in rows2[:draws]])
            sm["draws (of the multiprecision ones) where the double-precision verdict of an item differs"] = dict(zip(cd.ITEMS, dif.sum(0).tolist(), strict=True))
            res[key]["multiprecision"] = sm
            print(key, f"{time.time() - t0:.0f} s", json.dumps({a: b for a, b in sm.items() if a not in ("neutral", "quantiles 5, 50, 95 %", "log10 pair masses GeV, median by state")}), flush=True)
            print("   double:", json.dumps({a: b for a, b in res[key]["double precision"].items() if a not in ("quantiles 5, 50, 95 %", "log10 pair masses GeV, median by state")}), flush=True)
            if not thr:
                print("   neutral:", json.dumps({a: b for a, b in sm["neutral"].items() if a != "rows"}), flush=True)
            json.dump(res, open(out, "w"), indent=1, default=float)
    cl.thresholds(False)
    cl.law("A")


if __name__ == "__main__":
    {"cert": cert, "verify": verify, "checks": checks}[sys.argv[1]](*sys.argv[2:])
