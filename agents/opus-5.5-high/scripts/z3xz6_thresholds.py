"""One-loop string thresholds of the Z3 x Z6 models A6 (torsion 0, lift 0) and A6 (1, 2).

Delta_a = int_F d^2 tau / tau_2 (B_a - b_a), B_a = -2 str r0^2 (Q_a^2 - t_a^2 / (4 pi tau_2)),
t_a^2 = k_a / 2
(hep-th/9205070; N = 1). Definition of the models: class Model of z3xz6_check_spectrum.py (h, s,
right
rotations written as shifts, torsion). For the pair of elements (n, m), W_n = n1 W_theta + n2 W_phi:
  left   sum over P_L of q^(P^2/2) e(W_m.(P - W_n/2)) (1, Q^2), over eta^24 with 8 bosons
  reversed by nu:
         n1 even, m1 even  all P of Gamma + W_n
         n1 even, m1 odd   the P kept by nu, 8 bosons (eta(t) / eta(2 t))^8 / eta^8
         n1 odd,  m1 even  the projections, `copies` times, (eta(t) / eta(t / 2))^8 / eta^8
         n1 odd,  m1 odd   the previous case for (n, m - n) at tau + 1
  right  the same with E6 + V_n and the bosonised fermions V - S, over eta^12.
Left and right are joined by the class j of the spacetime A2 = class of the right E6. Vectors are
listed
up to norm BOUND and grouped by norm; nothing is fitted. Families of sectors, each modular
invariant:
0: N = 1; 1, 2, 3: both elements leave plane 1, 2 or 3 of the right movers fixed (N = 2).

Run: python FILE control | python FILE model A6 0 0 | ... A6 1 2 | ... A8 2 1
"""

import itertools
import json
import sys
import time

import numpy as np
import z3xz6_check_spectrum as cs
from local_thresholds import e8, eta

BOUND = 13.0
C = cs.C.astype(float)
OM = cs.OM / 3
HERE = cs.HERE


def ph(x):
    return np.exp(2j * np.pi * x)


def short(center, basis, gram, bound):
    """All vectors center + z.basis with norm <= bound (Fincke-Pohst, one coordinate at a time)."""
    b = np.atleast_2d(np.array(basis, float))
    g = b @ gram @ b.T
    n, low = len(g), np.linalg.cholesky(g)
    t = np.linalg.solve(g, b @ gram @ np.array(center, float))
    x, left = np.zeros((1, n)), np.array([bound + 1e-9])  # x = z + t
    for i in range(n - 1, -1, -1):
        off = x[:, i + 1 :] @ low[i + 1 :, i]
        r = np.sqrt(np.maximum(left, 0))
        lo = np.ceil((-off - r) / low[i, i] - t[i] - 1e-9)
        cnt = np.maximum(np.floor((-off + r) / low[i, i] - t[i] + 1e-9) - lo + 1, 0).astype(int)
        k = np.repeat(np.arange(len(x)), cnt)
        z = lo[k] + np.arange(len(k)) - np.repeat(np.cumsum(cnt) - cnt, cnt)
        x = x[k]
        x[:, i] = z + t[i]
        left = left[k] - (x[:, i] * low[i, i] + off[k]) ** 2
        ok = left > -2e-9
        x, left = x[ok], left[ok]
    return np.array(center) + (x - t) @ b


class Table:
    """sum over the rows y of e(y.w) (1, Q, Q^2) q^(norm/2) for several w; Q = y.u for each u."""

    def __init__(self, y, norm, ws, us=None):
        us = np.zeros((0, y.shape[1])) if us is None else us
        self.d = len(us)
        _, first, inv = np.unique(np.round(norm, 6), return_index=True, return_inverse=True)
        self.norm = norm[first] if len(y) else np.zeros(1)
        self.c = np.zeros((len(ws), len(self.norm), 1 + 2 * self.d), complex)
        if not len(y):
            return
        order = np.argsort(inv, kind="stable")
        cut = np.r_[0, np.flatnonzero(np.diff(inv[order])) + 1]
        y = y[order]
        x = y @ us.T
        mom = np.hstack([np.ones((len(y), 1)), x, x**2])
        for i, w in enumerate(ws):
            self.c[i] = np.add.reduceat(ph(y @ w)[:, None] * mom, cut, axis=0)

    def __call__(self, tau):
        return np.einsum("wnk,nz->wzk", self.c, np.exp(1j * np.pi * np.outer(self.norm, tau)))


def times(x, y, d):
    z = np.empty(np.broadcast_shapes(x.shape, y.shape), complex)
    i, j = slice(1, 1 + d), slice(1 + d, 1 + 2 * d)
    z[..., 0] = x[..., 0] * y[..., 0]
    z[..., i] = x[..., i] * y[..., :1] + x[..., :1] * y[..., i]
    z[..., j] = x[..., j] * y[..., :1] + 2 * x[..., i] * y[..., i] + x[..., :1] * y[..., j]
    return z


def norms(y):
    return np.einsum("ni,ij,nj->n", y, C, y)


class Partition:
    """Pairs (n, m) of the group; left and right functions. dirs: rows of 24 root coordinates."""

    def __init__(self, model, dirs, bound=BOUND):
        self.m, self.bound = model, bound
        self.dirs = np.array(dirs, float).reshape(-1, 24)
        self.d = len(self.dirs)
        self.g24 = np.kron(np.eye(4), C)
        self.t2 = np.einsum("ni,ij,nj->n", self.dirs, self.g24, self.dirs)
        self.u = [self.dirs[:, 6 * i : 6 * i + 6] @ C for i in range(4)]
        self.h = model.h / cs.U
        self.vr, self.r, self.tor = model.vr, model.r, float(model.t)
        self.elements = list(itertools.product(*map(range, model.order)))
        self.size = len(self.elements)
        self.memo = {}

    # ---------------------------------------------------------------- pieces of the left lattice
    def cosets(self, cut, shift):
        """{(class, j): vectors of E6* of this class + shift, projected off the A2 if cut}."""
        out, b = {}, cs.Block(cut, False, np.zeros(6))
        for c in range(3):
            reps = {}
            for v in itertools.product(range(-1, 2), repeat=6) if cut else [(0,) * 6]:
                w = 3 * np.array(v) + c * cs.OM
                reps.setdefault(b.a2(w, 3) if cut else 0, w / 3)
            for j, w in reps.items():
                out[c, j] = short(w @ b.p + shift, b.basis, C, self.bound)
        return out

    def left(self, n, ms, one, tau):
        """[len(ms), 3, points, 1 + D] for the sector n; `one`: n1 and m1 odd (at tau + 1)."""
        n1, m1 = n[0] * self.m.nu1[0] % 2, ms[0][0] * self.m.nu1[0] % 2
        kind = "half" if n1 else "fix" if m1 else "all"
        key = (n, tuple(ms))
        if key not in self.memo:
            self.memo.clear()
            self.memo[key] = self.tables(n, ms, one, kind)
        parts = self.memo[key]
        t = tau + 1 if one else tau
        d, val = self.d, {}

        def v(x):
            if id(x) not in val:
                val[id(x)] = x(t)
            return val[id(x)]

        out = np.zeros((len(ms), 3, len(t), 1 + 2 * d), complex)
        for j, fs in parts:
            x = v(fs[0])
            for f in fs[1:]:
                x = times(x, v(f), d)
            out[:, j] += x
        e = eta(t)
        osc = {
            "all": lambda: e**-24.0,
            "fix": lambda: e**-16.0 * (e / eta(2 * t)) ** 8,
            "half": lambda: self.m.copies * e**-16.0 * (e / eta(t / 2)) ** 8,
        }[kind]()
        return np.concatenate([out[..., :1], out[..., 1 + d :]], -1) * osc[None, None, :, None]

    def tables(self, n, ms, one, kind):
        sh = (np.array(n) @ self.h).reshape(4, 6)
        mm = [np.array(m) - (np.array(n) if one else 0) for m in ms]
        w = np.array([(x @ self.h).reshape(4, 6) @ C for x in mm])  # [m, block, 6]
        at = 2 if self.m.case == "A" else 3
        u, bd = self.u, self.bound
        two = {k: Table(y, norms(y), w[:, at], u[at]) for k, y in self.cosets(True, sh[at]).items()}
        other = 5 - at
        flip = cs.FLIP
        if at == 3:
            raise NotImplementedError("case B")
        plain = {c: y for (c, _), y in self.cosets(False, sh[other]).items()}
        if kind == "half":  # projections on the invariant space, all classes together
            b = cs.Block(False, True, np.zeros(6))
            y = np.vstack([short(c * OM @ b.p + sh[3], b.basis, C, bd) for c in range(3)])
            y = y[np.unique(np.round(y, 6) + 0.0, axis=0, return_index=True)[1]]
            t3 = Table(y, norms(y), w[:, 3], u[3])
            t01 = {}
            for c in range(3):
                y = short(c * OM + 2 * sh[0], np.eye(6), C, 2 * bd) / 2
                t01[c] = Table(y, 2 * norms(y), 2 * w[:, 0], 2 * u[0])
            return [(j, (t01[c], two[c, j], t3)) for c, j in two]
        if kind == "fix":
            y = plain[0]
            y = y[np.abs(y @ flip - y).max(1) < 1e-7]
            t3 = Table(y, norms(y), w[:, 3], u[3])
            t01 = {}
            for c in range(3):
                y = short(c * OM + sh[0], np.eye(6), C, bd / 2)
                t01[c] = Table(y, 2 * norms(y), 2 * w[:, 0], 2 * u[0])
            return [(j, (t01[2 * c % 3], two[c, j], t3)) for c, j in two]
        t3 = {c: Table(y, norms(y), w[:, 3], u[3]) for c, y in plain.items()}
        t0 = {}
        for c in range(3):
            y = short(c * OM + sh[0], np.eye(6), C, bd)
            t0[c] = Table(y, norms(y), w[:, 0], u[0])
        out = []
        for a, b, c, f in cs.CODE:
            out += [(j, (t0[a], t0[b], t3[f], two[c, j])) for j in range(3)]
        return out

    # ---------------------------------------------------------------- right movers
    def right(self, n, ms, one, tau):
        """[len(ms), 3, points]: E6 + V_n times (V - S) + r_n with r0^2, before conjugation."""
        t = tau + 1 if one else tau
        v, rn = np.array(n) @ self.vr, np.array(n) @ self.r
        mm = [np.array(m) - (np.array(n) if one else 0) for m in ms]
        wv, wr = (np.array([x @ y for x in mm]) for y in (self.vr, self.r))
        e6 = []
        for c in range(3):
            y = short(c * OM + v, np.eye(6), C, self.bound)
            e6.append(Table(y, norms(y), wv @ C)(t)[..., 0])
        box = np.array(list(itertools.product(range(-4, 6), repeat=4)), float) - np.round(rn)
        vec, spin = box[box.sum(1) % 2 == 1], box - 0.5
        spin = spin[np.round(spin.sum(1)) % 2 == 0]
        r = np.vstack([vec, spin]) + rn
        sg = np.r_[np.ones(len(vec)), -np.ones(len(spin))] * r[:, 0] ** 2
        nr = (r**2).sum(1)
        ok = (nr <= self.bound) & (sg != 0)
        f = np.einsum(
            "wr,rz->wz", ph(wr @ r[ok].T) * sg[ok], np.exp(1j * np.pi * np.outer(nr[ok], t))
        )
        return np.stack(e6, 1) * f[:, None] / eta(t) ** 12

    def phase(self, n, m, one):
        """The part of the phase that does not depend on P."""
        n_, mm = np.array(n), np.array(m) - (np.array(n) if one else 0)
        x = -(n_ @ self.h @ self.g24 @ self.h.T @ mm) / 2
        x += (n_ @ self.vr @ C @ self.vr.T @ mm + n_ @ self.r @ self.r.T @ mm) / 2
        if len(n) == 2:
            x += self.tor * (n[0] * m[1] - n[1] * m[0])
        return ph(x)

    # ---------------------------------------------------------------- sums over sectors
    def groups(self, n):
        """[(one, list of m)]: m1 even and odd apart."""
        nu = self.m.nu1[0]
        for par in range(2 if nu % 2 else 1):
            ms = [m for m in self.elements if not nu % 2 or m[0] % 2 == par]
            yield bool(nu * n[0] % 2 and par), ms

    def family(self, n, m):
        """0: N = 1; 1, 2, 3: common fixed plane; None: N = 4."""
        x = np.round(3 * (np.array([n, m]) @ self.r)[:, 1:]).astype(int) % 3
        if (self.r * 3 - np.round(self.r * 3)).any():  # one order-6 twist: planes by angles
            x = np.round(6 * (np.array([n, m]) @ self.r)[:, 1:]).astype(int) % 6
        fixed = [i for i in range(3) if not x[:, i].any()]
        return None if len(fixed) == 3 else fixed[0] + 1 if fixed else 0

    def raw(self, tl, tr=None, only=None):
        """[4 families, points, 1 + D] of -2 str r0^2 (1, Q^2). tl: moduli of the left movers; tr
        (default
        the same): [len(tl), k] moduli of the right movers, and then the average over tl is
        taken."""
        avg = tr is not None
        rt = tl if not avg else tr.ravel()
        out = np.zeros((4, tr.shape[1] if avg else len(tl), 1 + self.d), complex)
        for n in only or self.elements:
            for one, ms in self.groups(n):
                fam = [self.family(n, m) for m in ms]
                if not any(f is not None for f in fam):
                    continue
                left = self.left(n, ms, one, tl)
                r = self.right(n, ms, one, rt).conj()
                pre = np.array([self.phase(n, m, one) for m in ms])
                for f in range(4):
                    i = [k for k, y in enumerate(fam) if y == f]
                    if not i:
                        continue
                    if avg:
                        r2 = r[i].reshape(len(i), 3, *tr.shape)
                        x = np.einsum("w,wjzk,wjzt->tk", pre[i], left[i], r2) / len(tl)
                    else:
                        x = np.einsum("w,wjzk,wjz->zk", pre[i], left[i], r[i])
                    out[f] += -2 * x / self.size
        return out

    def full(self, raw, tau2):
        """tau_2-dependent charge insertion: [families, points, D]."""
        return raw[..., 1:] - raw[..., :1] * self.t2 / (4 * np.pi * np.array(tau2)[None, :, None])


def nodes(n1, n2):
    """Fundamental domain below tau_2 = 1."""
    x, wx = np.polynomial.legendre.leggauss(n1)
    y, wy = np.polynomial.legendre.leggauss(n2)
    u = np.concatenate([-(x + 1) / 4, (x + 1) / 4])
    wu = np.concatenate([wx, wx]) / 4
    lo = np.sqrt(1 - u * u)
    t2 = lo[:, None] + (1 - lo)[:, None] * (y + 1) / 2
    return (u[:, None] + 1j * t2).ravel(), (wu[:, None] * wy * (1 - lo)[:, None] / 2).ravel()


def integrate(p, n=(10, 10, 10, 20), cut=40.0):
    """b, Delta, and the part of Delta from the -t^2 / (4 pi tau_2) term, for each family and
    direction.
    Above tau_2 = 1 the average over tau_1 is taken with Im tau_L = 1 and Im tau_R = 2 tau_2 - 1,
    which keeps
    exactly the terms with equal left and right levels."""
    pts, w = nodes(*n[:2])
    edges = [1, 1.5, 2.5, 4.5, 9, 18, cut]
    z, wz = np.polynomial.legendre.leggauss(n[2])
    t2 = np.concatenate([(a + b) / 2 + (b - a) / 2 * z for a, b in itertools.pairwise(edges)])
    wt = np.concatenate([(b - a) / 2 * wz for a, b in itertools.pairwise(edges)])
    t1 = np.arange(n[3]) / n[3]
    all2 = np.r_[t2, 80.0]
    tail = p.raw(t1 + 1j, t1[:, None] + 1j * (2 * all2 - 1)[None, :])
    c = tail[:, -1].real  # massless part
    low = p.raw(pts)
    b = c[:, 1:]
    y2 = pts.imag
    d = np.einsum("fzk,z->fk", p.full(low, y2) - b[:, None], w / y2)
    d += np.einsum("fzk,z->fk", p.full(tail[:, :-1], t2) - b[:, None], wt / t2)
    u = np.einsum("fz,z->f", low[..., 0], w / y2**2) + np.einsum(
        "fz,z->f", tail[:, :-1, 0], wt / t2**2
    )
    u = u + c[:, 0] / cut
    d -= c[:, :1] * p.t2 / (4 * np.pi * cut)
    assert max(np.abs(d.imag).max(), np.abs(u.imag).max()) < 1e-7, (d, u)
    return b, d.real, -u.real / (4 * np.pi), c[:, 0]


def modular_error(p, seed=1):
    rng = np.random.default_rng(seed)
    tau = rng.uniform(-0.5, 0.5, 3) + 1j * rng.uniform(0.95, 1.15, 3)
    f = [p.full(p.raw(x), x.imag) * x.imag[None, :, None] for x in (tau, tau + 1, -1 / tau)]
    size = np.abs(f[0]).max(1) + 1e-30  # each family and each direction on its own
    return [
        [float((np.abs(g - f[0]).max(1) / size)[i].max()) for i in range(4)] for g in f[1:]
    ], size


# -------------------------------------------------------------------- directions of the forces


def directions(rec):
    """Names, 24-coordinate vectors t with P.t = charge, and levels 2 t^2, from the field file."""

    def full(v):
        v = np.array([float(cs.Fr(str(x))) for x in v])
        return np.r_[v[:6], v[:6], v[6:]]

    g24 = np.kron(np.eye(4), C)
    names, out, ng = [], [], []
    for f in rec["group"]:
        a = full(f["simple roots (charge units)"][0]) / 432
        t = a / (a @ g24 @ a)
        nm = f["factor"] + ("" if not f["Standard Model"] else " SM")
        names.append({"A2 SM": "colour", "A1 SM": "weak"}.get(nm, "hidden " + f["factor"]))
        out.append(t)
        ng.append({"A1": 2, "A2": 3, "A3": 4}[f["factor"]])
    for i, x in enumerate(rec["U1 generators (charge units, first 6Y, second anomalous)"]):
        names.append(["Y", "anomalous U1"][i] if i < 2 else f"U1 {i}")
        out.append(432 * full(x) / (6 if i == 0 else 1))
        ng.append(0)
    out = np.array(out)
    for i in range(len(out)):  # the U(1) of the hidden sector: normalised to level 1
        if names[i][:2] in ("an", "U1"):
            out[i] /= np.sqrt(2 * out[i] @ g24 @ out[i])
    return names, out, 2 * np.einsum("ni,ij,nj->n", out, g24, out), ng


def record(row, torsion, lift):
    if (row, torsion, lift) == ("A6", 0, 0):
        return json.loads((HERE / "data/z3xz6_check_fields.json").read_text("utf8"))["A6"]
    path = HERE / "data/z3xz6_sib_fields.json"  # of branch local-z3xz6-siblings @ 148ae138
    if not path.exists():
        path = HERE.parents[1] / "local" / "sib_fields.json"  # a copy of it
    return json.loads(path.read_text("utf8"))[f"{row}_t{torsion}_l{lift}"]


def spectrum_b(rec, dirs, ng):
    """sum of Q^2 over the stored chiral fields minus 3 C_2(G)."""
    g24 = np.kron(np.eye(4), C)
    q = np.array([f["charge"] for f in rec["fields"]], float) / 432
    q = np.hstack([q[:, :6], q])
    return ((q @ g24 @ dirs.T) ** 2).sum(0) - 3 * np.array(ng)


def peak():
    """Largest memory of this process in MB (Windows; elsewhere None)."""
    try:
        import ctypes

        class Mem(ctypes.Structure):
            _fields_ = [("cb", ctypes.c_ulong), ("faults", ctypes.c_ulong)] + [
                (f"x{i}", ctypes.c_size_t) for i in range(8)
            ]

        m, k = Mem(), ctypes.windll.kernel32
        k.GetCurrentProcess.restype = ctypes.c_void_p
        f = ctypes.windll.psapi.GetProcessMemoryInfo
        f.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_ulong]
        f(k.GetCurrentProcess(), ctypes.byref(m), ctypes.sizeof(Mem))
        return round(m.x0 / 1e6)
    except AttributeError:
        return None


# -------------------------------------------------------------------- controls


class StandardZ3(Partition):
    """Z3 orbifold with the standard embedding at the E6 point of the torus: left E8 x E8 x E6,
    right E6, both
    glued by classes; every rotation is a shift. Directions: vectors of E8 x E8 (16 coordinates)."""

    def __init__(self, dirs):
        right, _ = cs.right_shifts("Z3")
        _, v, r = right[0]
        self.bound = BOUND
        self.dirs, self.d = np.array(dirs, float), len(dirs)
        self.t2 = (self.dirs**2).sum(1)
        self.vr, self.r, self.tor = np.array([[float(a) for a in v]]), np.array([r], float), 0.0
        self.x = np.r_[1, 1, -2, np.zeros(5)] / 3
        self.elements, self.size = [(i,) for i in range(3)], 3

    def groups(self, n):
        yield False, self.elements

    def phase(self, n, m, one):
        # X^2 = r^2 and the two E6 shifts cancel: only the norms of the shifts remain
        x = -n[0] * m[0] * (self.x @ self.x + self.vr[0] @ C @ self.vr[0]) / 2
        return ph(x + n[0] * m[0] * (self.vr[0] @ C @ self.vr[0] + self.r[0] @ self.r[0]) / 2)

    def left(self, n, ms, one, tau):
        out, zero = np.zeros((len(ms), 3, len(tau), 1 + self.d), complex), np.zeros(8)
        e24 = eta(tau) ** 24
        for i, m in enumerate(ms):
            cl = []
            for c in range(3):
                y = short(c * OM + n[0] * self.vr[0], np.eye(6), C, self.bound)
                cl.append(Table(y, norms(y), [m[0] * self.vr[0] @ C])(tau)[0, :, 0])
            for k, w in enumerate(self.dirs):
                a = e8([zero], n[0] * self.x, m[0] * self.x, w[:8], tau)[0]
                b = e8([zero], zero, zero, w[8:], tau)[0]
                q2 = a[2] * b[0] + 2 * a[1] * b[1] + a[0] * b[2]
                for c in range(3):
                    out[i, c, :, 0] = a[0] * b[0] * cl[c] / e24
                    out[i, c, :, 1 + k] = q2 * cl[c] / e24
        return out


def control():
    """hep-th/9205070: b = 72, 72, -90 for SU(3), E6, E8 and Delta_3 - Delta_8 = 11 (two digits)."""
    z = [0.0] * 8
    p = StandardZ3([[0.5, -0.5, *z[2:], *z], [*z[:6], 0.5, -0.5, *z], [*z, 0.5, -0.5, *z[2:]]])
    err, _ = modular_error(p)
    b, d, _, _ = integrate(p)
    b2, d2, _, _ = integrate(p, (14, 14, 14, 28), 60.0)
    print("Z3 standard embedding: b", b.sum(0), "modular errors", err)
    print(
        "   Delta",
        d2.sum(0),
        "Delta3 - Delta8",
        d2.sum(0)[0] - d2.sum(0)[2],
        "mesh",
        abs(d2 - d).max(),
    )


def run(row, torsion, lift):
    t0 = time.time()
    rec = record(row, torsion, lift)
    want = rec["definition"]
    m = cs.Model(want["case"], [(6, want["216 h"], 1), (3, want["216 s"], 0)], torsion, lift=lift)
    assert (
        str(m.t) == want["torsion t"]
        and [str(x) for x in m.vrf[0]] == want["right theta (V, r)"][0]
    )
    names, dirs, lev, ng = directions(rec)
    p = Partition(m, dirs)
    err, size = modular_error(p)
    print(
        f"{row} ({torsion}, {lift}): modular errors T {err[0]}\n  S {err[1]}\n  size {size}",
        flush=True,
    )
    chir = spectrum_b(rec, dirs, ng)
    b, d, u, c0 = integrate(p)
    print("b of the spectrum - massless part of B:", np.abs(b.sum(0) - chir).max(), flush=True)
    b2, d2, u2, _ = integrate(p, (14, 14, 12, 28), 60.0)
    res = {
        "model": [row, torsion, lift],
        "directions": names,
        "level": lev.tolist(),
        "b": chir.tolist(),
        "b by family": b2.tolist(),
        "Delta/k": (d2.sum(0) / lev).tolist(),
        "Delta/k by family": (d2 / lev).tolist(),
        "common part of Delta/k by family (-1/(8 pi tau_2) term)": (u2 / 2).tolist(),
        "neutral massless part by family": c0.tolist(),
        "modular errors T, S": err,
        "b error": float(np.abs(b2.sum(0) - chir).max()),
        "mesh change of Delta/k": float(np.abs((d2 - d).sum(0) / lev).max()),
    }
    for i, nm in enumerate(names):
        print(
            f"{nm:14s} k {lev[i]:.5f} b {chir[i]:.4f} Delta/k {res['Delta/k'][i]:.7f} families",
            np.round(d2[:, i] / lev[i], 6),
            "b/k",
            np.round(b2[:, i] / lev[i], 5),
        )
    print(
        "common",
        u2 / 2,
        "neutral",
        c0,
        "mesh",
        res["mesh change of Delta/k"],
        round(time.time() - t0),
        "s, peak MB",
        peak(),
    )
    path = HERE / "data/z3xz6_thresholds.json"
    old = json.loads(path.read_text("utf8")) if path.exists() else {}
    old[f"{row} ({torsion}, {lift})"] = res
    path.write_text(json.dumps(old, indent=1) + "\n", encoding="utf8", newline="\n")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf8")
    if sys.argv[1] == "control":
        control()
    else:
        run(sys.argv[2], int(sys.argv[3]), int(sys.argv[4]))
