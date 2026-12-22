"""Model 2532 at the rational point "plane" (226 Weyl fermions): one-loop D-terms, vacua, proton.

`Insertion`, `Tadpole`: D_i = (3/pi) int_F d^2 tau/tau_2^2 tau_2 <J_A psi_i psibar_i>, i = 1, 2, 3,
the torus one-point function of the auxiliary fields: gauge current A times rotation current of the
fermions of plane i. In a supersymmetric model D_1 = D_2 = D_3 = -Tr q. Here not: the full tower
contributes. The two-point function of a massless scalar (charge q, H-momentum r) has at zero
momentum a pole that gives
    m^2 = g^2 M_s^2/(48 pi^2) sum_i r_i (q.D_i)      (roots of the gauge group have q^2 = 1).
In a supersymmetric model this is the Fayet-Iliopoulos mass, g^2 M_P^2 q.Tr q/(192 pi^2) times g^2
with M_s = g M_P/2. NOT included: the part of the two-point function without that pole, and the
currents of the right-moving torus. Checks: modular invariance; massless part = table of states.
`new_labels`: label of the three scalar charges of sector (2, 0) that are new at this point. Their
momentum is P + 2 h with P the projection of a vector v of Gamma; the class of v in A2*/A2 + D4*/D4
gives p. The same rule gives all the known labels of sector (2, 1).
`model`: the selection rules (e6_region_masses.Model) from the stored states.
U1: hypercharge, B-L and W, functionals on the 14 charges; T = anomalous charge.
`study`: masses of extra pairs, Yukawas on the light fermions and proton contacts for a set of vevs.
Selection rules are necessary conditions, no amplitude is computed.

Run (30 s): PYTHONPATH=src:agents/opus-5.5-high/scripts python .../e6_fi_2532.py
Rebuild the data (25 min, 2 GB): --build CACHE with CACHE/orb0.pkl of e6_no_susy_orbits.setup.
"""

import argparse
import json
import math
import pickle
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import e6_no_susy as ns
import e6_region_masses as em
import e6_vacuum_2532 as vc
import e6_vacuum_energy as ve
import e6_vacuum_moduli as vm
import numpy as np
import sympy as sp
from scipy.optimize import linprog, nnls
from scipy.special import expn

from strings4d import front_a3 as fa

DATA = Path(__file__).resolve().parents[1] / "data" / "e6_fi_2532.json"
PI = math.pi


def moments(blocks, tau, nu, charge, start):
    """(S, M): the sums over a glue class of exp(...) and of charge * exp(...), charge = 14 numbers.

    blocks = [(gram, right, points of the classes, basis)], charge[k] = charges of the basis."""
    n = len(start[0])
    S, M = np.ones(n, complex), np.zeros((n, 14), complex)
    for (gram, right, _, b), qb, x0 in zip(blocks, charge, start, strict=True):
        key, inv = np.unique(np.round(x0, 9), axis=0, return_inverse=True)
        key = np.round(key * 20736) / 20736
        t = -np.conj(tau) if right else tau
        low = np.linalg.eigvalsh(gram)[0]
        m = int(math.sqrt(90 / (PI * t.imag * low))) + 2
        z = np.array(np.meshgrid(*[np.arange(-m - 1, m + 1)] * len(gram))).reshape(len(gram), -1).T
        x = z[None] + key[:, None]
        w = np.exp(1j * PI * t * np.einsum("kni,ij,knj->kn", x, gram, x)
                   + 2j * PI * (x @ (b @ nu)))
        s, mom = w.sum(1), np.einsum("kn,kni->ki", w, x) @ qb
        s, mom = s[inv.ravel()], mom[inv.ravel()]
        M = M * s[:, None] + S[:, None] * mom
        S = S * s
    return S, M


def theta_r(a, b, tau):
    n = np.arange(-60, 61) + float(a)
    w = np.exp(1j * PI * tau * n**2 + 2j * PI * n * float(b))
    return w.sum(), (n * w).sum()


def fermions(facs, tau):
    """(product of the factors, the same with r_i inserted for i = 0..3)."""
    x, f = 1, {}
    for side, role, i, a, b in facs:
        t, d = theta_r(a, b, tau)
        if side == "R":
            t, d = np.conj(t), np.conj(d)
        if role == "B":
            x = x / t
        else:
            assert side == "R" and i not in f
            f[i] = t, d
    out = []
    for i in range(4):
        y = x * f[i][1]
        for j in range(4):
            if j != i:
                y = y * f[j][0]
        out.append(y)
    return np.array(out)


class Insertion:
    """tau_2 <J_A psi_i psibar_i> of every pair; arrays (4, 14): H-momentum r_i, charge q_A."""

    def __init__(self, vac):
        self.vac, orb = vac, vac.split.orb
        self.mod = vc.Moduli(vac)
        self.g = vm.num(orb.gram_l - orb.gram_r)
        self.ib = vm.num(orb.I.basis)

    def charges(self, lat, blocks):
        return [b @ vm.num(lat.basis) @ self.g @ self.ib.T for *_, b in blocks]

    def blind(self, rep, tau):
        """Representatives without dependence on the torus."""
        out, cache, e = 0, {}, ve.eta(tau)
        for (el, er, facs), lv in self.vac.data[rep].items():
            key = id(lv.lat), lv.MU.tobytes(), lv.NU.tobytes()
            if key not in cache:
                fr = self.vac.frame_of[id(lv.lat)]
                start = [(fr.reps + lv.MU[0] / lv.D) @ c for _, _, c, _ in fr.blocks]
                start = [c - np.floor(c + 1e-9) for c in start]
                cache[key] = moments(fr.blocks, tau, lv.NU[0] / lv.D,
                                     self.charges(lv.lat, fr.blocks), start)[1].sum(0)
            out = out + lv.C[0] * e**el * np.conj(e) ** er * np.outer(fermions(facs, tau),
                                                                      cache[key])
        return out / abs(e) ** 4                      # tau_2 times the 1/tau_2 of the momenta

    def seed(self, rep, tau):
        """(4, 14, classes of N*/N)."""
        out, cache, e, mod = 0, {}, ve.eta(tau), self.mod
        for (el, er, facs), lv in self.vac.data[rep].items():
            key = lv.NU.tobytes()
            assert not (lv.MU % lv.D).any()
            if key not in cache:
                fr, cls, part, inn = mod.splits[id(lv.lat)]
                nu = lv.NU[0] / lv.D
                on_n = np.round(inn @ nu)
                start = [fr.reps @ c for _, _, c, _ in fr.blocks]
                start = [c - np.floor(c + 1e-9) for c in start]
                w = moments(fr.blocks, tau, nu, self.charges(lv.lat, fr.blocks), start)[1]
                w = w * np.exp(2j * PI * (part @ on_n))[:, None]
                z = np.zeros((14, len(mod.order)), complex)
                for k in range(14):
                    z[k] = np.bincount(cls, w[:, k].real, z.shape[1]) + 1j * np.bincount(
                        cls, w[:, k].imag, z.shape[1])
                cache[key] = z
            x = lv.C[0] * e**el * np.conj(e) ** er * fermions(facs, tau)
            out = out + x[:, None, None] * cache[key]
        return out / abs(e) ** 4

    def constant(self, tau, susy=False):
        out, skip = 0, set(self.mod.moving)
        for p, (rep, word) in self.vac.table.items():
            if p in skip or susy and (p[1] or p[3]):
                continue
            t = ve.act(word, tau)
            key = rep, complex(np.round(t, 12))
            if key not in self.__dict__.setdefault("memo", {}):
                self.memo[key] = self.blind(rep, t)
            out = out + self.memo[key]
        return out / (6 if susy else 12)

    def kernel(self, taus):
        """F_c(tau) of plane 1 for the pairs that depend on the torus: (14, classes, len(taus)).

        Plane 2 gives the opposite, planes 0 and 3 nothing: theta^2 has angles 2/3, 1/3, 0 and the
        derivative of a theta function is odd. The pairs without theta give zero. A pair and its
        inverse give the same (q and r_i change sign together)."""
        mod, n = self.mod, len(taus)
        out = np.zeros((len(mod.order), 14 * n), complex)
        done = set()
        for pair in sorted(mod.moving, key=lambda p: len(self.vac.table[p][1])):
            rep, word = self.vac.table[pair]
            a, al, b, be = pair
            if rep == (0, 0, 0, 1) or (-a % 6, al, -b % 6, be) in done:
                continue
            done.add(pair)
            v = np.empty((len(mod.order), 14, n), complex)
            for k, t in enumerate(taus):
                x = self.seed(rep, ve.act(word, t))
                assert max(abs(x[1] + x[2]).max(), abs(x[[0, 3]]).max()) < 1e-9 * abs(x).max()
                v[..., k] = x[1].T
            v = v.reshape(len(mod.order), -1)
            for k, op in enumerate(word):
                if op == "T":
                    v = v * mod.t[:, None]
                else:
                    t = np.array([ve.act(word[k + 1:], x) for x in taus])
                    v = (mod.s @ v) * np.tile((-1j * t) ** 4 * (1j * np.conj(t)), 14)
            out += v / 6
        return out.reshape(-1, 14, n).transpose(1, 0, 2)


class Tadpole:
    """(3/pi) int_F d^2 tau/tau_2^2 tau_2 <J_A psi_i psibar_i>, a 4 x 14 matrix, at any point."""
    ENERGY = np.arange(-3, 6) / 6

    def __init__(self, ins, nx=7, ny=11, cut=2.5):
        self.mod, self.cut, mod = ins.mod, cut, ins.mod
        self.nodes = [(complex(x, y), 2 * wx * wy / y**2) for x, wx in zip(
            *ve.gauss(nx, 0., .5), strict=True) for y, wy in zip(
            *ve.gauss(ny, math.sqrt(1 - x * x), cut), strict=True)]
        grid, n1 = np.arange(1.5, 4.1, .25), 12
        lines = [complex((k + .5) / n1, y) for y in grid for k in range(n1)]
        taus = [t for t, _ in self.nodes] + lines
        f = ins.kernel(taus)
        c = np.stack([ins.constant(t)[1:].reshape(42) for t in taus], -1)
        self.f, self.c = f[..., :len(self.nodes)], c[:, :len(self.nodes)]
        f = f[..., len(self.nodes):].reshape(*f.shape[:2], len(grid), n1)
        c = c[:, len(self.nodes):].reshape(42, len(grid), n1)
        x1 = np.array([t.real for t in lines[:n1]])
        self.lev0 = self.fit(grid, c.mean(-1).real, -1)         # without momentum in N
        self.levels = {}
        for off in (-4, -2, 0, 2):
            s = mod.norm + off
            g = np.einsum("kcyt,ct->kcy", f, np.exp(1j * PI * np.outer(s, x1))).real / n1
            g = g * np.exp(-PI * np.outer(s, grid))
            out = np.zeros((*g.shape[:2], len(self.ENERGY)))
            for v in np.unique(s.round(9)):
                on = abs(s - v) < 1e-6
                if v / 2 - 1 <= self.ENERGY[-1]:
                    out[:, on] = self.fit(grid, g[:, on], v)
            self.levels[off] = out

    def fit(self, y, g, v):
        """Coefficients of exp(-4 pi y E) over the energies with left energy >= -1."""
        err = 1e-13 * np.exp((3 - max(v, 0)) * PI * y) + 1e6 * np.exp(-4 * PI * y)
        j = (v / 2 - 1 <= self.ENERGY + 1e-9) if v >= 0 else np.ones(len(self.ENERGY), bool)
        a = np.exp(-4 * PI * np.outer(y, self.ENERGY[j])) / err[:, None]
        scale = a.max(0)
        out = np.zeros((*g.shape[:-1], len(self.ENERGY)))
        sol = np.linalg.lstsq(a / scale, (g / err).reshape(-1, len(y)).T, rcond=1e-13)[0].T
        out[..., j] = (sol / scale).reshape(*g.shape[:-1], j.sum())
        return out

    def __call__(self, point, bound=8.):
        """(matrix (planes 1..3) x 14, its massless part)."""
        x, y, c = self.mod.vectors(point, bound)                # without the zero vector
        x2, y2, mod = (x**2).sum(1), (y**2).sum(1), self.mod
        zero = int(mod.classes(np.zeros((1, 10), int))[0])
        sign = np.kron([1, -1, 0], np.ones(14))
        val, mov = np.zeros(42), np.zeros(14)
        for k, (t, wt) in enumerate(self.nodes):
            ph = np.exp(1j * PI * (t * x2 - np.conj(t) * y2))
            z = np.bincount(c, ph.real, len(mod.order)) + 1j * np.bincount(c, ph.imag,
                                                                           len(mod.order))
            z[zero] += 1
            mov += wt * (self.f[..., k] @ z).real
            val += wt * self.c[:, k].real
        n0 = self.lev0 + sign[:, None] * np.tile(self.levels[0][:, zero], (3, 1))
        assert abs(n0[:, self.ENERGY < -1e-9]).max() < 1e-3, n0
        flat = n0[:, 3].copy()
        val += (n0[:, 3:] * expn(2, 4 * PI * self.cut * self.ENERGY[3:])).sum(1) / self.cut
        s = x2 - y2 - mod.norm[c]
        for off, f in self.levels.items():
            hit = np.flatnonzero(abs(s - off) < 1e-6)
            for j, m in enumerate(self.ENERGY):
                n, e = f[:, c[hit], j], m + y2[hit] / 2
                on = (abs(n).max(0) > 1e-3) & (e < .8)
                assert (e[on] > -1e-7).all()
                mov += n[:, on] @ expn(2, 4 * PI * np.maximum(e[on], 0) * self.cut) / self.cut
                flat += sign * np.tile(n[:, on & (e < 1e-7)].sum(1), 3)
        val += sign * np.tile(mov, 3)
        return 3 / PI * val.reshape(3, 14), flat.reshape(3, 14)


# ------------------------------------------------------------------ the three new scalar charges

def new_labels(orb0, orb):
    """{charge (times 6) of the (2, 0) scalars at the point: ({(r, number)}, class of v)} and the
    number of known states of (2, 1) whose label disagrees with the rule."""
    import e6_orbit5_labels as lab
    import e6_orbit_spectra as es
    import verify_610_hamiltonian as vh
    x, m = vc.model(), es.model(json.loads(es.DATA.read_text())[0])
    conv, simple = m.form * m.coords.T * m.gram.inv(), []
    for kind, at, _ in lab.BLOCKS:
        for r in lab.coxeter(m, kind, at)[0]:
            y = sp.zeros(1, 30)
            y[:, slice(24 + at.start, 24 + at.stop)] = r
            simple.append(vm.num(y * conv)[0])
    simple, gr = np.array(simple), vm.num(orb0.gram_r)
    cartan = np.linalg.inv(simple @ gr @ simple.T)
    g, fix = vm.num(orb0.gram_l) - gr, vm.num(orb0.lats[2].basis)
    h, u, rk = fa._int_row_reduce(np.round(fix @ g).astype(int).T.tolist())
    h, u = (np.array([[int(t) for t in row] for row in z[:rk]]) for z in (h, u))

    def cls(p):
        """Class (coordinates in simple roots mod 1, times 6) of v with projection p."""
        t, v = np.round(p @ g @ fix.T).astype(int), np.zeros(28)
        for row, c in zip(h, u, strict=True):
            j = np.flatnonzero(row)[0]
            assert t[j] % row[j] == 0
            k = t[j] // row[j]
            t, v = t - k * row, v + k * c
        assert not t.any()
        return tuple((np.round(simple @ gr @ v @ cartan % 1 * 6) % 6).astype(int).tolist())
    known = {}
    for a, _, q, _, p, _ in json.loads(em.OUT.read_text())["states"]["2532"]["rows"]:
        if a == 2:
            known[tuple(int(6 * Fr(t)) for t in q.split())] = np.array(
                [float(Fr(t)) for t in p.split()]) - np.array([-1, -1, 1, -2, 1, 1]) / 3
    ham = vh.Model(orb, x["representative"], x["eps"])
    ham.seen, out, bad = Counter(), {}, 0
    for al in (0, 1):
        st = ham.states(2, al)
        p, _, r2 = ham.momenta(2, al, -2 * ham.el[2], 0.)
        charge = np.round(6 * (p @ g @ ham.ib.T)).astype(int)
        for q in {k[0] for k in st}:
            for i in np.flatnonzero((charge == q).all(1) & (r2 < 1e-6)):
                c = cls(p[i] - 2 * ham.h - al * ham.delta)
                if al:
                    bad += c != tuple((np.round(known[q] @ cartan % 1 * 6) % 6).astype(int))
                else:
                    out[tuple(map(int, q))] = sorted((k[1][1:3], n) for k, n in st.items()
                                                     if k[0] == q), c
    return out, bad


# ------------------------------------------------------------------ the stored model

def build(cache):
    import e6_charge_rule as cr
    import e6_region_610 as rg
    x, start = vc.model(), cr.Start(Path(cache) / "orb0.pkl")
    orb0 = start.orb
    kept = Path(cache) / "tad.pkl"
    if not kept.exists():
        tad = Tadpole(Insertion(ve.Vacuum(ns.Split(orb0, x["representative"], x["eps"]))))
        tad.mod.vac = tad.mod.s = None
        kept.write_bytes(pickle.dumps(tad))
    tad = pickle.loads(kept.read_bytes())
    points = {p["name"]: vm.point_from(tad.mod, p["y"]) if p["y"] else tad.mod.rational
              for p in vc.load()["points"]}
    out = {"tadpoles": {k: [z.round(7).tolist() for z in tad(p)] for k, p in points.items()}}
    orb = rg.moved(orb0, tad.mod.basis, vc.PLANE)
    labels, bad = new_labels(orb0, orb)
    out["new scalars"] = {
        "labels": [[*k, [[list(map(int, r)), n] for r, n in v], c] for k, (v, c) in labels.items()],
        "exceptions": bad}
    alive, low = em.survivors(orb, x["representative"], x["eps"])
    assert low == 0
    r = start.roots[x["colour_factor"]]
    f, gi = np.array(x["F"], float), start.gi
    out["colour"] = next([a.tolist(), b.tolist()] for a in r for b in r if abs(
        a @ gi @ b + .5) < 1e-6 and abs(a @ f) < 1e-6 and b @ f > 0)
    out["plane"] = [[*map(int, k), int(n)] for k, n in sorted(alive.items())]
    DATA.write_text(json.dumps(out) + "\n")


def model():
    raw, x = json.loads(DATA.read_text()), vc.model()
    old = json.loads(em.OUT.read_text())["states"]["2532"]
    return em.Model("2532 plane", old["rows"], np.array(old["ginv"]),
                    [np.array(c, float) for c in raw["colour"]], np.array(x["weak_root"], float),
                    np.array(x["6Y"], float), {tuple(k): n for *k, n in raw["plane"]})


U1 = {"6Y": np.array(vc.model()["6Y"], float),
      "B-L": np.array([-3, 1, -2, 0, 0, -2, 1, -3, 0, 0, 0, 0, 0, 0]) / 3,
      "W": np.array([9, -3, 6, -3, 3, 6, 3, 3, -6, -6, 0, 0, 0, 0.])}
FAMILY = {"Q": (1, 1), "u": (1, 1), "d": (1, 1), "L": (3, 1), "e": (1, 1)}


def fields(m):
    """The neutral scalars, one of each conjugate pair, as chiral superfields; named sets of vevs.
    ANTI are the three with anomalous charge -24, ODD the one with W = 6."""
    f, t = em.Vacuum(m, {"u": 1}, bulk=True).fields, m.gi @ m.trace
    three = [i for i in f if m.S[i]["k"] == (3, 1)]
    odd = [i for i in three if abs(m.S[i]["q"] @ U1["W"]) > 1e-6]
    anti = [i for i in three if abs(m.S[i]["q"] @ t) > 1e-6]
    twelve = [i for i in three if i not in (*odd, *anti)]
    return {"all": f, "twelve": twelve, "anti": anti, "odd": odd,
            "A": sorted(twelve + anti), "B": em.flat_fields(m, f, 1)}


def pole_mass(m, D, i):
    """m^2 of scalar i from the D-terms, in units of g^2 M_s^2/(48 pi^2)."""
    s = m.S[i]
    return float(s["L"][20:] / em.D @ D @ m.gi @ s["q"])


def cancel(m, D, sel):
    """Vevs (in units of M_s^2/(48 pi^2)) of the fields `sel` of (3, 1) that minimise the D-term
    potential, and what is left of the D-term."""
    xi = (D[0] - D[2]) / 2                                     # r = (1/2, 0, -1/2) for all
    q, low = np.array([m.S[i]["q"] for i in sel]), np.linalg.cholesky(m.gi)
    w, _ = nnls((q @ low).T, -(xi @ low))
    return dict(zip(sel, w, strict=True)), w @ q + xi


def runaway(m, D, sel):
    """Most negative sum of w m^2 over D-flat w >= 0 with sum w = 1."""
    q = np.array([m.S[i]["q"] for i in sel])
    r = linprog([pole_mass(m, D, i) for i in sel], A_eq=np.vstack([q.T, np.ones(len(sel))]),
                b_eq=[0] * 14 + [1], bounds=(0, None), method="highs")
    return r.fun if r.status == 0 else None


def closed(m, sel):
    return {j for i in sel for j in (i, m.bar[i])}


def study(m, sel, any_order=False, seed=0):
    """Ranks of the masses of the extra pairs; Yukawa ranks on the massless combinations with a
    general combination of doublets and with the best single one, at any order; with at most one vev
    if any_order is False (then the masses use at most two)."""
    rng, on, light, out = np.random.default_rng(seed), closed(m, sel), {}, {}

    def matrix(E, a, b):
        M = np.zeros((len(a), len(b)))
        for i, j in E:
            M[a.index(i), b.index(j)] = rng.normal()
        return M
    for k in "QudLe":
        a, b = m.f[k], m.f[k + "b"]
        M = matrix(m.some_order(a, b, on) if any_order else
                   {**m.cubic(a, b, on), **m.quartic(a, b, sorted(on), on)}, a, b)
        u, s, _ = np.linalg.svd(M)
        light[k], out[k] = u[:, (s > 1e-9).sum():], int((s > 1e-9).sum())
    for k, (a, b, h) in m.higgs.items():
        x, y, best, tot = m.f[a], m.f[b], 0, 0
        for z in h:
            E = m.some_order(x, y, on, (z,)) if any_order else {
                **m.cubic(x, y, {z}), **m.quartic(x, y, sorted(on), {z})}
            M = light["Q" if a == "Qd" else a].T @ matrix(E, x, y) @ light[b]
            best, tot = max(best, int(np.linalg.matrix_rank(M, 1e-8))), tot + rng.normal() * M
        out[k] = int(np.linalg.matrix_rank(tot, 1e-8)), best
    return out


def proton(m, sel):
    """Which contacts with the fields of the three families are allowed at some order."""
    return em.proton_some_order(m, closed(m, sel), FAMILY)


def charges(m, k):
    """{(sector, B-L, W, T): number} of the field k."""
    t = m.gi @ m.trace
    return dict(Counter((m.F[i]["k"], *(round(float(m.F[i]["q"] @ x), 3) + 0. for x in (
        U1["B-L"], U1["W"], t))) for i in m.f[k]))


def report():
    raw, m = json.loads(DATA.read_text()), model()
    print(em.content(m))
    n, q = np.array([f["n"] for f in m.F]), np.array([f["q"] for f in m.F])
    print("anomaly test", em.ym.no.anomaly(q, n, m.gi)[1], "Tr q", m.trace.round(6).tolist())
    b, w, y = q @ U1["B-L"], q @ U1["W"], q @ U1["6Y"]
    print("traces with B-L and W:", [round(float(n @ x), 6) + 0. for x in (
        b, w, b**3, w**3, b * b * w, b * w * w, b * b * y, w * w * y, b * y * y, w * y * y,
        b * w * y)])
    print("new scalar labels", raw["new scalars"])
    print("ranks", em.tables(m), "cubic scalar terms", dict(m.trilinears()))
    for k in "QudLe":
        print(" ", k, charges(m, k), "| conjugates", charges(m, k + "b"))
    for name, (D, low) in raw["tadpoles"].items():
        D = np.array(D)
        print(name, "| D_1 + D_2 + D_3 + Tr q:", abs(D.sum(0) + m.trace).max(), "| D_i.6Y, B-L, W,"
              " Tr q:", (D @ np.array([*U1.values(), m.gi @ m.trace]).T).round(3).tolist())
        if name == "plane":
            tab = sum(s["n"] * np.outer(s["L"][20:], s["q"]) for s in m.S)
            tab = tab - 2 * sum(f["n"] * np.outer(f["L"][20:], f["q"]) for f in m.F)
            print("  massless part - table of states:", abs(tab / em.D - low).max())
            plane = D
    sets = fields(m)
    for i, s in enumerate(m.S):
        s["m2"] = pole_mass(m, plane, i)
    print("m^2 from the poles, neutral:", {k: sorted(round(m.S[i]["m2"], 2) for i in sets["all"]
          if m.S[i]["k"] == k) for k in sorted({m.S[i]["k"] for i in sets["all"]})})
    print("  charged, below zero:", Counter((s["k"], s["col"], s["t3"], s["Y"], round(s["m2"], 2))
          for s in m.S if s["m2"] < -1e-6 and s["Y"] > 0))
    for k in ("A", "all"):
        sel = [i for i in sets[k] if m.S[i]["k"] == (3, 1)]
        v, rest = cancel(m, plane, sel)
        print("  vevs of (3, 1)", "with" if k == "all" else "without", "ODD:", {
            i: round(x, 2) for i, x in v.items() if x > 1e-6}, "| left on 6Y, B-L, W, Tr q",
            (rest @ np.array([*U1.values(), m.gi @ m.trace]).T).round(3).tolist())
    print("  D-flat direction with the most negative energy:", runaway(m, plane, sets["all"]))
    for k in ("twelve", "A", "B"):
        s = sets[k]
        rk = np.linalg.matrix_rank([m.S[i]["q"] for i in s], 1e-6)
        print(k, len(s), "fields, rank", rk, "| cancels Tr q:", set(sets["anti"]) <= set(s),
              "\n   one or two vevs", study(m, s), "\n   any order", study(m, s, True),
              "\n   proton", proton(m, s), "\n   coloured scalars", em.coloured(m, closed(m, s)),
              flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--build", metavar="CACHE")
    args = ap.parse_args()
    if args.build:
        build(args.build)
    report()
