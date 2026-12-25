# ruff: noqa: E501
"""Content 28 with the exact couplings and the rule W -> -W in every table (task vacua-recheck, part 2).

Coefficients of W and of all masses and Yukawas, in the field basis of higher-couplings: cubic, quartic and quintic ones exact where they are stored (zeros included), the rest random,
0.5 to 2.5 times g^(n - 3), g = 1.12 (W and masses over g). Monomials are linked in classes by the hidden SU(2), by the half turn (F28 and SYM of a2cubed-28-z4r; the
phases in data/a2cubed_28_z4r.json are those of the diagonal basis, not these), c(m) = e(phases(m) - w) c(image of m), and, up to degree 5, by the colour and weak generators, so that a stored component fixes the others. A class without invariant is zero.
At the end the signs of the hidden doublets are absorbed, so the programs of a2cubed-28-joint and -tuned work unchanged.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE gens F28.pkl SYM.json GEN.json       (outputs of higher_couplings_run.py fields 28 and a2cubed_28_z4r_symmetry.py)
     ... python FILE rules CACHE9.pkl TABLE.pkl GEN.json RULES.pkl
     ... python FILE solve CACHE9.pkl TABLE.pkl RULES.pkl DRAWS OUT.json
     ... python FILE walk CACHE9.pkl TABLE.pkl RULES.pkl OUT.json DRAWS SECONDS
"""

import json
import pickle
import sys
import time
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from math import factorial
from pathlib import Path

import a2cubed_28_challenge_rules as cr
import a2cubed_28_joint as jt
import a2cubed_28_joint_relax as rx
import a2cubed_28_joint_table as tb
import a2cubed_28_joint_walk as wk
import a2cubed_28_tuned as tu
import numpy as np
import vacua_recheck as vr
from scipy.sparse import csr_matrix

G, DATA = 1.12, Path(__file__).resolve().parents[1] / "data"


def gens(f28, sym, out):
    import higher_couplings_run as hr
    from a2cubed_28_z4r_symmetry import setup

    w = hr.Ward(setup(f28), pickle.load(open(f28, "rb"))["vec"])
    g = next(iter(json.loads(Path(sym).read_text()).values()))
    Path(out).write_text(json.dumps({"root generators, [j, i, z]: T phi_j contains z phi_i": [[[j, i, z.real] for (j, i), z in r.items() if abs(z.imag) < 1e-12] for r in w.gen],
                                     "half turn, phi_i -> e(phase) phi_image": g}) + "\n")


def stored():
    """{monomial: d^n W} without powers of g."""
    d, five = json.loads((DATA / "higher_couplings_28.json").read_text()), json.loads((DATA / "higher_couplings_28_five.json").read_text())
    out = {tuple(m): complex(z) for m, z in d["C3"]}
    out |= {tuple(m): 0j if n is None else complex(s * 2.235260532105805 * 2 ** (n / 6)) for m, s, n in d["lambda"]}
    out |= {tuple(m): complex(z) for m, z in five["exact, no twist fields"]}
    out |= {tuple(m): complex(z) for m, z, _ in five["two twist fields"] if z is not None}
    return out


class Rules:
    def __init__(self, gen):
        roots, g = json.loads(Path(gen).read_text()).values()
        self.img, self.ph, self.w = g["image"], [Fr(x) for x in g["phase"]], Fr(g["W"])
        self.known, self.sp = stored(), cr.Spectrum()
        self.gen = []
        for r in roots:
            up, down = defaultdict(list), defaultdict(list)
            for j, i, z in r:
                up[j].append((i, z))
                down[i].append((j, z))
            self.gen.append((up, down))
        neu = set(cr.neutral(self.sp))
        self.hid = [g for g in self.gen if any(j in neu for j in g[0])]
        assert len(self.hid) == 2 and len(self.gen) == 10
        self.ok, self.count = {}, Counter()

    def allowed(self, m, table):
        if m in table:
            return True
        if m not in self.ok:
            self.ok[m] = m in self.known if len(m) <= 4 else self.sp.allowed(m)
        return self.ok[m]

    def closed(self, m, table):
        """(monomials linked with m, equations between their coefficients d^n W)."""
        use = self.gen if len(m) <= 5 else self.hid
        todo, seen, eqs = [m], {m: 0}, {}
        while todo:
            m = todo.pop()
            t = tuple(sorted(self.img[i] for i in m))
            e = np.exp(2j * np.pi * float((sum(self.ph[i] for i in m) - self.w) % 1))
            if t == m:
                if abs(e - 1) > 1e-9:
                    eqs["g", m] = {m: 1}
            else:
                eqs["g", m] = {m: 1, t: -e}
            new = [t]
            for a, (up, down) in enumerate(use):
                for j in set(m):
                    for i, _ in up.get(j, ()):
                        t = list(m)
                        t.remove(j)
                        t = tuple(sorted((*t, i)))
                        if (a, t) in eqs:
                            continue
                        q = defaultdict(complex)
                        for b in set(t):
                            for c, z in down.get(b, ()):
                                s = list(t)
                                s.remove(b)
                                s = tuple(sorted((*s, c)))
                                q[s] += z * t.count(b)
                        eqs[a, t] = q
                        new += q
            for s in new:
                if s not in seen:
                    seen[s] = len(seen)
                    todo.append(s)
        no = [s for s in seen if not self.allowed(s, table)]
        return seen, [*eqs.values(), *({s: 1} for s in no)]

    def solve(self, rows):
        """For the monomials ROWS: fixed part c0 (d^n W), sparse basis B of what is free, class of every column."""
        table, c0 = {m: k for k, m in enumerate(rows)}, np.zeros(len(rows), complex)
        done, r, q, v, cls, n = np.zeros(len(rows), bool), [], [], [], [], 0
        for k0, m0 in enumerate(rows):
            if done[k0]:
                continue
            seen, eqs = self.closed(m0, table)
            a = np.zeros((len(eqs) + 1, len(seen)), complex)
            for k, e in enumerate(eqs):
                for m, z in e.items():
                    a[k, seen[m]] += z
            _, s, vh = np.linalg.svd(a, full_matrices=True)
            b = vh[int((s > 1e-9).sum()):].conj().T                      # columns: invariant vectors
            here = [(table[m], i) for m, i in seen.items() if m in table]
            for k, _ in here:
                done[k] = True
            kn = [(i, self.known[m]) for m, i in seen.items() if m in self.known]
            if not b.shape[1]:
                self.count[len(m0), "no invariant"] += len(here)
                assert all(abs(z) < 3e-2 for _, z in kn), (m0, kn)
                continue
            fix = np.zeros(len(seen), complex)
            if kn:
                p, z = b[[i for i, _ in kn]], np.array([z for _, z in kn])
                y, _, rk, _ = np.linalg.lstsq(p, z, rcond=1e-9)
                self.count["worst mismatch"] = max(self.count["worst mismatch"], float(np.abs(p @ y - z).max()))
                fix, b = b @ y, b @ np.linalg.svd(p)[2][rk:].conj().T
            self.count[len(m0), "exact" if not b.shape[1] else "partly" if kn else "random"] += len(here)
            for k, i in here:
                c0[k] = fix[i] if abs(fix[i]) > 1e-9 else 0
                for j in range(b.shape[1]):
                    if abs(b[i, j]) > 1e-12:
                        r.append(k)
                        q.append(n + j)
                        v.append(b[i, j])
            cls += [k0] * b.shape[1]
            n += b.shape[1]
        return c0, csr_matrix((v, (r, q)), shape=(len(rows), n)), np.array(cls, int)


def mult(m):
    return float(np.prod([factorial(z) for z in Counter(m).values()]))


def rules(cache, table, gen, out):
    R, m, t0 = Rules(gen), tu.Light(cache), time.time()
    ids = list(m.e.ids)
    # signs: phi_j = u_j phi'_j makes every hidden root generator +1 in the orientation of m.pairs
    g = next(r for r in next(iter(json.loads(Path(gen).read_text()).values())) if {(j, i) for i, j in ((ids[a], ids[b]) for a, b in m.pairs)} <= {(j, i) for j, i, _ in r})
    z, u = {(j, i): x for j, i, x in g}, np.ones(m.n)
    for a, b in m.pairs:
        assert abs(abs(z[ids[b], ids[a]]) - 1) < 1e-9
        u[b] = round(z[ids[b], ids[a]])
    x = np.vstack(m.vac.mono).astype(int)
    rows = [tuple(sorted(np.repeat(ids, e).tolist())) for e in x]
    # d^n W is symmetric: the coefficient of the monomial is d^n W / mult; u for every vev
    c0, B, cls = R.solve(rows)
    f = np.array([G ** (len(r) - 3) / mult(r) for r in rows]) * np.prod(u ** x, axis=1)
    print("W", len(rows), dict(R.count), round(time.time() - t0), "s", flush=True)
    d = {"x": x, "W": (c0, B, cls, f), "u": u, "turn": {"image": R.img, "phase": [str(a) for a in R.ph], "W": str(R.w)}}
    J = jt.Joint(table)
    legs, n = tb.legs(m.e, J.d["km"], 6), J.n
    R.count = Counter()
    rows, f, use = [], [], []
    for k, (t, e, p) in enumerate(zip(J.d["ten"], J.d["ent"], J.pos, strict=True)):
        name = J.names[t]
        vev = [int(i) for i in p if i < n]
        if name == "W":
            leg = []
        elif name == "dW":
            leg = [ids[e]]
        else:
            leg = [legs[name][0][a][i] for a, i in enumerate(np.unravel_index(e, J.d["shape"][name]))]
        w = [ids[i] for i in vev]
        r = tuple(sorted([*leg, *w]))
        rows.append(r)
        f.append(G ** (len(r) - 3) / (mult(r) if name == "W" else mult(w)) * float(np.prod(u[vev])) * (mult(r) and 1.0))
        use.append(k)
    one = {r: i for i, r in enumerate(dict.fromkeys(rows))}
    c0, B, cls = R.solve(list(one))
    at = np.array([one[r] for r in rows])
    print("tables", len(rows), "different", len(one), dict(R.count), round(time.time() - t0), "s", flush=True)
    d["J"] = c0[at], B.tocsr()[at], cls, np.array(f)
    zero = (np.abs(c0[at]) < 1e-12) & (np.abs(B).sum(1).A1[at] < 1e-12)
    d["J zero"] = zero
    print("terms that vanish, by table", {J.names[i]: f"{int(zero[J.d['ten'] == i].sum())} of {int((J.d['ten'] == i).sum())}" for i in range(len(J.names))})
    print("W terms that vanish, by degree", {k: f"{int(((np.abs(d['W'][0]) < 1e-12) & (np.abs(d['W'][1]).sum(1).A1 < 1e-12))[x.sum(1) == k].sum())} of {int((x.sum(1) == k).sum())}" for k in range(3, 10)})
    with open(out, "wb") as fh:
        pickle.dump(d, fh)


def drawn(a, rng):
    c0, B, cls, f = a
    n = B.shape[1]
    if not n:
        return c0 * f
    y = B @ (rng.normal(size=n) + 1j * rng.normal(size=n))
    k = B.tocoo()
    top, own = np.zeros(cls.max() + 1), np.full(B.shape[0], -1)
    own[k.row] = cls[k.col]
    ok = own >= 0
    np.maximum.at(top, own[ok], np.abs(y[ok]))
    size = rng.uniform(.5, 2.5, len(top))
    y[ok] *= size[own[ok]] / top[own[ok]]
    return (c0 + y) * f


class Exact(tu.Light):
    """W to degree 9 with the exact couplings and the half turn."""

    def __init__(self, cache, path):
        super().__init__(cache)
        self.rule = pickle.load(open(path, "rb"))
        self.vac = None

    def draw(self, rng):
        c = drawn(self.rule["W"], rng)
        ok = np.abs(c) > 1e-9
        self.x, self.c = self.rule["x"][ok], c[ok]
        self.full, self.seen = self.c.copy(), None
        return self.x, self.c


class Masses(jt.Joint):
    """The tables of a2cubed-28-joint with the same rules; vanishing terms are taken out."""

    def __init__(self, table, path):
        super().__init__(table)
        r = pickle.load(open(path, "rb"))
        k = np.flatnonzero(~r["J zero"])
        self.d |= {x: self.d[x][k] for x in ("ten", "ent", "pos", "size")}
        self.pos, self.m1, self.m2, self.deg, self.dr, self.murow = (a[k] for a in (self.pos, self.m1, self.m2, self.deg, self.dr, self.murow))
        c0, B, cls, f = r["J"]
        self.rule, self.mem = (c0[k], B[k], cls, f[k]), {}
        self.draw(np.random.default_rng(0))

    def draw(self, rng):
        if not hasattr(self, "rule"):
            return super().draw(rng)
        s = rng.bit_generator.state["state"]["state"]                    # the same draws come again and again
        if s not in self.mem:
            if len(self.mem) > 24:
                self.mem.clear()
            self.mem[s] = drawn(self.rule, rng)
        self.c = self.mem[s]


def describe(J, v, seeds=range(100, 106)):
    rows = [r | {"sextet": r["six, W3"][0], "W3": r["six, W3"][1]} for _, r in rx.numbers(J, v, seeds)]
    return vr.summary_pairs(rows, ("d", "e", "L", "sextet", "W3")) | {"p5": vr.med(rows, lambda r: r["need"]), "p6": vr.med(rows, lambda r: r["p5, p6"][1]), "points 3-12": np.array([rx.pts(r) for r in rows]).mean(0).round(1).tolist()}


def line(z):
    return f"massless {z['massless']} ranks {z['ranks']} top {z['top weight']:.2f} mu {z['mu'] * tu.SCALE:.0e} GeV forces {z['forces']:.1f}"


class Work:
    """One draw of W: solve, refine, describe."""

    def __init__(self, cache, table, path):
        self.m, self.J, self.t0 = Exact(cache, path), Masses(table, path), time.time()
        self.D = vr.exact_d(self.m.Q, self.m.xi, self.m.e.ids, self.m.e.m.q)
        jt.so.invariants = jt.blocks_of_invariants

    def draw(self, s):
        m = self.m
        m.draw(np.random.default_rng(int(s)))
        self.z = {}
        for k in (6, 7, 8, 9):
            ok = m.x.sum(1) <= k
            self.z[k] = vr.Zero(m.x[ok], m.c[ok], *self.D, vr.ops28(m), twin=self.twin(m.x[ok]))
        return max(z.left for z in self.z.values())

    def twin(self, x):
        """Image of every monomial under the half turn and the phase, 1, i, -1 or -i, in the signs of `rules`."""
        ids, u, t = list(self.m.e.ids), self.m.rule["u"].astype(int), self.m.rule["turn"]
        img, ph = [ids.index(t["image"][i]) for i in ids], [Fr(t["phase"][i]) for i in ids]
        at, one = {e.tobytes(): k for k, e in enumerate(x)}, {Fr(0): 1, Fr(1, 4): 1j, Fr(1, 2): -1, Fr(3, 4): -1j}
        y = np.zeros_like(x)
        np.add.at(y.T, img, x.T)
        e = [one[(sum((int(e[i]) * ph[i] for i in np.flatnonzero(e)), Fr(0)) - Fr(t["W"])) % 1] * int(np.prod(u**e)) * int(np.prod(u**z)) for e, z in zip(x, y, strict=True)]
        return np.array([at[z.tobytes()] for z in y]), np.array(e, dtype=np.clongdouble)

    def set_point(self, on, y, top, k, rng, tries=2):
        """F = D = 0 on a set of vevs for the equations it can solve."""
        m, small = self.m, jt.Vacuum(self.m.e, on, 3)
        small.top = min(top, k - 1)
        off = np.setdiff1d(np.arange(m.n), on)
        ok = (m.x[:, off].sum(1) <= 1) & (m.x.sum(1) <= k)
        v = small.near(rng, np.sqrt(y), (m.x[ok], m.c[ok]), tries)
        return v + 1e-7 * (rng.normal(size=m.n) + 1j * rng.normal(size=m.n))

    def restricted(self, x, k, nfev=200):
        """Least squares and Newton in double precision in the fields that are on; (v, V)."""
        m, on = self.m, np.flatnonzero(x)
        ix = np.r_[on, on + m.n]
        x = m.solve(x, k, on, nfev)[0]
        z = wk.real(x)
        r, j = m.residual(z, k)
        for _ in range(30):
            if (V := r @ r) < 1e-33:
                break
            d = np.zeros(2 * m.n)
            d[ix] = np.linalg.lstsq(j[:, ix], r, rcond=1e-9)[0]
            y = z - d * min(1, 0.1 / np.abs(d).max())
            q, i = m.residual(y, k)
            if q @ q > V:
                break
            z, r, j = y, q, i
        return z[:m.n] + 1j * z[m.n:], float(r @ r)

    def descend(self, x, k, least=14, show=False):
        """A zero near x or below it: solve, try to refine, switch off the field that spoils the worst equation, solve again. (record, vevs) or (None, None)."""
        Z = self.z[k]
        Z.stay, x = 0.3, np.where(np.abs(x) > 1e-9, x, 0)
        n0 = np.count_nonzero(x)
        while np.count_nonzero(x) >= least:
            x, V = self.restricted(x, k)
            if V > 1e-24 or np.abs(x).max() > 0.9:
                return None, None
            r = float(np.abs(Z.system(x, k)[0]).max())
            if show:
                print("     ", np.count_nonzero(x), f"V {V:.0e} rel {r:.0e}", flush=True)
            if r < 1e-2:
                y, e = Z.zero(x, k)
                if e < 1e-15 and (V := Z.value(y, k)) < 1e-50 and np.abs(y).max() < 0.9:
                    y = y.astype(complex)
                    return {"degree": k, "V refined": V, "relative residual": e, "fields at the start": n0, "fields on": np.count_nonzero(y), "generators, unbroken": Z.left_over(y), "largest vev": float(np.abs(y).max()),
                            "rank": int(np.linalg.matrix_rank(self.m.Q[y != 0], 1e-6)), "numbers": describe(self.J, y), "v": [[float(a.real), float(a.imag)] for a in y]}, y
            j = Z.worst(x, k)
            if j is None:
                return None, None
            x = x.copy()
            x[j] = 0
        return None, None


def tell(rec):
    return f"degree {rec['degree']} V {rec['V refined']:.0e} on {rec['fields at the start']} -> {rec['fields on']} |v| {rec['largest vev']:.2f} rank {rec['rank']} unbroken {rec['generators, unbroken'][1]} | " + line(rec["numbers"])


if __name__ == "__main__":
    {"gens": gens, "rules": rules}[sys.argv[1]](*sys.argv[2:])
