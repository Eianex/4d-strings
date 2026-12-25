# ruff: noqa: E501
"""Content 28 with the exact couplings and the rule W -> -W in every table (task vacua-recheck, part 2).

Coefficients of W and of all masses and Yukawas, in the field basis of higher-couplings: cubic, quartic and quintic ones exact where they are stored (zeros included), the rest random,
0.5 to 2.5 times g^(n - 3), g = 1.12 (W and masses over g). Monomials are linked in classes by the hidden SU(2), by the half turn (F28 and SYM of a2cubed-28-z4r; the
phases in data/a2cubed_28_z4r.json are those of the diagonal basis, not these), c(m) = e(phases(m) - w) c(image of m), and, up to degree 5, by the colour and weak generators, so that a stored component fixes the others. A class without invariant is zero.
At the end the signs of the hidden doublets are absorbed, so the programs of a2cubed-28-joint and -tuned work unchanged.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE gens F28.pkl SYM.json GEN.json       (outputs of higher_couplings_run.py fields 28 and a2cubed_28_z4r_symmetry.py)
     ... python FILE rules CACHE9.pkl TABLE.pkl GEN.json RULES.pkl
     ... python FILE run CACHE9.pkl TABLE.pkl RULES.pkl PART1.json DRAWS SECONDS OUT.json [STARTS] [CLIMBS]
     ... python FILE sets CACHE9.pkl TABLE.pkl RULES.pkl DRAWS SECONDS OUT.json PART1.json [PULL] [DEGREE]
     ... python FILE summary TABLE.pkl RULES.pkl PART1.json OUT.json P2.json SETS.json PULL.json       (PART1: output `28` of vacua_recheck.py)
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


    pull = None

    def residual(self, z, k):
        """With `pull` = (terms, coefficients, target, weight) one more equation: the mass of the sextet, for one draw of its coefficients, equals the target."""
        r, j = super().residual(z, k)
        if self.pull is None:
            return r, j
        pos, c, goal, w = self.pull
        v = np.append(z[: self.n] + 1j * z[self.n:], 1)
        f = v[pos]
        g = np.zeros(self.n + 1, complex)
        for a in range(pos.shape[1]):
            np.add.at(g, pos[:, a], c * np.delete(f, a, 1).prod(1))
        g, e = w * g[:-1], w * (c @ f.prod(1) - goal)
        return np.r_[r, e.real, e.imag], np.vstack([j, np.r_[g.real, -g.imag], np.r_[g.imag, g.real]])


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


def score(z):
    """Penalty of a refined vacuum: massless pairs, lost Yukawa ranks, H_u of the top, forces, mu."""
    return 3 * z["massless pairs"] + 3 * (9 - sum(z["ranks"])) + 8 * (1 - z["top weight"]) + z["forces"] / 2 + max(0, np.log10(z["mu"] * tu.SCALE + 1e-30) - 12) / 2


class Smooth:
    """Cost of the walk: the penalties of a2cubed_28_joint.judge, those of the walk of a2cubed-28-joint, a smooth price for every pair, sextet and weak triplet included, and Yukawa
    below 1e-9, and 3 for a vacuum with an F equation that is not solved relative to its own terms."""

    def __init__(self, w, k):
        self.w, self.k = w, k

    def __call__(self, J, v, seeds):
        num = rx.numbers(J, v, seeds)
        c = 15 * max(0, np.abs(v).max() - 0.45)
        r = np.abs(self.w.z[self.k].system(np.where(np.abs(v) > 1e-9, v, 0), self.k)[0])
        c += 3 * (float(r.max()) > 1e-3)
        for p, z in num:
            small = np.r_[z["d"], z["e"], z["L"], z["six, W3"], z["yu"], z["yd"], z["ye"]]
            c += (sum(p.values()) + 0.25 * np.minimum(np.maximum(0, -9 - np.log10(small + 1e-30)), 10).sum() + 4 * max(0, 0.9 - z["top weight"]) + 0.5 * max(0, np.log10(z["mu"] + 1e-30) + 6)) / len(num)
        return float(c), num


def starts(w, s, near, old):
    """(name, vevs) of the starts of one draw: the sets V24, S20 and S30 with new phases, and refined vacua of part 1."""
    rng = np.random.default_rng(1000 + s)
    for t in range(near):
        name = ("V24", "V24", "S20", "S30")[t % 4]
        on, y, top = tu.first_set(w.J, name) if name != "S20" else (rx.OLD[name][0], np.full(len(rx.OLD[name][0]), 0.012), 7)
        yield f"{name} {t}", w.set_point(on, y * np.exp(0.7 * (t > 1) * rng.normal(size=len(on))), top, 7, rng)
    for name, r in old.items():
        if name.startswith(("joint: V24, seed 1,", "Contenido 28 | joint: V24, seed 1,")) or ("degree 7" in name and "V24" in name):
            yield name, np.array([complex(*z) for z in r["v"]]) + 1e-7 * (rng.normal(size=w.m.n) + 1j * rng.normal(size=w.m.n))


def climb(w, x, k0, show=""):
    """From a start to refined vacua of degree k0, ..., 9, the lower coefficients fixed. [records]"""
    out = []
    for k in range(k0, 10):
        a = x
        if k > k0:
            y, s, _ = tu.branch(w.m, x, k)
            x = y if s > 1 - 1e-9 else x
        x, V = tu.solve(w.m, x, k, 400)
        if V > 1e-24:
            break
        rec, x = w.descend(x, k)
        if rec is None:
            break
        out.append(rec | {"moved from the degree below": float(np.abs(np.abs(x) - np.abs(a)).max()) if k > k0 else None, "score": score(rec["numbers"])})
        if show:
            print("   ", show, tell(rec), "moved", out[-1]["moved from the degree below"], "score", round(out[-1]["score"], 1), round(time.time() - w.t0), "s", flush=True)
    return out


def run(cache, table, path, old, draws, seconds, out, near=12, most=4):
    """Per draw: starts at degree 7, the best MOST up to degree 9, a walk of SECONDS at degree 9 from the best one, refined, and followed back to degree 8."""
    w, old = Work(cache, table, path), json.loads(Path(old).read_text())
    wk.GOOD, wk.project.__defaults__ = 1e-28, (20, 1e-8, 1e-32)
    for s in map(int, draws.split(",")):
        w.draw(s)
        rows = []
        for name, x in starts(w, s, int(near), old):
            x, V = tu.solve(w.m, x, 7, 400)
            rec, y = w.descend(x, 7) if V < 1e-24 else (None, None)
            print(s, name, f"V {V:.0e}", tell(rec) if rec else "no zero", round(time.time() - w.t0), "s", flush=True)
            if rec:
                rows.append((score(rec["numbers"]), name, rec, y))
        rows.sort(key=lambda r: r[0])
        res = {"starts": [[n, round(c, 1), r["fields on"], r["numbers"]] for c, n, r, _ in rows], "climbs": {}, "walk": None}
        for _, n, _, y in rows[: int(most)]:
            res["climbs"][n] = climb(w, y, 7, f"{s} {n}")
        top = [(c[-1]["score"], n) for n, c in res["climbs"].items() if c and c[-1]["degree"] == 9]
        save(out, s, res)
        if not top:
            continue
        v = np.array([complex(*z) for z in res["climbs"][min(top)[1]][-1]["v"]])
        wk.cost, chain = Smooth(w, 9), []
        for part in range(3):
            v = wk.walk(w.J, w.m, v, 9, float(seconds) / 3, np.random.default_rng(s + 100 * part), range(2))[1]
            rec, y = w.descend(tu.solve(w.m, v, 9, 400)[0], 9)
            print(s, "walk, part", part, tell(rec) if rec else "no zero", round(time.time() - w.t0), "s", flush=True)
            if rec:
                chain.append(rec | {"score": score(rec["numbers"])})
                v = y
        res["walk"] = {"from": min(top)[1], "parts": chain}
        if chain:
            best = min(chain, key=lambda r: r["score"])
            v = np.array([complex(*z) for z in best["v"]])
            for k in (8, 7):                                             # the same coefficients without the last degree
                rec, y = w.descend(tu.solve(w.m, v, k, 400)[0], k)
                res["walk"][f"back to degree {k}"] = rec and rec | {"moved": float(np.abs(np.abs(y) - np.abs(v)).max())}
                print(s, "back", tell(rec) if rec else "no zero", flush=True)
        save(out, s, res)


def sets(cache, table, path, draws, seconds, out, old, pull=0, k0=7, most=5):
    """Random sets of vevs with 106 = 107 = 0 (their cubic term with H_u 121 and H_d 76, 78 is the mass of the top's H_u). One start in three is a stored vacuum
    of OLD (part 1) without 106 and 107; one has few other fields off; one is a random set, solved if with random vevs every extra pair has a mass, the Yukawas have rank 3 and the light H_u is at
    least 0.3 the one of the top. The best zeros of degree K0 are followed to degree 9.
    PULL > 0: F = D = 0 is first solved together with a sextet mass of this size (string units)."""
    w, pull = Work(cache, table, path), float(pull)
    old = [np.array([complex(*z) for z in r["v"]]) for r in json.loads(Path(old).read_text()).values() if "v" in r]
    six = np.flatnonzero(w.J.d["ten"] == w.J.names.index("six"))
    ids = list(w.m.e.ids)
    no = [ids.index(i) for i in (106, 107)]
    for s in map(int, draws.split(",")):
        w.draw(s)
        rng, rows, t1, n, tried, hits = np.random.default_rng(7000 + s), [], time.time(), 0, 0, 0
        while time.time() - t1 < float(seconds):
            on = rng.random(w.m.n) > rng.uniform(0, 0.5 if tried % 3 == 2 else 0.15)
            on[no] = False
            x = np.where(on, rng.uniform(0.03, 0.25, w.m.n) * np.exp(2j * np.pi * rng.random(w.m.n)), 0)
            if tried % 3 == 0:
                x = old[rng.integers(len(old))] + 1e-3 * (rng.normal(size=w.m.n) + 1j * rng.normal(size=w.m.n))
                x[no], on = 0, np.ones(w.m.n, bool)
            n += 1
            if np.linalg.matrix_rank(w.m.Q[on], 1e-6) < w.m.Q.shape[1]:
                continue
            z = describe(w.J, x, range(100, 101))
            if z["massless pairs"] or sum(z["ranks"]) < 9 or (tried % 3 == 2 and z["top weight"] < 0.3):
                continue
            tried += 1
            if pull:
                w.J.draw(np.random.default_rng(100))
                w.m.pull = w.J.pos[six], w.J.c[six], pull, 0.01 / pull
            try:
                x, V = w.restricted(x, int(k0), 400)
            except np.linalg.LinAlgError:                                # the least squares ran away
                V = np.inf
            w.m.pull = None
            rec, y = w.descend(x, int(k0)) if V < 1e-24 else (None, None)
            hits += V < 1e-24
            if rec:
                rows.append((score(rec["numbers"]), len(rows), rec, y))
                if rows[-1][0] <= min(r[0] for r in rows):
                    print(s, n, tried, len(rows), tell(rec), "score", round(rows[-1][0], 1), round(time.time() - w.t0), "s", flush=True)
        rows.sort(key=lambda r: r[0])
        z = [r[2]["numbers"] for r in rows]
        res = {"sets drawn": n, "solved for": tried, "V < 1e-24": int(hits), "zeros": len(rows), "with the sextet massive": sum("sextet" not in q["massless"] for q in z), "with the H_u of the top": sum(q["top weight"] > 0.9 for q in z),
               "with all d, e, L massive": sum(not {"d", "e", "L"} & set(q["massless"]) for q in z), "with rank 3": sum(sum(q["ranks"]) == 9 for q in z), "best": [r[2] | {"score": r[0]} for r in rows[:20]], "climbs": []}
        print(s, {a: b for a, b in res.items() if a not in ("best", "climbs")}, flush=True)
        for i, r in enumerate(rows[: int(most)]):
            res["climbs"].append(climb(w, r[3], int(k0), f"{s} best {i}"))
        save(out, s, res)


def summary(table, path, part1, out, *files):
    """Counts per draw and degree, and the numbers of points 2 to 12 (12 draws of masses) for the best refined vacua and for the stored best one with the old tables."""
    rows, res = [], {"counts": {}, "vacua": {}}
    for f in files:
        for s, d in json.loads(Path(f).read_text()).items():
            kind = Path(f).stem
            lists = list(d["climbs"].values()) if isinstance(d["climbs"], dict) else d["climbs"]
            w = d.get("walk") or {}
            rows += [(s, kind, r) for r in [*d.get("best", []), *(r for c in lists for r in c), *w.get("parts", []), *(w[f"back to degree {k}"] for k in (7, 8) if w.get(f"back to degree {k}"))]]
            if kind == "p2":
                res["counts"][s + ", starts at degree 7"] = [len(d["starts"]), *(sum(g(r[3]) for r in d["starts"]) for g in GOALS.values())]
            else:
                res["counts"][f"{s}, {kind}"] = {k: v for k, v in d.items() if k not in ("best", "climbs")}
    rows = list({(s, r["degree"], round(float(np.abs(np.array(r["v"])).sum()), 7)): (s, k, r) for s, k, r in reversed(rows)}.values())[::-1]   # the first step of a climb repeats its start
    print("goals:", list(GOALS))
    for s in sorted({r[0] for r in rows}):
        for k in (7, 8, 9):
            z = [r for a, _, r in rows if a == s and r["degree"] == k]
            res["counts"][f"{s}, all refined of degree {k}"] = c = [len(z), *(sum(g(r["numbers"]) for r in z) for g in GOALS.values())]
            print(s, "degree", k, c)
    J, seeds = Masses(table, path), range(100, 112)
    small = [r for r in rows if r[2]["largest vev"] <= 0.6]
    pick = {f"best of degree {k}": min((r for r in small if r[2]["degree"] == k), key=lambda r: score(r[2]["numbers"])) for k in (7, 8, 9)}
    pick |= {f"best of degree {k} with the H_u of the top": min((r for r in small if r[2]["degree"] == k and r[2]["numbers"]["top weight"] >= 0.9), key=lambda r: score(r[2]["numbers"]), default=None) for k in (7, 8, 9)}
    for name, r in pick.items():
        if r:
            v = np.array([complex(*a) for a in r[2]["v"]])
            res["vacua"][name] = {"draw": r[0], "found by": r[1], **{a: b for a, b in r[2].items() if a != "numbers"}, "numbers": describe(J, v, seeds), "extra": more(J, v, seeds)}
    old = jt.Joint(table)
    for name in ("joint: V24, seed 1, degree 8 (best)", "tuned: V24 13, degree 9"):
        q = json.loads(Path(part1).read_text())[name]
        v = np.array([complex(*a) for a in q["v"]])
        res["vacua"][name] = {"numbers": describe(old, v, seeds), "extra": more(old, v, seeds)}
    for n, r in res["vacua"].items():
        print(n, r.get("draw"), r.get("found by"), "moved", r.get("moved from the degree below"), "on", r.get("fields on"), line(r["numbers"]), {a: r["numbers"][a] for a in ("p5", "p6", "points 3-12")}, r["extra"])
    Path(out).write_text(json.dumps(res, separators=(",", ":"), default=float) + "\n")


GOALS = {"d, e, L massive": lambda z: not {"d", "e", "L"} & set(z["massless"]), "sextet massive": lambda z: "sextet" not in z["massless"], "rank 3": lambda z: sum(z["ranks"]) == 9,
         "H_u of the top": lambda z: z["top weight"] >= 0.9, "forces <= 5": lambda z: z["forces"] <= 5,
         "all but the forces": lambda z: not set(z["massless"]) - {"W3"} and sum(z["ranks"]) == 9 and z["top weight"] >= 0.9}


def more(J, v, seeds):
    z = [r for _, r in rx.numbers(J, v, seeds)]
    f = lambda g: float(f"{np.median([g(r) for r in z]):.2g}")  # noqa: E731
    return {"up": [f(lambda r, i=i: r["yu"][i]) for i in range(3)], "down": [f(lambda r, i=i: r["yd"][i]) for i in range(3)], "lepton": [f(lambda r, i=i: r["ye"][i]) for i in range(3)],
            "dim 6 passes": float(np.mean([r["p5, p6"][1] <= 0 for r in z])), "sextet, W3": [f(lambda r, i=i: r["six, W3"][i]) for i in range(2)], "forces at m_S": f(lambda r: r["forces at"])}


def save(out, s, res):
    p = Path(out)
    d = json.loads(p.read_text()) if p.exists() else {}
    d[f"draw {s}"] = res
    p.write_text(json.dumps(d, separators=(",", ":"), default=float) + "\n")


if __name__ == "__main__":
    {"gens": gens, "rules": rules, "run": run, "sets": sets, "summary": summary}[sys.argv[1]](*sys.argv[2:])
