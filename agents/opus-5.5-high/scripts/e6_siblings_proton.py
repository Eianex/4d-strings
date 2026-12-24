"""Proton stability without matter parity in the supersymmetric siblings of S5c: what is needed and
which discrete symmetries can give it.

`limits`      largest product |lambda' lambda''| allowed by the proton lifetime for a superpartner
              mass m_S, and the number of vevs that it needs.
`Flat`        exact test for many sets of vevs: D = 0 with every field on and only hypercharge left.
              It fails iff some U(1) direction lam has lam.q >= 0 on the set and lam.Tr q >= 0; each
              certificate found is reused on the remaining sets.
`Characters`  every symmetry of order p^k (R symmetries included) of the selection rules, up to a
              hypercharge rotation, whose neutral fields pass `Flat`. The group is Z3 x Z^10 (Z6 x
              Z^10 in a few), so the list of order p is finite; the order p^(k + 1) are lifts.
`matter`      masses and Yukawas that a character allows, and whether u d d (B) or Q L d, L L e, L H
              (L) are allowed among the light fields.
`forced`      the U(1) that no D-flat vacuum breaks in 14 of the 23 contents without twins.
`three27`     for those: which characters leave no proton decay among three families of the 27.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts:agents/opus-5.5-high/exotics python FILE limits
     ... FILE symmetries|forced DIR OUT.json     (DIR has orb5.pkl; 15 min and 3 min)
"""

import json
import sys
from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement, permutations, product
from pathlib import Path

import e6_s5_vacua as sv
import e6_siblings_screen as scr
import e6_siblings_top as top
import numpy as np
import sympy as sp
from scipy.optimize import linprog
from sympy.matrices.normalforms import smith_normal_decomp

YEAR, HBAR = 3.15576e7, 6.582119569e-25                                     # s, GeV s
MP, MPI, MK = 0.938272, 0.134977, 0.493677                                  # GeV
# (channel, limit in years, meson mass, lattice form factor W0 in GeV^2)
MODES = (("p -> e+ pi0", 2.4e34, MPI, 0.131), ("p -> nu K+", 5.9e33, MK, 0.139))
M_STRING = 5e17                                                             # GeV
PAIR = (("D", "d"), ("Qb", "Q"), ("ub", "u"), ("eb", "e"), ("Xb", "X"))


# ------------------------------------------------------------------ step 1

def coefficient(tau, mm, w0):
    """Largest coefficient (GeV^-2) of a four-fermion operator:
    1 / tau = m_p / (32 pi) (1 - m^2 / m_p^2)^2 |C W0|^2."""
    width = HBAR / (tau * YEAR)
    return np.sqrt(width * 32 * np.pi / MP) / (1 - (mm / MP) ** 2) / w0


def bounds(m_s, running=2.5, alpha=1 / 30, m_string=M_STRING):
    """(largest lambda' lambda'', largest coefficient of Q Q Q L in units of 1 / m_string) that the
    proton lifetime allows for a superpartner mass m_s in GeV. Reusable for any model."""
    c = min(coefficient(*m[1:]) for m in MODES) / running
    return c * m_s**2, c * m_s * m_string * 4 * np.pi / alpha


def orders(bound, v):
    """Number of vevs of size v that a coefficient below ``bound`` needs."""
    return max(0, int(np.ceil(np.log(bound) / np.log(v))))


def limits(vevs=(.1, .2, .3)):
    """[(m_S, bound on lambda' lambda'', its orders, bound on Q Q Q L, its orders)]."""
    return [[10.0**k, *(y for b in bounds(10.0**k) for y in (b, *(orders(b, v) for v in vevs)))]
            for k in range(3, 13)]


# ------------------------------------------------------------------ step 2: D-flat kernels

class Flat:
    def __init__(self, q, trace):
        """q: 6 x charges of the neutral fields, rows; trace: 6 Tr q."""
        c = list(sp.Matrix(np.asarray(q).astype(int).tolist()).rref()[1])
        self.q, self.t, self.r = np.asarray(q, float)[:, c], np.array(trace, float)[c], len(c)
        self.g = np.einsum("ia,ib->iab", self.q / 6, self.q / 6).reshape(len(self.q), -1)
        self.neg = np.zeros((0, len(self.q)), np.float32)

    def certificate(self, ker):
        """lam against the set ``ker``, or None if it is D-flat with full rank."""
        q = self.q[ker]
        z = linprog(-(q.sum(0) + self.t), A_ub=-np.r_[q, self.t[None]], b_ub=np.zeros(len(q) + 1),
                    bounds=[(-1, 1)] * self.r, method="highs")
        return z.x if -z.fun > 1e-6 else None

    def __call__(self, v):
        """Rows of v = sets of fields (bool). Which ones pass."""
        u, inv = np.unique(np.packbits(v, axis=1), axis=0, return_inverse=True)
        w = np.unpackbits(u, axis=1, count=v.shape[1]).astype(np.float32)
        ok, live = np.zeros(len(w), bool), np.flatnonzero(w.sum(1) >= self.r)
        for n in self.neg:
            live = live[w[live] @ n > 0]
        gram = (w[live] @ self.g.astype(np.float32)).reshape(-1, self.r, self.r).astype(float)
        live = live[np.linalg.eigvalsh(gram)[:, 0] > 1e-6]
        while len(live):
            ker = np.flatnonzero(w[live[0]] > .5)
            lam = self.certificate(ker)
            if lam is None:
                ok[live[0]], live = True, live[1:]
                continue
            n = (self.q @ lam < -1e-7).astype(np.float32)
            assert not n[ker].any()
            self.neg = np.r_[self.neg, n[None]]
            live = live[w[live] @ n > 0]
        return ok[inv.ravel()]


# ------------------------------------------------------------------ step 2: what is allowed

def lefts(a, b, w, n):
    """Light classes after the masses a b (sum w): what is left of a, unpaired partners of b."""
    ca, cb = Counter(a), Counter((w - x) % n for x in b)
    return sorted((ca - cb).elements()), sorted((cb - ca).elements())


def fits(a, b, s, w, n):
    return any(all((a[i] + b[j] + s - w) % n == 0 for i, j in enumerate(q))
               for q in permutations(range(3)))


def matter(v, w, n):
    """v = {role: classes mod n}, w = class of W. (first test failed, or "ok"; rows by H_u, H_d).

    Needed: every exotic pair heavy, at most one light Higgs pair, a top, a bottom with the same Q
    and a tau. strict: the three Yukawa matrices can have rank 3."""
    for x, y in PAIR:
        if lefts(v.get(y, []), v.get(x, []), w, n)[1]:
            return "pair " + x, []
    q, u, e = (lefts(v[a], v.get(a + "b", []), w, n)[0] for a in "Que")
    d = lefts(v["d"], v.get("D", []), w, n)[0]
    lep, extra = lefts(v["L"], v["H"], w, n)
    if len(extra) > 1:
        return "more Higgs pairs", []
    cands = ([((w - extra[0]) % n, lep, False)] if extra else
             [(h, sorted([*lep, (w - h) % n]), True) for h in sorted(set(v["H"]))])

    def on(*s):
        return any((sum(x) - w) % n == 0 for x in s)
    out, stage = [], 0
    for hu, ls, mu in cands:
        if not on(*product(q, u, [hu])):
            continue
        stage = max(stage, 1)
        for hd in sorted(set(ls)):
            if not any(on(*product([a], u, [hu])) and on(*product([a], d, [hd])) for a in q):
                continue
            stage, m = max(stage, 2), list(ls)
            m.remove(hd)
            if not on(*product(m, e, [hd])):
                continue
            stage = 3
            out.append({
                "strict": all((fits(q, u, hu, w, n), fits(q, d, hd, w, n), fits(m, e, hd, w, n))),
                "B": on(*((a, *x) for a in u for x in combinations(d, 2))),
                "L": on(*product(q, m, d), *((*x, a) for x in combinations(m, 2) for a in e),
                        *((a, hu) for a in m)),
                "mu": mu, "H_u, H_d": (hu, hd),
                "Q Q Q L": on(*((*x, a) for x in combinations_with_replacement(q, 3) for a in m)),
                "u u d e": on(*((*x, b, a) for x in combinations(u, 2) for b in d for a in e))})
    return ("no top", "no bottom with the same Q", "no tau", "ok")[stage], out


def stable(rows):
    return any(not (z["B"] and z["L"]) for z in rows)


class Characters:
    def __init__(self, model):
        self.m, self.k, self.c = model, model.k, dict(model.c)
        self.mods, self.flat = list(model.g.mod), Flat(model.q, model.p.T)
        self.w = np.array(model.g.cls(model.g.w), dtype=np.int64)

    def test(self, x, n):
        return matter({k: [int(t) for t in c @ x % n] for k, c in self.c.items()},
                      int(self.w @ x) % n, n)

    def lifts(self, p, levels):
        """{level: (outcomes, [(x, neutral fields kept, class of W, rows)])}. Only the parents that
        allow the masses are lifted: a character allows less than its multiples."""
        free = [i for i, m in enumerate(self.mods) if not m]
        tors = [i for i, m in enumerate(self.mods) if m]
        y = np.array(list(product(range(p), repeat=len(free))), dtype=np.int64)
        parents, out = [np.zeros(len(self.mods), dtype=np.int64)], {}
        for level in range(1, levels + 1):
            n, new, got, cnt = p**level, [], [], Counter()
            ts = [[t for t in range(n) if t * self.mods[i] % n == 0] for i in tors]
            for f, t in product(parents, product(*ts)):
                x = np.zeros((len(y), len(self.mods)), dtype=np.int64)
                x[:, free], x[:, tors] = f[free] + y * (n // p), t
                v = (x @ self.k.T) % n == 0
                ok = np.flatnonzero(v.sum(1) >= self.m.need)
                for i in ok[self.flat(v[ok])] if len(ok) else ():
                    stage, rows = self.test(x[i], n)
                    exact = np.gcd.reduce([*x[i].tolist(), n]) % p != 0
                    cnt[stage] += int(exact)
                    if stage == "ok":
                        new += [] if any(t) else [x[i]]
                        if exact:
                            got.append((x[i], np.flatnonzero(v[i]), int(self.w @ x[i]) % n, rows))
            out[level], parents = (dict(cnt), got), new
            if not got:
                break
        return out

    def mixed(self, twos, threes):
        """Characters of order 6 and 12: (number that pass Flat, those with a stable proton)."""
        n, tot, hit = len(self.m.n), 0, []
        rows = np.array([np.isin(range(n), g[1]) for _, g in threes]).reshape(-1, n)
        for k, a in twos:
            v = np.isin(range(n), a[1]) & rows
            idx = np.flatnonzero(v.sum(1) >= self.m.need)
            for b in idx[self.flat(v[idx])] if len(idx) else ():
                tot += 1
                stage, z = self.test((3 * a[0] + k * threes[b][1][0]) % (3 * k), 3 * k)
                if stage == "ok" and stable(z):
                    hit.append((3 * k, v[b], z))
        return tot, hit


def symmetries(model):
    """Summary of all the characters of order 2, 4, 8, 3, 6, 12 of one content."""
    s = Characters(model)
    if not s.flat(np.ones((1, len(model.n)), bool))[0]:
        return None
    two, three = s.lifts(2, 3), s.lifts(3, 1)
    out = {str(p**k): c for p, z in ((2, two), (3, three)) for k, (c, _) in z.items()}
    good = Counter()
    for p, z in ((2, two), (3, three)):
        for k, (_, got) in z.items():
            for _, on, w, rows in got:
                if stable(rows):
                    good[json.dumps({"order": p**k, "R": w != 0, "neutral fields": len(on)} | {
                        a: sorted({r[a] for r in rows if not (r["B"] and r["L"])})
                        for a in ("strict", "B", "L", "Q Q Q L", "u u d e")})] += 1
    tot, hit = s.mixed([(2**k, g) for k in (1, 2) for g in two.get(k, ({}, []))[1]],
                       [(3, g) for g in three[1][1]])
    return {"D-flat characters by order and first test failed": out, "order 6 and 12, D-flat": tot,
            "order 6 and 12, stable proton": len(hit),
            "stable proton": [json.loads(k) | {"number": n} for k, n in good.items()]}


# ------------------------------------------------------------------ the forced U(1)

def forced(model):
    """(neutral fields that can be on, U(1) charge vector with Q = 0 and +1 on the others), or None
    if D = 0 leaves only hypercharge."""
    on = sv.d_flat(model.q, model.p.T)
    if np.linalg.matrix_rank(model.q[on]) == model.need:
        return None
    st = model.p.st
    rows = [*model.q[on].astype(int).tolist(), list(model.m["Q"][0].q)]
    rows += [[int(round(6 * t)) for t in r] for r in (*st.roots[0][:2], model.p.rule[3])]
    null = sp.Matrix(rows).nullspace()
    assert len(null) == 1
    lam = np.array([float(t) for t in null[0]])
    return on, lam / next(t for x in model.n if abs(t := np.dot(x.q, lam)) > 1e-9)


OPS = (("Q", "u", "H"), ("Q", "d", "L"), ("L", "e", "L"), ("u", "d", "d"), ("Q", "Q", "D"),
       ("u", "e", "D"), ("D", "d", "N"), ("H", "L", "N"))


def three27(cl, w, n):
    """cl = {role: [(class, charge under the forced U(1))]}. The allowed cubic terms of the light
    fields; the proton is stable iff no four-fermion operator is a combination of them, as charge
    vectors. The breaking of the forced U(1) is not used, so this is the best case."""
    light = {}
    for x, y in (*PAIR[1:], ("D", "d"), ("H", "L")):
        chiral = {"D": 0, "H": -2}.get(x)
        a = Counter(cl.get(y, []))
        b = Counter(((w - c) % n, -s) for c, s in cl.get(x, []) if s != chiral or chiral is None)
        if b - a:
            return "pair " + x, None
        light[y] = sorted((a - b).elements())
        if chiral is not None:
            light[x] = sorted(c for c in cl[x] if c[1] == chiral)
    light["N"] = sorted(c for c in cl["N"] if c[1])
    f = [(k, c) for k in "QudLeHDN" for c in light[k]]
    ix, rows, terms = defaultdict(list), [], defaultdict(list)
    for i, (k, _) in enumerate(f):
        ix[k].append(i)
    for o in OPS:
        for t in product(*(ix[k] for k in o)):
            if sum(f[i][1][1] for i in t) == 0 and (sum(f[i][1][0] for i in t) - w) % n == 0 and (
                    len(set(t)) == 3 or o[0] == "Q" == o[1]):
                rows.append(np.bincount(t, minlength=len(f)))
                terms[o].append(t)
    rng, rank = np.random.default_rng(1), {}
    for o in (*OPS[:3], *OPS[6:]):
        z = np.zeros((len(f), len(f)))
        for t in terms[o]:
            z[t[0], t[1]] = rng.normal()
        rank[" ".join(o)] = int(np.linalg.matrix_rank(z))
    if rank["D d N"] < 3:
        return "exotic D massless", rank
    if not all(rank[" ".join(o)] for o in OPS[:3]):
        return "no top, bottom or tau", rank
    _, s, v = np.linalg.svd(np.array(rows, float), full_matrices=False)
    v = v[s > 1e-8]
    for op, sign in (("QQQL", (1, 1, 1, 1)), ("uude", (1, 1, 1, 1)), ("udQL", (1, 1, -1, -1)),
                     ("QQue", (1, 1, -1, -1))):
        for t in product(*(ix[k] for k in op)):
            x = np.zeros(len(f))
            np.add.at(x, list(t), sign)
            if np.abs(x - (x @ v.T) @ v).max() < 1e-7:
                return "proton decays", rank
    return "stable proton", rank


def quotient(mods, vec):
    """Group with moduli ``mods`` (0: Z) divided by ``vec``: (new moduli, map of row vectors)."""
    k = len(mods)
    rel = [[m * (i == j) for j in range(k)] for i, m in enumerate(mods) if m]
    d, _, v = smith_normal_decomp(sp.Matrix([*rel, [int(x) for x in vec]]))
    v, r = np.array(v.tolist(), dtype=object), d.rows
    diag = [abs(int(d[i, i])) if i < r else 0 for i in range(k)]
    keep = [i for i in range(k) if diag[i] != 1]
    new = [diag[i] for i in keep]

    def f(x):
        x = np.array(np.array(x, dtype=object).reshape(-1, k) @ v)[:, keep]
        return np.array([[int(t) % m if m else int(t) for t, m in zip(r, new, strict=True)]
                         for r in x], dtype=np.int64)
    return new, f


def forced_report(model, parents=40):
    """Characters of order 2, 4, 8, 3, 9 that keep a D-flat set of rank 9, by outcome."""
    got = forced(model)
    if got is None:
        return None
    on, lam = got
    off = [i for i in range(len(model.n)) if i not in on]
    charge = {k: [int(round(np.dot(x.q, lam))) for x in v] for k, v in model.m.items()
              if k not in "OTN"}
    # the U(1) rotation is fixed by class 0 for the first field that must stay off
    mods, f = quotient(model.g.mod, model.k[off[0]])
    cl = {k: f([model.g.cls(sv.int_vec(x)) for x in model.m[k]]) for k in charge}
    cl["N"], charge["N"] = f(model.k[off]), [int(round(np.dot(model.n[i].q, lam))) for i in off]
    k, w, flat = f(model.k[on]), f([model.g.cls(model.g.w)])[0], Flat(model.q[on], model.p.T)
    out = {"neutral fields on, off": [len(on), len(off)],
           "trace of the U(1)": round(float(np.dot(model.p.T, lam)), 6),
           "charges": {a: {str(q): n for q, n in sorted(Counter(z).items())}
                       for a, z in charge.items()},
           "no symmetry": three27({a: [(0, q) for q in z] for a, z in charge.items()}, 0, 1)[0]}
    free = [i for i, m in enumerate(mods) if not m]
    tors = [i for i, m in enumerate(mods) if m]
    for p, levels in ((2, 3), (3, 2)):
        above, y = [np.zeros(len(mods), dtype=np.int64)], np.array(
            list(product(range(p), repeat=len(free))), dtype=np.int64)
        for level in range(1, levels + 1):
            n, cnt, new = p**level, Counter(), []
            if len(above) > parents:
                out[f"order {n}"] = f"not done, {len(above)} parents"
                break
            ts = [[t for t in range(n) if t * mods[i] % n == 0] for i in tors]
            for g, t in product(above, product(*ts)):
                x = np.zeros((len(y), len(mods)), dtype=np.int64)
                x[:, free], x[:, tors] = g[free] + y * (n // p), t
                v = (x @ k.T) % n == 0
                ok = np.flatnonzero(v.sum(1) >= 9)
                for i in ok[flat(v[ok])] if len(ok) else ():
                    new += [] if any(t) else [x[i]]
                    if np.gcd.reduce([*x[i].tolist(), n]) % p:
                        cnt[three27({a: list(zip((c @ x[i] % n).tolist(), charge[a], strict=True))
                                     for a, c in cl.items()}, int(w @ x[i]) % n, n)[0]] += 1
            out[f"order {n}"], above = dict(cnt), new
            if len(new) <= 1:
                break
    return out


def main():
    if sys.argv[1] == "limits":
        for m in MODES:
            print(m[0], f"C < {coefficient(*m[1:]):.1e} GeV^-2")
        print("m_S, lambda' lambda'' <, orders at .1 .2 .3, Q Q Q L <, orders at .1 .2 .3")
        for r in limits():
            print(f"{r[0]:.0e} {r[1]:.1e}", *r[2:5], f"{r[5]:.1e}", *r[6:])
        return
    out, run = {}, {"symmetries": symmetries, "forced": forced_report}[sys.argv[1]]
    for key, s, _ in scr.load(sys.argv[2]):
        if top.twins(s)["D d = H L"]:
            continue
        r = run(sv.Model(s.light(), "generic"))
        if r:
            out[str(key)] = r
            print(key, json.dumps(r), flush=True)
            Path(sys.argv[3]).write_text(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()
