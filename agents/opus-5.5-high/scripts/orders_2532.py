# ruff: noqa: E501
r"""Model 2532: lowest order in the vevs of the masses of the extra fermions, of the Yukawa couplings and of the proton decay couplings, and whether one ratio x = vev / M_s fits forces and masses (task orders-2532).

Rule.  A sphere amplitude of 2 or 4 fermions and scalars needs p = (fermions)/2 + (scalars) - 2 picture changes, two more for every loop.  Allowed: the 14 charges add to zero, so do the powers of theta and h, and the labels (p, r) add to zero
after p steps, or after p minus an even number of steps (terms k.psi k'.psi), for EVERY choice of the legs that change picture.  This is the rule of the full amplitude: vevs and their conjugates both enter, nothing holomorphic is assumed.
Loops: the bosonised charges are conserved on every surface, so the same rule holds with more picture changes; this use at one loop is a physical argument, not a calculation.  Fields with equal labels and equal steps are one field here.
Weights that belong to the sextet and to the charged weak triplet are taken out of the lists of u and e.
Everything is a NECESSARY condition: no amplitude is computed.
Rule      orders with a set of vevs
classes   charge of the gauge neutral mass terms under the discrete part of the rules (plane point)
build     tables for three points and several sets of vevs -> data/orders_2532.json   (needs CACHE with orb0.pkl)
masses, exponents   sizes x^n, or loop * x^n', of the masses, and powers of x of the couplings left on the three light families
forces    least miss of the three forces at x (two loops, no_partners.fit), each mass free within a factor `slack`
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE [--build CACHE]   (build: 15 minutes, 1 GB; without it 7 minutes)
"""

import argparse
import itertools
import json
import sys
from collections import defaultdict
from math import exp, log
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import e6_fi_2532 as fi  # noqa: E402
import e6_region_masses as em  # noqa: E402
import no_partners as npa  # noqa: E402
import triangle as tr  # noqa: E402

DATA = Path(__file__).resolve().parents[1] / "data" / "orders_2532.json"
NO = 99
KINDS = ("Q", "u", "d", "L", "e", "T", "O", "S'", "E")


class Rule:
    def __init__(self, m):
        self.m, self.types, self.memo, self.pm = m, {}, {(): frozenset({((0,) * 9, 0)})}, {}
        for f in (*m.F, *m.S):
            st = frozenset(tuple(map(int, z[14:])) for z in f["step"])
            f["type"], f["charge"] = self.types.setdefault(st, len(self.types)), tuple(map(int, f["L"][:14]))
        self.steps = {v: k for k, v in self.types.items()}

    def red(self, v):
        if v not in self.pm:
            self.pm[v] = tuple(int(t) for t in self.m.red(np.array([0] * 14 + list(v)))[14:])
        return self.pm[v]

    def reach(self, ty):
        """{(shift, parity of the legs that make no step)} with one picture change on each leg."""
        if ty not in self.memo:
            r = set()
            for v, e in self.reach(ty[1:]):
                r.add((v, 1 - e))
                r |= {(self.red(tuple(a + b for a, b in zip(v, z, strict=True))), e) for z in self.steps[ty[0]]}
            self.memo[ty] = frozenset(r)
        return self.memo[ty]

    def ok(self, fs, fermions=2, loop=0):
        p = len(fs) - fermions // 2 - 2 + 2 * loop
        if not 0 <= p <= len(fs):
            return False
        tot = self.red(tuple(-int(sum(c)) for c in zip(*(f["L"][14:] for f in fs), strict=True)))
        ty = sorted(f["type"] for f in fs)
        return all((tot, 0) in self.reach(c) for c in set(itertools.combinations(ty, p)))

    def use(self, vevs):
        self.vevs, self.tab, self.known = sorted(vevs), {}, {}

    def table(self, k):
        if k not in self.tab:
            S, one, out = self.m.S, {}, defaultdict(list)
            for i in self.vevs:
                one.setdefault((*S[i]["key"], S[i]["type"]), i)
            for c in itertools.combinations_with_replacement(one.values(), k):
                q = tuple(map(sum, zip(*(S[i]["charge"] for i in c), strict=True))) if k else (0,) * 14
                out[q, sum(S[i]["a"] for i in c) % 6, sum(S[i]["al"] for i in c) % 2].append(c)
            self.tab[k] = out
        return self.tab[k]

    def solution(self, fs, n, fermions=2, loop=0):
        """A product of n vevs that the rule allows with the fields fs, or None."""
        S, left, right = self.m.S, self.table(n // 2), self.table(n - n // 2)
        g = tuple(map(sum, zip(*(f["charge"] for f in fs), strict=True)))
        a, al, seen = sum(f["a"] for f in fs), sum(f["al"] for f in fs), set()
        for (q, x, y), cs in left.items():
            for d in right.get((tuple(-t - u for t, u in zip(g, q, strict=True)), (-a - x) % 6, (-al - y) % 2), ()):
                for c in cs:
                    e = tuple(sorted(c + d))
                    if e not in seen:
                        seen.add(e)
                        if self.ok([*fs, *(S[i] for i in e)], fermions, loop):
                            return e
        return None

    def order(self, fs, top, fermions=2, loop=0):
        """(least number of vevs, one product), (NO, ()) if there is none up to top."""
        key = tuple(sorted((*f["key"], f["type"]) for f in fs)), top, loop
        if key not in self.known:
            self.known[key] = NO, ()
            for n in range(top + 1):
                r = self.solution(fs, n, fermions, loop) if len(fs) + n > 2 or loop else None
                if r is not None:
                    self.known[key] = n, r
                    break
        return self.known[key]


def matter(m):
    """Weight lists of the fields, without the weights of the sextet and of the charged triplet."""
    out = {k: list(m.f[k]) for k in ("Qd", *KINDS, *(k + "b" for k in KINDS), "Qdb")}
    for small, big in (("u", "S'"), ("ub", "S'b"), ("e", "E"), ("eb", "Eb")):
        for i in out[big]:
            twin = [j for j in out[small] if m.F[j]["k"] == m.F[i]["k"] and (m.F[j]["L"][14:] == m.F[i]["L"][14:]).all()]
            out[small].remove(twin[0])
    return out


def vev_sets(m):
    f = fi.fields(m)
    flat = lambda s, an=1: fi.closed(m, em.flat_fields(m, s, an))  # noqa: E731
    nu = {i for i in m.neutral if m.S[i]["k"] in ((1, 0), (5, 0))}
    a = flat(f["A"])
    return {"all neutral": set(m.neutral), "D-flat": flat(f["all"]), "D-flat, no FI term": flat(f["all"], 0), "A": a, "A + nu": a | nu, "A + nu + W6": a | nu | fi.closed(m, f["odd"]), "all but W6": set(m.neutral) - fi.closed(m, f["odd"])}


def proton(r, m, top):
    """Orders of the four contacts and of the couplings of the d-type scalars, with the fields of the families."""
    leg = {k: list({(*m.F[i]["key"], m.F[i]["type"]): i for i in v if m.F[i]["k"] == fi.FAMILY[k]}.values()) for k, v in em.matter(m).items()}
    out = {}
    for op, (*names, s) in em.OPERATORS.items():
        best = NO
        for c in itertools.product(*(leg[k] for k in names)):
            fs = [m.F[i] for i in c]
            if s > 0:                                  # two of them are conjugate, helicity -1/2: the pictures are the same, only labels count
                fs = [*fs[:2], *(conjugate(r, f) for f in fs[2:])]
            q = [sum(t) for t in zip(*(f["charge"] for f in fs), strict=True)]
            if any(abs(x) > 1e-6 for x in np.array(q) @ np.array([fi.U1["6Y"]]).T):
                continue
            best = min(best, r.order(fs, min(top, best - 1) if best < NO else top, 4)[0])
        out[op] = best
    trip = [i for i, x in enumerate(m.S) if x["col"] in ((1, 0), (-1, 0)) and x["t3"] == 0 and abs(x["Y"]) == 2]
    rows = []
    for t in trip:
        if m.S[t]["Y"] == -2:                          # colour triplet with 6Y = -2: Q Q T and u e T; its conjugate: Q L T* and u d T*
            row = {}
            for a, b, z in (("Q", "Q", t), ("u", "e", t), ("Q", "L", m.bar[t]), ("u", "d", m.bar[t])):
                row[a + b] = min((r.order([m.F[i], m.F[j], m.S[z]], top)[0] for i in leg[a] for j in leg[b] if all(x + y + w == 0 for x, y, w in zip(m.F[i]["charge"], m.F[j]["charge"], m.S[z]["charge"], strict=True)) or top), default=NO)
            rows.append([list(m.S[t]["k"]), row])
    return out, rows


def conjugate(r, f):
    """Labels of the conjugate fermion (right-handed: the 4D part of r is separate); steps with opposite sign."""
    g = dict(f, L=-f["L"], a=-f["a"] % 6, charge=tuple(-t for t in f["charge"]))
    st = frozenset(r.red(tuple(-t for t in z)) for z in r.steps[f["type"]])
    if st not in r.types:
        r.types[st] = len(r.types)
        r.steps[r.types[st]] = st
    g["type"], g["key"] = r.types[st], (*r.m.red(g["L"]), g["a"], g["al"])
    return g


def mixing(r, h, g, top=4):
    """Least number of vevs in a term h g* of the masses of the doublets, tree level."""
    return next((n for n in range(1, top + 1) if r.solution([h, g], n, 0)), NO)


def tables(m, top, sets=None):
    r, w, out = Rule(m), matter(m), {}
    for name, vevs in vev_sets(m).items():
        if sets and name not in sets:
            continue
        r.use(vevs)
        t = out[name] = {"fields": len(vevs) // 2, "masses": {}, "yukawas": {}}
        for k in KINDS:
            a, b = w[k], w[k + "b"]
            x = [[[r.order([m.F[i], m.F[j]], top, 2, lo)[0] for lo in (0, 1)] for j in b] for i in a]
            ever = m.some_order(a, b, vevs)
            never = [[(i, j) not in ever for j in b] for i in a]
            t["masses"][k] = {"never": never, "rows": [list(m.F[i]["k"]) for i in a], "columns": [list(m.F[j]["k"]) for j in b], "orders": x}
        for k, (a, b, h) in m.higgs.items():
            t["yukawas"][k] = [{"doublet": list(m.S[z]["k"]), "orders": [[[r.order([m.F[i], m.F[j], m.S[z]], min(top, 4), 2, lo)[0] for lo in (0, 1)] for j in w[b]] for i in w[a]]} for z in h]
        t["proton"] = proton(r, m, min(top, 4))
        t["doublet mixing"] = [[0 if y == z else mixing(r, m.S[y], m.S[m.bar[z]]) for z in m.hu] for y in m.hu]
        print(name, {k: least(v["orders"]) for k, v in t["masses"].items()}, "proton", t["proton"], flush=True)
    return out


def least(orders):
    """Orders [tree, one loop] of the masses: the choice of pairs with the smallest total."""
    from scipy.optimize import linear_sum_assignment
    out = []
    for lo in (0, 1):
        x = np.array(orders)[:, :, lo]
        i, j = linear_sum_assignment(x)
        out.append(sorted(int(z) for z in x[i, j]))
    return out


def build(cache):
    out = {}
    for point, top in (("generic", 6), ("inner", 5), ("plane", 5)):
        m = fi.model() if point == "plane" else em.example(2532, cache, point)
        print("==", point, flush=True)
        out[point] = tables(m, top)
        DATA.write_text(json.dumps(out) + "\n")


# ---------------------------------------------------------------- one ratio x
LOOP = 1 / (16 * np.pi**2) * 0.4                                              # g^2 / 16 pi^2 at the string scale
ONE = {"S'": "S", "E": "E"}


def masses(t, x):
    """[(type, ln(M_s / mass))] of the extra fermions for a table t: the leading size of each eigenvalue, x^n or LOOP x^n'."""
    from scipy.optimize import linear_sum_assignment
    out = []
    for k, v in t["masses"].items():
        o = np.array(v["orders"], float)
        w = np.where(o >= NO, 1e4, o * log(1 / x)) + np.array([0, log(1 / LOOP)])
        w = w.min(2)
        i, j = linear_sum_assignment(w)
        out += [(ONE.get(k, k), float(z)) for z in w[i, j]]
    return out


def fit(fields, xs, slack, floor=1e3):
    """Least largest error of the three 1/alpha over the string coupling, each mass free within the factor `slack`; None if a mass falls below `floor`."""
    from scipy.optimize import linprog
    best = NO, None, None
    a = np.array([[4 / 6 * float(z) / 2 / np.pi for z in npa.slope(npa.TYPES[k])] for k, _ in fields]).T
    n, s = len(fields), log(slack)
    for c in xs:
        top = log(tr.string_mass(c) / floor)
        b = [(max(0, v - s), min(top, max(0, v + s))) for _, v in fields]
        if any(lo > hi for lo, hi in b):
            continue
        r = npa.light(tr.string_mass(c), 2) - npa.LEVEL * c
        A = np.block([[a, -np.ones((3, 1))], [-a, -np.ones((3, 1))]])
        q = linprog(np.r_[np.zeros(n), 1], A_ub=A, b_ub=np.r_[r, -r], bounds=[*b, (0, None)], method="highs")
        if q.fun < best[0]:
            best = float(q.fun), float(c), {k + str(i): float(f"{tr.string_mass(c) * exp(-v):.1e}") for i, ((k, _), v) in enumerate(zip(fields, q.x, strict=False))}
    return best


def freed(t, free=(), above=None, slack=1):
    """(least miss, x, 1/g coupling) when the masses of the types in `free` are chosen freely and the rest follow x within the factor `slack`; with `above`, the charged scalars of the inner point are free between that mass and M_s."""
    from scipy.optimize import linprog
    best, s = (NO, None, None), log(slack)
    scalars = [(k, n) for (k, z), n in npa.contents()["2532 inner"].items() if z == "scalar"] if above else []
    for x in np.exp(np.arange(log(1e-4), 0, 0.1)):
        fields = masses(t, x)
        a = np.array([[n / 6 * float(z) / 2 / np.pi for z in npa.slope(npa.TYPES[k])] for k, n in [*((k, 4) for k, _ in fields), *scalars]]).T
        A = np.block([[a, -np.ones((3, 1))], [-a, -np.ones((3, 1))]])
        for c in np.arange(4, 25, 1.0):
            top = log(tr.string_mass(c) / 1e3)
            if any(v - s > top for k, v in fields if k not in free):
                continue
            r = npa.light(tr.string_mass(c), 2) - npa.LEVEL * c
            q = linprog(np.r_[np.zeros(a.shape[1]), 1], A_ub=A, b_ub=np.r_[r, -r], bounds=[*((0, top) if k in free else (max(0, v - s), min(top, v + s)) for k, v in fields), *((0, log(tr.string_mass(c) / above)) for _ in scalars), (0, None)], method="highs")
            best = min(best, (float(q.fun), float(x), float(c)), key=lambda z: z[0])
    return best


def classes(m):
    """{type: {(sector, sector): charge under the Z3 of the rules}} of the gauge neutral mass terms, at the plane point (e6_proton_masses_2532: the group of all the rules is Z^11 x Z12, and its torsion part acts on neutral terms as Z3)."""
    import e6_proton_masses_2532 as pm
    q, w, out = pm.Quotient(m), matter(m), {}
    for k in KINDS:
        for f, g in itertools.product((m.F[i] for i in w[k]), (m.F[j] for j in w[k + "b"])):
            if not any(f["L"][:14] + g["L"][:14]):
                c = q.cls([*(int(t) for t in f["L"] + g["L"]), f["a"] + g["a"], f["al"] + g["al"], -1])
                assert not any(c[1:]) and c[0] % 4 == 0
                out.setdefault(k, set()).add((f["k"], g["k"], c[0] // 4))
    return out


def scan(t, slacks=(1, 3), grid=None):
    grid = np.exp(np.arange(log(1e-4), 0, 0.1)) if grid is None else grid
    return {s: [(float(x), *fit(masses(t, x), np.arange(4, 25, 0.5), s)[:2]) for x in grid] for s in slacks}


def exponents(t, doublets, seed=0, big=1e-12):
    """{up, down, lepton: orders of the three Yukawa couplings of the light families} at tree level, for one doublet or a sum of doublets {index: order of its weight}.
    Read from the singular values at x = 1e-12 with one draw of coefficients in 200 digits: only the integer is used."""
    import mpmath as mp
    mp.mp.dps, rng, lx = 200, np.random.default_rng(seed), log(big)

    def fill(o, extra=0):
        o = np.array(o)[:, :, 0]
        c = rng.choice([-1, 1], o.shape) * 3 ** rng.uniform(-1, 1, o.shape)
        return mp.matrix(o.shape[0], o.shape[1]) + mp.matrix([[0 if n >= NO else mp.mpf(z) * mp.mpf(big) ** int(n + extra) for n, z in zip(v, w, strict=True)] for v, w in zip(o, c, strict=True)])

    def light(k):
        M = mass[k]
        _, u = mp.eigsy(M * M.T)                                      # eigenvalues in increasing order
        return u[:, :3]
    mass = {k: fill(t["masses"][k]["orders"]) for k in "QudLe"}
    base, out = {k: light(k) for k in "QudLe"}, {}
    for k, (a, b) in {"up": "Qu", "down": "Qd", "lepton": "Le"}.items():
        M = mp.matrix(3, 3)
        for z, n in doublets.items():
            M += base[a].T * fill(t["yukawas"][k][z]["orders"], n) * base[b]
        ev = mp.eigsy(M.T * M, eigvals_only=True)
        out[k] = sorted(NO if e < mp.mpf(10) ** -180 else round(float(mp.log(e) / 2) / lx) for e in ev)
    return out


def measured(big=3.85e17):
    """Yukawa couplings of the Standard Model at the scale big: two loops for the top, one loop for the rest, from the masses at M_Z (order of magnitude only)."""
    from e6_high_scale import standard
    from scipy.integrate import quad
    sol = standard(172.6, 125.13, 0.118)
    g = lambda t: np.array(sol(t)[:4]) ** 2  # noqa: E731
    lo, hi = log(173.), log(big)
    run = lambda c: exp(quad(lambda t: float(np.dot(c, g(t))), lo, hi)[0] / 16 / np.pi**2)  # noqa: E731
    up, down, lep = run([-17 / 20, -9 / 4, -8, 3]), run([-1 / 4, -9 / 4, -8, 3]), run([-9 / 4, -9 / 4, 0, 3])
    m = {"c": (0.62, up), "b": (2.8, down * run([0, 0, 0, -1.5])), "s": (0.054, down), "tau": (1.746, lep), "mu": (0.1027, lep)}
    return {"t": float(sol(hi)[3])} | {k: v * r / 174.1 for k, (v, r) in m.items()}


def analyse():
    d = json.loads(DATA.read_text())
    print("Z3 charge of the neutral mass terms", classes(fi.model()))
    print("couplings at the string scale", {k: float(f"{v:.1e}") for k, v in measured().items()})
    goal = npa.target(tr.string_mass(16), 2)
    print("forces ask for Lam / K =", round(goal[1] / goal[0], 3))
    for point, sets in d.items():
        for name, t in sets.items():
            c = [(ONE.get(k, k), z) for k, v in t["masses"].items() for z in least(v["orders"])[0]]
            line = [point, name, {k: least(v["orders"])[0] for k, v in t["masses"].items()}]
            if all(z < NO for _, z in c):
                K = [sum(z * npa.KL[k][i] for k, z in c) for i in (0, 1)]
                line += ["K, Lam", list(map(str, K))]
                for s, v in scan(t).items():
                    x, e, inv = min(v, key=lambda z: z[1])
                    line.append(f"factor {s}: least miss {e:.2f} at x = {x:.3f}, 1/g coupling {inv}")
            print(*line, flush=True)
            if point == "generic" and all(z < NO for _, z in c):
                print("   one more mass chosen:", {" + ".join(f): [round(z, 3) for z in freed(t, f)] for f in (("Q",), ("O",), ("T",), ("d",), ("L",), ("S",), ("O", "T"))})
                print("   scalars free above 1.7e15 GeV, factor 3:", freed(t, above=npa.SAFE, slack=3), "| factor 100, no scalars:", freed(t, slack=100))
            if point == "generic":
                for z, h in enumerate(t["yukawas"]["up"]):
                    print("   doublet", h["doublet"], exponents(t, {z: 0}))
                print("   equal sum of the eleven", exponents(t, dict.fromkeys(range(11), 0)), flush=True)
                print("   mixing of the doublets", t.get("doublet mixing"))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--build", metavar="CACHE")
    args = ap.parse_args()
    if args.build:
        build(args.build)
    analyse()
