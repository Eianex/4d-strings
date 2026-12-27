r"""Order-3 quotients of the models with two exchanged E6 blocks (task quotient-three).

Gamma: even unimodular lattice of signature (22, 6); theta: order-6 twist; I = Gamma^theta,
N = I^perp. An order-3 shift T_s, 3 s in Gamma, commutes with theta iff (1 - theta) s is in Gamma.

`geometry`  H1 = N / (1 - theta) Gamma = torsion of Gamma / (theta - 1) Gamma, order D_1^2. Its
            3-torsion is the obstruction to moving s into I/3 (a pure gauge shift). Exact integers.
`parents`   every shift class of cases A and B without extra shift: net numbers (Q, u, d, L, e) on
            all readings; which ones have equal numbers and which are multiples of 3. Then 400
            random shifts, whose sets of net numbers must be in that list (check of the class list).
`predict`   index of the quotient by s, by charge, from the parent:
                index' = [index + 2 Re chi] / 3 + index_1 + index_2,
            chi = trace of T_s on the net chiral states, index_a = net states of the new sectors.
            Prints how often each family member is divided by exactly 3.
`thirds`    sample: net number = 3 m + t (untwisted and theta^2 | theta and theta^3).
`model`     a quotient with three net families, exact engine and content by sector.
`engine`    selected quotients against the exact modular engine, charge by charge.
Needs e6_next_class.py, e6_z6i_index.py, e6_z6i_scan.py, e6_z6i_models.py, verify_z6i_hamiltonian.py
and, in the directory EXTRA, e6_next_class.json (now EXTRA = agents/opus-5.5-high/data). `predict`
writes predict.json in EXTRA and `engine` reads it.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE MODE EXTRA [N]
(N: quotients per case for `thirds`, seconds of search for `model`)
"""

import json
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
import sympy as sy
from sympy.matrices.normalforms import smith_normal_form

EPS = 1e-6
OUT = Path(__file__).parents[1] / "data/quotient_three.json"


def save(key, val):
    d = json.loads(OUT.read_text()) if OUT.exists() else {}
    d[key] = val
    OUT.write_text(json.dumps(d, indent=1) + "\n", encoding="utf8")


# ------------------------------------------------------------------ geometry

def rank3(m):
    m, r = np.array(m, int) % 3, 0
    for c in range(m.shape[1]):
        p = next((i for i in range(r, len(m)) if m[i, c]), None)
        if p is None:
            continue
        m[[r, p]] = m[[p, r]]
        m[r] = m[r] * m[r, c] % 3
        for i in range(len(m)):
            if i != r:
                m[i] = (m[i] - m[i, c] * m[r]) % 3
        r += 1
    return r


def geometry_of(act, gram):
    """For theta, theta^2, theta^3: invariant factors > 1 of H1, D_k, and the two counts of the
    3-torsion of H1 (Smith form; invariant classes of Gamma/3 that do not lift)."""
    one, row = sy.eye(act.rows), {}
    for k in (1, 2, 3):
        m = act**k - one
        s = smith_normal_form(m, domain=sy.ZZ)
        f = [abs(int(s[i, i])) for i in range(m.rows)]
        fixed = f.count(0)
        f = sorted(x for x in f if x > 1)
        b = sy.Matrix.vstack(*[v.T * sy.ilcm(*[x.q for x in v]) for v in m.T.nullspace()])
        b = saturate(b)
        det = abs((b * gram * b.T).det())                      # det I_k = det N_k
        moving = np.linalg.eigvals(np.array(act.tolist(), float))**k
        full = round(np.prod([abs(1 - x) for x in moving if abs(1 - x) > EPS]))
        order = int(np.prod(f)) if f else 1
        assert order * det == full, (order, det, full)
        lost = act.rows - rank3(m.tolist()) - fixed
        assert lost == sum(x % 3 == 0 for x in f)
        row[f"theta^{k}"] = {"D^2": order, "det(1-theta) on N": full, "det N": int(det),
                             "invariant factors": f, "3-rank of H1": lost}
    return row


def saturate(b):
    from sympy.matrices.normalforms import smith_normal_decomp
    _, _, v = smith_normal_decomp(b, domain=sy.ZZ)
    return sy.Matrix(v.inv()[:b.rows, :])


def geometry():
    import e6_next_class as nc

    from strings4d import front_a3 as fa
    from strings4d import front_b25 as fb
    out = {}

    def show(name, act, gram):
        assert act * gram * act.T == gram
        out[name] = geometry_of(act, gram)
        print(name, json.dumps(out[name]), flush=True)
    for case in "AB":
        for kind in ("Z6-I", "Z6-II"):
            m = nc.model(case, kind)
            show(f"{case} {kind}", m.action_in_basis(1), m.gram)
    for r in rows():
        if "18 delta" in r and r["case"] + " D" not in out:
            q = nc.Quotient(nc.model(r["case"]), np.array(r["18 delta"]) / 18)
            show(f"{r['case']} Z6-I, order-2 quotient {r['group']}", q.action_in_basis(1), q.gram)
    for kind in ("Z3", "Z6-II"):                              # positive controls: symmetric tori
        o = fa.symmetric_model(kind)
        show(f"control: symmetric torus {kind}", o.A, o.gram_l - o.gram_r)
    o = fb.d4_6_model()                                        # 6A-shaped left twist
    show("control: 6A twist on N(D4^6)", o.action_in_basis(1), o.gram)
    save("geometry", out)


# ------------------------------------------------------------------ models and quotients

def rows():
    d = json.loads((Path(sys.argv[2]) / "e6_next_class.json").read_text())
    return [r for r in d["direct"] + d["order-2 quotients"] if r["twist"] == "Z6-I"]


class Parent:
    def __init__(self, case, h, delta=None):
        import e6_z6i_index as zi
        import e6_z6i_scan as sc
        self.zi, self.sc, self.case = zi, sc, case
        self.h = np.array(h, float)
        d2 = np.zeros(24) if delta is None else np.array(delta, float)
        self.d2 = d2
        sp = sc.space(case)
        self.lat = sc.Lattice(sp, np.round(2 * d2 @ sp.co).astype(int), 2)
        from strings4d.front_a3 import _lll
        self.b = np.array(_lll(self.lat.g).tolist(), float) @ self.lat.b
        self.g = self.b @ sc.G24 @ self.b.T
        self.eb = np.array([self.e(x) for x in self.b])
        self.roots = sc.unbroken(self.lat, self.h)
        amb, eu = self.lat.f_vectors()
        t = amb @ sc.G24 @ self.h
        self.frames = sc.frames(self.roots, eu[np.abs(t - np.round(t)) < EPS])

    def e(self, x):
        return self.sc.euclid(self.sc.proj(x))[0]

    def pieces(self, delta, m):
        """[(sector of theta, k, charges, net numbers)] of the model with extra shift delta."""
        zi, sc = self.zi, self.sc
        mod, out = zi.Model(self.case, self.h, delta, m), []
        for k in range(m):
            q, hh, fx = mod.sector(0, k)
            third = np.abs(zi.frac(2 * hh) - (zi.TAU / 3) % 1) < 1e-4
            sg = np.where(np.abs(zi.frac(hh) - (zi.TAU / 6) % 1) < 1e-4, .5, -.5)
            out.append((0, k, q[third], (1.5 + np.where(fx, sg, 0))[third]))
            q, hh, fx = mod.sector(2, k)
            out.append((2, k, q, 1.5 + np.where(fx, zi.C2 * np.cos(6 * np.pi * hh) / 2, 0)))
            q, hh, _ = mod.sector(1, k)
            out.append((1, k, q, np.ones(len(q))))
            q, hh, _ = mod.sector(3, k)
            x = np.zeros((len(q), 4, 6))
            x[:, 0] = x[:, 1] = q[:, :6] / 2
            x[:, 2], x[:, 3] = q[:, 6:12], q[:, 12:]
            x -= 3 * mod.h
            f = mod.phase3(hh, np.einsum("nbi,ij,nbj->n", x, zi.C, x))
            out.append((3, k, q, np.array([zi.C3.get(int(t), 0) for t in f], float) / 2))
        return [(a, k, sc.euclid(q), n) for a, k, q, n in out if len(q)]

    def order3(self, rng, fr):
        """Random s in I/3, s not in I*, s^2 even, integer on colour, weak and F of the frame, and
        6 h.s integer (without it theta has order 18 on the states of the new sectors)."""
        c4 = np.round(3 * np.array([[np.dot(x, self.e(y)) / 3 for y in self.b]
                               for x in [*fr, 6 * self.e(self.h)]])
                      ).astype(int)                            # 3 x (x . b_i / 3)
        g = np.round(self.g).astype(int)
        for _ in range(100000):
            c = rng.integers(0, 3, 14)
            if (c4 @ c % 3).any() or not (c @ g % 3).any() or (c @ g @ c) % 6:
                continue
            x = c + 3 * rng.integers(-1, 2, (500, 14))         # short vectors of s + I
            n2 = np.einsum("ni,ij,nj->n", x, g, x)
            y = x @ self.b @ self.lat.sp.co                    # 3 s in Gamma, not in Gamma + delta
            ok = np.flatnonzero((n2 % 18 == 0) & (np.abs(y - np.round(y)).max(1) < EPS))
            if len(ok):                                        # the shortest with s^2 even, because
                yield x[ok[np.argmin(n2[ok])]] @ self.b / 3    # the imported scan rounds at 1e-7


def stored(r):
    d = np.array(r.get("18 delta", [0] * 24)) / 18
    return Parent(r["case"], np.array(r["18 h"]) / 18, d)


def tally(par, parts):
    """Net number by charge; key = 72 p.b_i, integers (b_i: basis of the invariant lattice)."""
    c = Counter()
    for q, n in parts:
        y = 72 * q @ par.eb.T
        assert np.abs(y - np.round(y)).max() < 1e-3
        for x, k in zip(np.round(y).astype(int), n.tolist(), strict=True):
            c[tuple(x.tolist())] += k
            c[tuple((-x).tolist())] -= k
    return Counter({x: k for x, k in c.items() if abs(k) > EPS})


def split(par, s):
    """(parent index, chi = trace of T_s, new sectors a = 1, 2) as net numbers by charge."""
    se, he = par.e(s), par.e(par.h)
    m2 = 2 if par.d2.any() else 1
    base, chi = [], []
    for a, _, q, n in par.pieces(par.d2, m2):
        ph = (q - a * he) @ se                                 # p.s, p in Gamma
        assert np.abs(3 * ph - np.round(3 * ph)).max() < 1e-4
        base.append((q, n))
        chi.append((q, n * np.cos(2 * np.pi * ph)))           # q and -q together: real part
    m, d = (6, 3 * par.d2 + s) if m2 == 2 else (3, s)
    new = [(q, n) for a, k, q, n in par.pieces(d, m) if k % 3]
    zero = [(q, n) for a, k, q, n in par.pieces(d, m) if k % 3 == 0]
    return tuple(tally(par, x) for x in (base, chi, new, zero))


def gs_defect(par, net):
    """sum n (q.v)^3 = v^2 sum n (q.v) / 4 along a random v (relative defect)."""
    q = np.array(list(net)) / 72 @ np.linalg.pinv(par.eb).T
    v = np.random.default_rng(3).normal(size=14) @ par.eb
    y, n = q @ v / np.linalg.norm(v), np.array(list(net.values()))
    return abs(n @ y**3 - n @ y / 4) / max(1, np.abs(n).sum())


def count(par, net, fr):
    """Net multiplets {(l1, l2, 2T, 6Y): signed number} of the frame."""
    import e6_z6i_scan as sc
    if not net:
        return {}
    q = np.array(list(net)) / 72 @ np.linalg.pinv(par.eb).T
    n = np.array(list(net.values()))
    keep = n > EPS
    if not keep.any():
        return {}
    d = sc.reading(q[keep], n[keep], fr)
    for k, v in list(d.items()):
        b = (k[1], k[0], k[2], -k[3] + 0)
        d[b] = -v
    return d


def family(d):
    import e6_z6i_scan as sc
    v = [round(d.get(k, 0), 4) + 0 for k in sc.FAM]
    ex = {str(k): x for k, x in d.items() if x > EPS and k not in sc.FAM
          and (k[1], k[0], k[2], -k[3] + 0) not in sc.FAM}
    return v, ex


def predict():
    rng, out = np.random.default_rng(3), []
    total = Counter()
    for i, r in enumerate(rows()):
        par = stored(r)
        if not par.frames:
            continue
        t0, stat = time.time(), Counter()
        for n, s in enumerate(par.order3(rng, fr := par.frames[rng.integers(len(par.frames))])):
            if n == 40:
                break
            p, chi, new, zero = split(par, s)
            for k in {*p, *chi, *zero}:                        # projection = average of characters
                assert abs(zero[k] - (p[k] + 2 * chi[k]) / 3) < 1e-4
            fp, fc, fn = (family(count(par, x, fr))[0] for x in (p, chi, new))
            for a, b, c in zip(fp, fc, fn, strict=True):
                if a:
                    kind = ("free: chi = 0 and no new" if not b and not c else
                            "third by cancellation" if abs(2 * b / 3 + c) < EPS else "not a third")
                    stat[kind] += 1
                    total[kind] += 1
            assert gs_defect(par, {k: zero[k] + new[k] for k in {*zero, *new}}) < 1e-6
            quo = [round(a / 3 + 2 * b / 3 + c, 4) for a, b, c in zip(fp, fc, fn, strict=True)]
            out.append({"row": i, "216 s": np.round(216 * s).astype(int).tolist(), "parent": fp,
                        "chi": fc, "new": fn, "quotient": quo,
                        "frame": [np.round(x, 6).tolist() for x in fr]})
        print(i, r["case"], r["group"], fp, dict(stat), round(time.time() - t0), "s", flush=True)
    print(dict(total))
    save("predict", {"species counted": dict(total), "shifts": len(out)})
    (Path(sys.argv[2]) / "predict.json").write_text(json.dumps(out))


def parents():
    import e6_z6i_index as zi
    import e6_z6i_scan as sc
    out = {}
    for case in "AB":
        sp = sc.space(case)
        lat = sc.Lattice(sp, np.zeros(14, int), 2)
        famb, feu = lat.f_vectors()
        eb = np.vstack([sc.euclid(sc.proj(x)) for x in sp.b])
        h3 = [-2 * x @ sp.b / 3 for x, _ in sc.three_parts(sp, sp.gens)]
        stat, eq, three = Counter(), Counter(), Counter()
        rng, known, extra = np.random.default_rng(4), set(), 400
        g = np.round(sp.g).astype(int)
        hs = [x + y for x in h3 for y in lat.two_parts()]
        size = len(hs)
        while len(hs) < size + extra:
            y = rng.integers(0, 6, 14)
            if (y @ g @ y) % 12 == 0:
                hs.append(y @ sp.b / 6)
        for i, h in enumerate(hs):
            listed = i < size
            stat["classes"] += listed
            t = famb @ sc.G24 @ h
            good = np.abs(t - np.round(t)) < EPS
            roots = sc.unbroken(lat, h)
            fr = sc.frames(roots, feu[good]) if good.any() else []
            q, n = sc.net_index(zi.Model(case, h))
            assert sc.gs_defect(q, n, sp.b) < 1e-6 * max(1, n.sum())
            seen_e, seen_t, every = set(), set(), set()
            for f in fr:
                d = sc.reading(q, n, f)
                every.add(sc.canon(d))
                d.update({(k[1], k[0], k[2], -k[3] + 0): -v for k, v in d.items()})
                v, ex = family(d)
                v = tuple(int(z) for z in (np.array(v) * (1 if v[0] >= 0 else -1)))
                if len(set(v)) == 1 and not ex:
                    seen_e.add(v[0])
                if any(v) and all(z % 3 == 0 for z in v):
                    seen_t.add((v, tuple(sorted(ex.items()))))
            # net_index rounds the charges at 1e-6 and can split one in two: merge with integers
            key = np.round(72 * np.vstack([q, -q]) @ eb.T).astype(int)
            u, inv = np.unique(key, axis=0, return_inverse=True)
            net = np.zeros(len(u))
            np.add.at(net, inv.ravel(), np.concatenate([n, -n]))
            mark = len(roots), int(round(np.abs(net).sum())), frozenset(every)
            if listed:
                known.add(mark)
                stat["with a reading"] += bool(fr)
                stat["readings"] += len(fr)
                eq.update(seen_e)
                three.update(seen_t)
            else:
                stat["random shifts"] += 1
                stat["random shifts not in the list"] += mark not in known
        stat["different (roots, net, readings) in the list"] = len(known)
        out[case] = {**stat, "classes with n exact families": {str(k): v for k, v in sorted(
            eq.items())}, "all five multiples of 3 (Q, u, d, L, e; other net content)":
            [[list(k[0]), dict(k[1]), v] for k, v in sorted(three.items(), key=str)]}
        print(case, json.dumps(out[case]), flush=True)
    save("parents", out)


def thirds():
    """n = 3 m + t on a sample: 3 m = net number of the sectors 1 and theta^2, t = that of theta and
    theta^3. Classes of `parents` divided by random order-3 shifts; readings with only families."""
    import e6_z6i_index as zi
    import e6_z6i_scan as sc
    rng, limit, out = np.random.default_rng(11), int(sys.argv[3]), {}
    for case in "AB":
        sp, stat = sc.space(case), Counter()
        lat = sc.Lattice(sp, np.zeros(14, int), 2)
        h3 = [-2 * x @ sp.b / 3 for x, _ in sc.three_parts(sp, sp.gens)]
        hs = [x + y for x in h3 for y in lat.two_parts()]
        while stat["models"] < limit:
            par = Parent(case, hs[rng.integers(len(hs))])
            if not par.frames:
                continue
            f0 = par.frames[rng.integers(len(par.frames))]
            s = next(par.order3(rng, f0), None)
            if s is None:
                continue
            stat["models"] += 1
            pcs = par.pieces(s, 3)
            even = tally(par, [(q, n) for a, _, q, n in pcs if a % 2 == 0])
            odd = tally(par, [(q, n) for a, _, q, n in pcs if a % 2])
            se = par.e(s)
            cos = sc.Lattice(sp, np.round(3 * s @ sp.co).astype(int), 3)
            roots = sc.unbroken(cos, par.h)
            fr = [f for f in par.frames if all(abs(x @ se - round(x @ se)) < 1e-5 for x in f)]
            if not fr:
                continue
            free = sc.roots_in_span(roots, fr) == 8
            seen, adj, back = set(), set(), np.linalg.pinv(par.eb).T / 72

            def weights(net, fr=fr, back=back):                # states with the highest weights
                if not net:
                    return np.zeros((len(fr), 5), int)
                q, n = np.array(list(net)), np.array(list(net.values()))
                return sc.weight_counts(q[n > 0] @ back, n[n > 0], fr)
            for f, ok, e, o in zip(fr, free, weights(even), weights(odd), strict=True):
                assert not (e[:4] % 3).any(), e                # Q, u, d, L of the even sectors
                n = e + o
                if len(set(n.tolist())) > 1:
                    continue
                full = count(par, Counter({k: even[k] + odd[k] for k in {*even, *odd}}), f)
                if not family(full)[1]:
                    g = 1 if n[0] >= 0 else -1
                    seen.add((bool(ok), int(g * n[0]), int(g * e[0]), int(g * o[0])))
                    if abs(n[0]) == 3 and not adj:
                        lh = zi.Model(case, par.h, s, 3).chiral().values()
                        adj.add(any(k[np.abs((sc.euclid(q) - f[3] / 2) @ np.array(f).T).max(1)
                                      < 1e-4].sum() > 0 for q, k in lh))
            for z in adj:                                      # a 24 of SU(5) (charge F / 2)?
                stat["three families, chiral adjoint" if z else "three families, no adjoint"] += 1
            for z in seen:
                stat["outside SU(5)" if z[0] else "inside SU(5)", *z[1:]] += 1
        plain = {k: stat.pop(k) for k in list(stat) if isinstance(k, str)}
        out[case] = {**plain, "exact families: [n, 3 m, t, models]": {
            w: sorted([*k[1:], v] for k, v in stat.items() if k[0] == w)
            for w in ("outside SU(5)", "inside SU(5)")}}
        print(case, json.dumps(out[case]), flush=True)
    save("thirds", out)


# ------------------------------------------------------------------ exact engine

def exact(par, s):
    """(net number by charge, orbifold, spectrum) of the quotient by s, from the exact engine."""
    import e6_next_class as nc
    import e6_z6i_models as zm
    import e6_z6i_scan as sc

    from strings4d import front_a3 as fa
    m = nc.model(par.case)
    if par.d2.any():
        m = zm.Quotient(m, np.round(216 * par.d2).astype(int).tolist(), 2)
        m.action = m.m.action
    m = zm.Quotient(m, np.round(216 * s).astype(int).tolist(), 3)
    orb = nc.orbifold(m, [sy.Rational(round(18 * y), 18) for y in par.h])
    spec = fa.spectrum(orb)
    base = np.array(orb.base.tolist(), float)[:, :24]
    gi, got = np.linalg.inv(np.array(orb.I.G.tolist(), float)), {}
    for k, st in spec.items():
        for (ch, h, _), n in st.items():
            if abs(h[0]) == nc.HALF:
                y = np.array([float(t) for t in ch]) @ gi @ base
                y = 72 * par.eb @ sc.euclid(sc.proj(y))[0]
                assert np.abs(y - np.round(y)).max() < 1e-3
                key = tuple(np.round(y).astype(int).tolist())
                # left-handed fermions of theta^k: helicity -1/2, or +1/2 with minus the charge
                c = got.setdefault((min(k, 6 - k), h[0] < 0), Counter())
                c[key] += n
    return got, orb, spec


def model():
    """One quotient with three net families: search among random shifts, then the exact engine."""
    import e6_next_class as nc
    import e6_z6i_index as zi
    import e6_z6i_scan as sc

    from strings4d import front_a3 as fa
    from strings4d.front_b25 import anomaly_free, green_schwarz
    rng, best, t0 = np.random.default_rng(21), None, time.time()
    sp = sc.space("A")
    lat = sc.Lattice(sp, np.zeros(14, int), 2)
    hs = [-2 * x @ sp.b / 3 + y for x, _ in sc.three_parts(sp, sp.gens) for y in lat.two_parts()]
    while time.time() - t0 < float(sys.argv[3]):
        par = Parent("A", hs[rng.integers(len(hs))])
        s = par.frames and next(par.order3(rng, par.frames[rng.integers(len(par.frames))]), None)
        if s is None or not len(s):
            continue
        net, se = tally(par, [(q, n) for _, _, q, n in par.pieces(s, 3)]), par.e(s)
        fr = [f for f in par.frames if all(abs(x @ se - round(x @ se)) < 1e-5 for x in f)]
        for f in fr[:40]:
            v, ex = family(count(par, net, f))
            if ex or {abs(x) for x in v} != {3} or len(set(v)) > 1:
                continue
            weyl = sum(n.sum() for _, n in zi.Model("A", par.h, s, 3).chiral().values())
            if best is None or weyl < best[0] - EPS:
                best = weyl, par, s, f
            break
    weyl, par, s, f = best
    got, orb, spec = exact(par, s)
    par.eb = np.array([par.e(x) for x in par.b])
    back = np.linalg.pinv(par.eb).T / 72
    table = {}
    for sector in range(4):
        w = Counter(got.get((sector, True), {}))
        q = np.array(list(w)) @ back
        n = np.array(list(w.values()))
        if not len(w):
            continue
        a, b, r, ff = f
        lab = np.round(np.stack([2 * q @ a, 2 * q @ b, 2 * q @ r], 1)).astype(int)
        y = np.round(6 * q @ ff - 4 * lab[:, 0] - 2 * lab[:, 1] - 3 * lab[:, 2], 3)
        table[f"theta^{sector}"] = {str(k): v for k, v in sorted(nc.multiplets(lab, y, n).items())}
    cos = sc.Lattice(sp, np.round(3 * s @ sp.co).astype(int), 3)
    roots = sc.unbroken(cos, par.h)
    net = Counter()
    for (_, left), c in got.items():
        for k, n in c.items():
            net[k] += n if left else -n
    want = tally(par, [(q, n) for _, _, q, n in par.pieces(s, 3)])
    zero = (0,) * 14
    cls = {k: net[k] - round(want.get(k, 0)) for k in {*net, *want} if k != zero}
    fams = sorted(((k, n) for k, n in net.items() if n > 0), key=str)
    lab = [np.array(k) @ back for k, _ in fams]
    a, b, r, _ = f
    qs = [n for x, (_, n) in zip(lab, fams, strict=True)
          if [round(2 * float(x @ z)) for z in (a, b, r)] == [0, 1, 1]]
    row = {"case": "A", "216 h": np.round(216 * par.h).astype(int).tolist(),
           "216 s": np.round(216 * s).astype(int).tolist(),
           "group": " x ".join(f"{sc.label(*t[:2])}_{t[2]}" for t in sc.components(roots)),
           "roots with only SM charges (8 = SM, 20 = SU(5))": int(sc.roots_in_span(roots, [f])[0]),
           "Weyl fermions, helicity +": sum(fa.weyl_fermions(spec).values()),
           "N": str(fa.supersymmetries(orb, spec)), "tachyons": fa.tachyons(orb),
           "anomaly free without Green-Schwarz": bool(anomaly_free(spec)),
           "Green-Schwarz": [str(z) for z in green_schwarz(orb, spec)],
           "engine minus lattice index": sum(abs(x) for x in cls.values()),
           "net": family(count(par, {k: v for k, v in net.items() if v and any(k)}, f)),
           "net Q for each different charge": qs, "left-handed (l1, l2, 2T, 6Y) by sector": table,
           "parent net": family(count(par, tally(par, [(q, n) for _, _, q, n in
                                                       par.pieces(np.zeros(24), 1)]), f))}
    print(json.dumps(row, indent=1))
    save("model", row)


def engine():
    from strings4d import front_a3 as fa
    from strings4d.front_b25 import green_schwarz
    todo, rs, out = json.loads((Path(sys.argv[2]) / "predict.json").read_text()), rows(), []
    pick, used = [], Counter()

    def kind(x):
        c = Counter()
        for a, b, n in zip(x["parent"], x["chi"], x["new"], strict=True):
            c["free" if a and not b and not n else "other" if a else "zero"] += 1
        return c
    # per parent: the shift with most species divided freely, and one with the fewest
    for i in sorted({x["row"] for x in todo}):
        mine = [x for x in todo if x["row"] == i]
        pick.append(max(mine, key=lambda x: kind(x)["free"]))
        pick.append(min(mine, key=lambda x: (kind(x)["free"], -sum(map(abs, x["new"])))))
    pick.sort(key=lambda x: -kind(x)["free"])
    chosen = []
    for x in pick:                                             # at most two per parent
        if used[x["row"]] < 2 and any(x["parent"]):
            used[x["row"]] += 1
            chosen.append(x)
    chosen = chosen[:5] + chosen[-5:]
    for x in chosen:
        t0, r = time.time(), rs[x["row"]]
        s = np.array(x["216 s"]) / 216
        par = stored(r)
        p, chi, new, _ = split(par, s)
        want = {k: p[k] / 3 + 2 * chi[k] / 3 + new[k] for k in {*p, *chi, *new}}
        parts, orb, spec = exact(par, s)
        got, zero = Counter(), (0,) * 14
        for (_, lefth), c in parts.items():
            for k, n in c.items():
                if k != zero:
                    got[k] += n if lefth else -n
        diff = {k: got[k] - want.get(k, 0) for k in {*got, *want}}
        diff = sum(abs(v) for v in diff.values() if abs(v) > 1e-4)
        fr = [np.array(z) for z in x["frame"]]
        v, ex = family(count(par, Counter({k: n for k, n in got.items() if n}), fr))
        gs = green_schwarz(orb, spec)
        row = {"parent": [r["case"], r["group"]], "216 s": x["216 s"], "parent net": x["parent"],
               "chi": x["chi"], "new sectors": x["new"], "predicted": x["quotient"], "engine": v,
               "other net content (engine)": ex, "sum of |differences| over all charges": diff,
               "N": str(fa.supersymmetries(orb, spec)), "Green-Schwarz": [str(z) for z in gs]}
        out.append(row)
        print(json.dumps(row), round(time.time() - t0), "s", flush=True)
        save("engine", out)


if __name__ == "__main__":
    {"geometry": geometry, "parents": parents, "predict": predict, "thirds": thirds, "model": model,
     "engine": engine}[sys.argv[1]]()
