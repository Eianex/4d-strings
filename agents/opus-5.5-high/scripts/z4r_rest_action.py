# ruff: noqa: B023, E501, E741, PLW0603
r"""Field action of a lattice symmetry with W -> -W that a model has but not by construction, and every gamma of order 4 built on it (task z4r-rest).

1. Linear map. For each symmetry (g; glue) of plane_exchange_test.Case.symmetries the Weyl element u is followed block by block (Lifts, follow, match:
   taken from e62f_set_halfturn.py, task e62f-set) and composed with the Weyl element of the gauge group that brings the dominant chamber back. The result
   f permutes the simple roots of the gauge group and is unique for the symmetry. The Standard Model frame is kept iff f fixes a, b, w and F.
2. Lift. V_P -> e(xi(P)) V_(P F) on the covariant lattice (a2cubed_28_z4r_symmetry.Lift), with the twisted ground states allowed to move (as in
   e62f_set_halfphase.py). An odd power is taken so that W has phase 1/2 and every cycle of fields has length 1, 2 or 4.
   Test: every exact cubic coefficient obeys lambda(g m) = phase lambda(m); two altered controls must fail.
3. gamma = g x (gauge rotation) x (sign of the sector) with gamma^4 = 1 on the fields. Where g moves a field the eigenvectors are used: a cycle of
   length l with phases e_1..e_l and charges c_1..c_l has eigenphases (sum e + theta(sum c)) / l + m / l. So gamma only sees the character theta on the
   lattice of the cycle sums. Phases of g^9 are used (same gamma, no factor 3). All solutions of the congruences mod 64 are listed.
   The rules by phase are necessary: what they forbid is forbidden at every order.
Run: python FILE KEY OUT.json [quartic]        KEY = 78:INDEX | key of the 91 | key of wide-2
"""

import itertools
import json
import os
import sys
import tempfile
import time
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import psutil

DATA = Path(__file__).resolve().parent.parent / "data"
CAP = float(os.environ.get("Z4R_CAP", "190"))
ME = psutil.Process()
M = 64


def guard():
    m = ME.memory_info().private / 2**20
    if m > CAP:
        raise MemoryError(f"{m:.0f} MB private")


def definition(key):
    """(fields, case, 432 h, 432 s) of a model of the three lists."""
    import a2cubed_check_models as cm
    import a2cubed_rules as ru
    import plane_exchange_all as pa

    if key.startswith("78:"):
        i = int(key[3:])
        good = {}
        for x in map(json.loads, open(DATA / "a2cubed_check.jsonl", encoding="utf8")):
            good[x["row"]] = [(m["order"], m["torsion"]) for m in x["models"]]
        m = json.load(open(DATA / "a2cubed_definitions.json", encoding="utf8"))["models"][i]
        o, t = good[i][0]
        return pa.build(str(DATA / "a2cubed_definitions.json"), i, o, t), str(m["case"]), m["432 h"], m["432 s"], (o, t)
    wide = json.load(open(DATA / "a2cubed_wide.json", encoding="utf8"))
    for i, m in enumerate(wide["models"]):
        if m["key"] == key:
            o, t = m["engine (order of planes, torsion)"]
            return pa.build(str(DATA / "a2cubed_wide.json"), i, o, t), str(m["case"]), m["432 h"], m["432 s"], (o, t)
    ms = json.load(open(DATA / "wide2.json", encoding="utf8"))["models"] + json.load(open(DATA / "z4r_rest_definitions.json", encoding="utf8"))["models"]
    m = dict(next(x for x in ms if x["key"] == key))
    m["case"] = str(m["case"])
    cases = {k: v | {"432 chi": v.get("432 chi", [0] * 22)} for k, v in wide["cases"].items()}
    with tempfile.TemporaryDirectory() as d:
        p = Path(d) / "defs.json"
        p.write_text(json.dumps({"cases": cases, "models": [m] * 21}), encoding="utf8")
        _, _, mod, fr = next(cm.models(str(p), 0, (m["order"],), (m["torsion"],), (0,)))
    return ru.Fields(0, mod, fr), m["case"], m["432 h"], m["432 s"], (m["order"], m["torsion"])


# ------------------------------------------------------------------ 1. linear map
class Lifts:
    """Weyl elements of the 22-dimensional lattice that commute with nu and act as the reflection in a projected root (from e62f_set_halfturn.py)."""

    def __init__(self, lat):
        import plane_exchange_test as pt

        self.lat, self.memo, z = lat, {}, []
        for i, k in enumerate(lat.kinds):
            r = np.zeros((len(pt.al.roots(k)), 22))
            r[:, lat.off[i] : lat.off[i + 1]] = pt.al.roots(k)
            z.append(r)
        self.r = np.concatenate(z)
        self.even = self.r + self.r @ lat.nu

    def of(self, v):
        g = self.lat.gram
        k = tuple(np.round(v / np.sqrt(v @ g @ v) * 1e6).astype(int).tolist())
        if k not in self.memo:
            n2 = np.einsum("ni,ij,nj->n", self.even, g, self.even)
            j = next(j for j in range(len(self.r)) if n2[j] > 1e-9 and np.abs(self.even[j] / np.sqrt(n2[j]) - v / np.sqrt(v @ g @ v)).max() < 1e-7)
            r, m = self.r[j], self.r[j] @ self.lat.nu
            ref = lambda x: np.eye(22) - 2 * np.outer(g @ x, x) / (x @ g @ x)  # noqa: E731
            d = round(float(r @ g @ m))
            self.memo[k] = ref(r) if d == 2 else ref(r) @ ref(m) if d == 0 else ref(r + m)
            assert np.abs(self.memo[k] @ self.lat.nu - self.lat.nu @ self.memo[k]).max() < 1e-9
        return self.memo[k]


def follow(L, b, h, s, basis):
    import plane_exchange_test as pt

    h, s, m = h.copy(), s.copy(), basis.copy()
    while True:
        t = h @ b.co.T
        lo, hi = np.flatnonzero(t < 0), np.flatnonzero(t > pt.U)
        if not len(lo) and not len(hi):
            return h, s, m
        j, k = (lo[0], 0) if len(lo) else (hi[0], pt.U)
        h = h - b.half((t[j] - k) * b.v[j])
        s = s - b.half((s @ b.co[j]) * b.v[j])
        m = m @ L.of(b.v[j].astype(float))


def match(L, b, one, two):
    import plane_exchange_test as pt

    def state(s):
        return pt.reduce_mod(pt.whole(3 * s / pt.U @ (3 * b.pin))[None], b.Q)[0].tobytes()

    h, s, m = one
    assert np.array_equal(h, two[0])
    t = h @ b.co.T
    wall, goal = np.flatnonzero((t == 0) | (t == pt.U)), state(two[1])
    todo, seen = [(s, m)], {state(s)}
    while todo:
        s, m = todo.pop(0)
        if state(s) == goal:
            return m
        for j in wall:
            x = s - b.half((s @ b.co[j]) * b.v[j])
            if (k := state(x)) not in seen:
                seen.add(k)
                todo.append((x, m @ L.of(b.v[j].astype(float))))
    raise AssertionError("not found")


def maps(fl, case_id, h432, s432):
    """One dict per symmetry: kind, glue, f (22 x 22, row vectors), frame kept, what moves."""
    import a2cubed_couplings as co
    import plane_exchange_test as pt

    case = pt.Case(pt.load_cases()[case_id])
    L = Lifts(case.lat)
    k = pt.U // 432
    h, s = np.array(h432) * k, np.array(s432) * k
    gram = fl.lat.gram
    roots = np.array(list(co.vectors(fl)), float) / 432
    fr = np.array(fl.fr, float)
    for seed in range(200):
        c0 = np.random.default_rng(seed).normal(size=22)
        if (fr[:3] @ gram @ c0 > 0).all():
            break
    pos = roots[roots @ gram @ c0 > 1e-9]
    rho = pos.sum(0) / 2
    out = []
    for kind, p, sg, a, e in case.symmetries(h432, s432):
        if kind[0] != "1":
            continue
        g = pt.matrix(case.lat, p, sg)
        tot = np.zeros((22, 22))
        for b in case.blocks:
            z = np.zeros(22, bool)
            z[[i for o in b.orb for i in range(case.lat.off[o], case.lat.off[o + 1])]] = True
            basis = np.diag(z.astype(float))
            one = follow(L, b, case.part(b, h @ g + case.hg[a]), case.part(b, s @ g + case.sg[e]), basis)
            two = follow(L, b, case.part(b, h), case.part(b, s), basis)
            tot += match(L, b, one, two) @ np.linalg.pinv(two[2])
        f = g @ tot
        keeps = all(np.abs(roots - x).max(1).min() < 1e-6 for x in roots @ f)
        x, w = rho @ f, np.eye(22)
        for _ in range(100000):
            t = pos @ gram @ x
            j = np.flatnonzero(t < -1e-9)
            if not len(j):
                break
            r = L.of(pos[j[0]])
            x, w = x @ r, w @ r
        f = f @ w
        dom = np.abs(rho @ f - rho).max() < 1e-6
        moved = [n for n, v in zip("abwF", fr, strict=True) if np.abs(v @ f - v).max() > 1e-6]
        y = fr[3] - (4 * fr[0] + 2 * fr[1]) / 3 - fr[2]
        out.append({"kind": kind, "glue": (a, e), "f": f, "roots kept": bool(keeps), "dominant": bool(dom), "frame kept": not moved and keeps and dom, "frame vectors moved": moved,
                    "Y kept": bool(np.abs(y @ f - y).max() < 1e-6), "roots moved": int((np.abs(roots @ f - roots).max(1) > 1e-6).sum())})
        guard()
    return out


# ------------------------------------------------------------------ 2. lift
def action(amp, F):
    """image, phase (picture -1), phase of W. From e62f_set_halfphase.py: the twisted ground states may move.
    Fields with the same lattice vector (copies) are matched in order, the k-th copy to the k-th copy: an assumption on the basis of the copies."""
    from a2cubed_28_z4r_symmetry import Lift

    g, al = Lift(amp, F), amp.al
    key, img, ph, grp, mine = {}, {}, {}, {}, {}
    for i, t in enumerate(al.tw):
        if not t:
            k = tuple(al.coef(al.vec(i)))
            grp.setdefault(k, []).append(i)
            mine[i] = k
            key.setdefault(k, (k, Fr(0)))
            key.setdefault(tuple(al.coef(al.vec(i)) @ al.NN), (k, al.eta(al.coef(al.vec(i)))))
    for i, t in enumerate(al.tw):
        if not t:
            k = al.coef(al.vec(i))
            j, e = key[tuple(k @ g.FF)]
            assert len(grp[j]) == len(grp[mine[i]]), "copies"
            img[i], ph[i] = grp[j][grp[mine[i]].index(i)], (g.xi(k) - e) % 1
    dq = g.xi(amp.Q[1][1]), g.xi(amp.Q[-1][1])
    assert dq[0] == dq[1], "supercharge phases"
    ket = {i: amp.tket(i, -1) for i in amp.T}
    b0 = al.b0 @ F
    at = {}
    for i, v in ket.items():
        mine[i] = tuple(np.round(v[0]).astype(int).tolist())
        at.setdefault(mine[i], []).append(i)
    rel = {}
    for i, (b, tp) in ket.items():
        n = al.sect(b)
        h = at[tuple(np.round(b @ F).astype(int).tolist())]
        assert len(h) == len(at[mine[i]]), "copies"
        img[i] = j = h[at[mine[i]].index(i)]
        rel[i] = (g.xi(n) + al.c(n @ g.FF, b0) + tp - ket[j][1]) % 1
    val = set()
    for a, b in itertools.product(amp.T, repeat=2):
        n = amp.section(amp.K0 - amp.tket(a, 1)[0] - ket[b][0])
        x, y = img[a], img[b]
        val.add((amp.kappa[a] - amp.kappa[x] + al.c(n, ket[b][0]) + ket[b][1] - al.c(n @ g.FF, ket[y][0]) - ket[y][1] - g.xi(n) - rel[a] - rel[b]) % 1)
    assert len(val) == 1, ("twisted two-point function", val)
    phi = val.pop() / 2
    for i in amp.T:
        ph[i] = (rel[i] + phi - dq[0]) % 1
    n = len(al.tw)
    out = [img[i] for i in range(n)]
    assert sorted(out) == list(range(n)), "the image is not a permutation"
    return out, [ph[i] for i in range(n)], (-2 * dq[0]) % 1, max(map(len, [*grp.values(), *at.values()]))


def power(img, ph, w, k):
    n = len(img)
    cur, tot = list(range(n)), [Fr(0)] * n
    for _ in range(k):
        tot = [tot[i] + ph[cur[i]] for i in range(n)]
        cur = [img[c] for c in cur]
    return cur, [t % 1 for t in tot], (k * w) % 1


def cycles(img):
    """For each field the tuple of its cycle, starting at its least member."""
    out = {}
    for i in range(len(img)):
        if i not in out:
            c, j = [i], img[i]
            while j != i:
                c.append(j)
                j = img[j]
            for x in c:
                out[x] = tuple(c)
    return [out[i] for i in range(len(img))]


def test(img, ph, w, coef):
    c, bad = Counter(), 0
    for m, z in coef.items():
        t = tuple(sorted(img[i] for i in m))
        d = float((sum(ph[i] for i in m) - w) % 1)
        z2 = coef.get(t)
        if z2 is None:
            c["image not in the list"] += 1
            continue
        good = abs(np.exp(2j * np.pi * d) * z2 - z) < 1e-6
        bad += not good
        c[("same monomial, " + ("allowed" if min(d, 1 - d) < 1e-9 else "forbidden") if t == m else "other monomial") + (", zero" if abs(z) < 1e-6 else ", not zero")] += 1
    return bad, dict(sorted(c.items()))


def checks(amp, fl, img, ph, w, quartic=False):
    import a2cubed_rules as ru

    al = amp.al
    c3 = {}
    for t in ru.cubic(fl):
        try:
            c3[tuple(sorted(t))] = complex(amp.cubic(t))
        except AssertionError:
            continue
    k = min(i for t in c3 for i in t)                        # a field that enters some cubic term
    ph2 = [(x + Fr(1, 2)) % 1 if i == k else x for i, x in enumerate(ph)]
    out = {"cubic": len(c3), "cubic violations": test(img, ph, w, c3)[0], "cubic kinds": test(img, ph, w, c3)[1],
           "control W + 1/2: violations": test(img, ph, (w + Fr(1, 2)) % 1, c3)[0], "control one field changed: violations": test(img, ph2, w, c3)[0]}
    if quartic:
        import mpmath as mp
        from higher_couplings_run import allowed

        s, c4, qs = mp.mpf("1e-10"), {}, allowed(fl, 4)
        for q in qs:
            tw = [i for i in q if al.tw[i]]
            ev = [i for i in q if not al.tw[i]]
            if len(tw) == 4:
                continue
            z, _ = amp.quartic((*tw, *ev) if tw else q, s, s * 7 / 10)
            c4[tuple(q)] = complex(z) / 2 / np.pi
            guard()
        out |= {"quartic allowed": len(qs), "quartic with 0 or 2 twist fields": len(c4), "quartic violations": test(img, ph, w, c4)[0], "quartic kinds": test(img, ph, w, c4)[1],
                "quartic control W + 1/2: violations": test(img, ph, (w + Fr(1, 2)) % 1, c4)[0], "quartic control one field changed: violations": test(img, ph2, w, c4)[0]}
    return out


# ------------------------------------------------------------------ 3. all gamma of order 4
def solve64(c, rhs):
    """All v with c v = rhs mod 64: (v0, generators) or None. Elimination with the pivot of least 2-adic valuation."""
    n = c.shape[1]
    a = np.hstack([c % M, (rhs % M)[:, None]]).astype(np.int64)
    val = lambda x: np.where(x % M == 0, 6, np.log2(np.bitwise_and(x % M, -(x % M)).clip(1)).astype(int))  # noqa: E731
    perm, piv, r = list(range(n)), [], 0
    while r < min(len(a), n):
        v = val(a[r:, r:n])
        k = int(v.min())
        if k >= 6:
            break
        i, j = np.argwhere(v == k)[0]
        a[[r, r + i]] = a[[r + i, r]]
        a[:, [r, r + j]] = a[:, [r + j, r]]
        perm[r], perm[r + j] = perm[r + j], perm[r]
        a[r] = a[r] * pow(int(a[r, r] >> k), -1, M) % M
        f = a[r + 1 :, r] >> k
        a[r + 1 :] = (a[r + 1 :] - f[:, None] * a[r][None]) % M
        piv.append(k)
        r += 1
    if (a[r:, n] % M).any():
        return None

    def back(z, rhs):
        for t in reversed(range(r)):
            x = int(rhs[t] - a[t, t + 1 : n] @ z[t + 1 :]) % M
            if x % (1 << piv[t]):
                return None
            z[t] = (z[t] + (x >> piv[t])) % M
        return z

    z0 = back(np.zeros(n, np.int64), a[:, n])
    if z0 is None:
        return None
    def hom(z, start):
        for t in reversed(range(start)):
            x = int(-a[t, t + 1 : n] @ z[t + 1 :]) % M
            assert not x % (1 << piv[t])
            z[t] = x >> piv[t]
        return z

    gens = []
    for j in range(n):
        if j >= r or piv[j]:
            z = np.zeros(n, np.int64)
            z[j] = 1 if j >= r else M >> piv[j]
            gens.append(hom(z, min(j, r)))
    un = lambda z: np.array([z[perm.index(i)] for i in range(n)], np.int64)  # noqa: E731
    return un(z0), [un(z) for z in gens]


class Labels:
    """Characters of the lattice of cycle sums, modulo the Standard Model roots, and the sign of the sector."""

    def __init__(self, fl, img, ph):
        import a2cubed_lattices as al
        import plane_exchange_vacuum as pv

        old = pv.Labels(SimpleNamespace(fl=fl, eta=[0] * len(fl.f)))
        self.at, self.lab, self.fl = old.at, old.lab, fl
        self.cyc = cyc = cycles(img)
        self.len = ln = np.array([len(c) for c in cyc])
        assert set(ln.tolist()) <= {1, 2, 4}, Counter(ln.tolist())
        q = np.array([f.charge for f in fl.f], dtype=np.int64)
        assert all(fl.f[i].lab == fl.f[j].lab and fl.f[i].n[0] == fl.f[j].n[0] for i, c in enumerate(cyc) for j in c)
        csum = np.array([q[list(c)].sum(0) for c in cyc])
        sm = np.round(np.array(fl.fr[:3]) * 432).astype(np.int64)
        base = al.lattice_basis(np.vstack([csum, sm]))
        pin = np.linalg.pinv(base.astype(float))
        c, s = np.round(csum @ pin).astype(np.int64), np.round(sm @ pin).astype(np.int64)
        assert np.array_equal(c @ base, csum) and np.array_equal(s @ base, sm)
        self.coef = np.column_stack([c, 32 * ln * np.array([f.n[0] for f in fl.f])])
        e = [9 * M * sum((ph[j] for j in cy), Fr(0)) for cy in cyc]
        assert all(x.denominator == 1 for x in e), "phases finer than 1/64 after the ninth power"
        self.a = np.array([int(x) % (M * 4) for x in e], np.int64)
        self.d = 16 * ln
        k = 4 // ln
        rows = np.vstack([self.coef * k[:, None], np.column_stack([s, np.zeros(3, np.int64)])])
        self.sol = solve64(rows, np.concatenate([-self.a * k, np.zeros(3, np.int64)]))
        self.pos = np.array([cy.index(i) for i, cy in enumerate(cyc)])

    def scan(self):
        """(base, generators): phases mod 4 of every field (eigenvectors of the cycles); generators independent modulo the relabelling inside a cycle."""
        if self.sol is None:
            return None
        v0, gens = self.sol
        k = 4 // self.len
        t = (self.a + self.coef @ v0) % M
        assert not (t % self.d).any()
        base = (t // self.d % k + self.pos * k) % 4
        scale = 16 * self.len

        def inside(g):
            rows = np.column_stack(group).astype(np.int64) * scale[:, None] if group else np.zeros((len(base), 1), np.int64)
            return solve64(rows, g.astype(np.int64) * scale) is not None

        group, self.order = [], []                            # every element once: sum of k_j g_j with k_j < order_j
        for v in gens:
            t = (self.coef @ v) % M
            assert not (t % self.d).any()
            g = (t // self.d % k).astype(np.int8)
            o = next(o for o in (1, 2, 4) if inside(o * g))
            if o > 1:
                group.append(g)
                self.order.append(o)
        return base.astype(np.int8), group


TRANS = ([[0, 1], [1, 0]], [[-1, -1], [0, 1]], [[1, 0], [-1, -1]])
BAD4 = {"udd", "QLd", "LLe", "L H_u", "mu"}


class Study:
    """plane_exchange_flat.Study with the cycles: D = 0 with the mean charge of a cycle; a matrix entry is allowed if the phases add up to 2 and some choice of
    members of the cycles passes the exact labels with the vevs (both members of a cycle with a vev are on). Optimistic where cycles enter."""

    def __init__(self, fl, lb):
        import plane_exchange_flat as pf

        self.fl, self.lb = fl, lb
        self.ev = pf.Study(SimpleNamespace(fl=fl, eta=[0] * len(fl.f)), lb)
        self.qm = self.ev.q.copy()
        for i, c in enumerate(lb.cyc):
            if len(c) > 1:
                self.ev.q[i] = sum(self.qm[j] for j in c)

    def best(self, y):
        import plane_exchange_flat as pf
        from plane_exchange_vacuum import ONE, E, L, Q, bar

        ev, lb, fl = self.ev, self.lb, self.fl
        f = ev.flat(y)
        out = {k: f[k] for k in ("Cartan D = 0", "neutral singlets of phase 0, 2")}
        if not f["Cartan D = 0"]:
            return out
        on = [int(i) for i in f["|v|^2"]]
        mem = sorted({j for i in on for j in lb.cyc[i]})
        out["vevs on"] = len(on)
        out["vevs in a cycle"] = sum(len(lb.cyc[i]) > 1 for i in on)
        out["only Y left"] = int(np.linalg.matrix_rank(np.array(self.qm[mem], float), tol=1e-6)) == fl.lat.r - 4
        full = ev.full
        g, cone, memo, w = full.group(mem), full.cone(mem), {}, np.array(pf.W)
        w[-1] = 0                                             # the phase under gamma is tested apart: the labels carry no eta here

        def ok(*idx):
            if sum(int(y[i]) for i in idx) % 4 != 2:
                return False
            for ch in itertools.product(*(lb.cyc[i] for i in idx)):
                t = w - sum(full.lab[i] for i in ch)
                k = t.tobytes()
                if k not in memo:
                    memo[k] = pf.inside(g, t) and pf.lp(cone, t)
                if memo[k]:
                    return True
            return False

        at, left = lb.at, []
        for k in sorted(at):
            if min(k[:3]) < 0 or k == ONE or bar(k) not in at or k > bar(k):
                continue
            conj = [i for i, x in enumerate(fl.f) if x.lab == tuple(-v for v in k)]
            m = [[ok(i, j) for j in conj] for i in at[k]]
            want = len(at[k]) if bar(k) == k else min(len(at[k]), len(conj)) - (k == L)
            left += [f"{want - pf.rank(m)} x {k}"] if pf.rank(m) != want else []
        two = [i for i in at[ONE] if y[i] == 2]
        phs = ev.phases(y)["phases Q, u, d, L, e, H_u, H_d"]
        hu, hd = phs[5], phs[6]
        um = [i for i, x in enumerate(fl.f) if x.lab == (0, -1, 0, -4)]
        up, down, lep = [], [], []
        for h, x in enumerate(fl.f):
            if x.lab == (0, 0, -1, 3) and y[h] == hu:
                up.append(pf.rank([[ok(i, j, h) for j in um] for i in at[Q]]))
            if x.lab == (0, 0, -1, -3) and y[h] == hd:
                down.append(pf.rank([[ok(i, j, h) for j in ev.dweight(i)] for i in at[Q]]))
                lep.append(pf.rank([[ok(i, j, h) for j in at[E]] for i in at[L]]))
        return out | {"massless pairs": left, "up rank": max(up, default=0), "down rank": max(down, default=0), "lepton rank": max(lep, default=0), "F equations with an allowed term": sum(ok(i) for i in two)}


def stream(lb, base, group, table, visit):
    """plane_exchange_vacuum.sweep, unchanged in its filters, calling visit(y) for every gamma that passes instead of keeping them all."""
    from plane_exchange_vacuum import DC, HU, ONE, UC, E, L, Q, bar, counts, light, matching

    at = lb.at
    half = len(group) // 2
    a, b = table(group[:half]), table(group[half:])
    b = (b + base) % 4
    q0 = at[Q][0]
    need = [k for k in (Q, UC, DC, E) if k in at]
    neg = [2, 1, 0, 3]
    real = [at[k] for k in ((1, 1, 0, 0), (0, 0, 2, 0)) if k in at]
    other = [k for k in at if min(k[:3]) >= 0 and k not in (Q, UC, DC, L, HU, E, ONE, (1, 1, 0, 0), (0, 0, 2, 0)) and bar(k) not in (Q, UC, DC, E)]
    other = [k for k in other if k <= bar(k) and bar(k) in at]
    stat = Counter()
    for v in a:
        x = b[(b[:, q0] + v[q0]) % 4 == 0]
        x = (x + v) % 4
        stat["all"] += len(x)
        ok = np.ones(len(x), bool)
        for k in need:
            m = counts(x[:, at[k]])
            if bar(k) in at:
                m = m - counts(x[:, at[bar(k)]])[:, neg]
            ok &= (m >= 0).all(1)
        x = x[ok]
        stat["Q, u, d, e pairs"] += len(x)
        for i in real:
            m = counts(x[:, i])
            x = x[m[:, 0] == m[:, 2]]
        for k in other:
            m = counts(x[:, at[k]]) - counts(x[:, at[bar(k)]])[:, neg]
            x = x[(m == 0).all(1)]
        stat["real and other"] += len(x)
        m = counts(x[:, at[L]]) - counts(x[:, at[HU]])[:, neg]
        stat["all doublet pairs, mu allowed"] += int((m >= 0).all(1).sum())
        one = ((m < 0).sum(1) == 1) & (m.min(1, initial=0) == -1)
        x, m = x[one], m[one]
        stat["one H_u protected"] += len(x)
        for y, z in zip(x, m, strict=True):
            c = int(np.argmin(z))
            hu = (2 - c) % 4
            low = [i for i in range(4) for _ in range(max(0, z[i]))]
            u = matching(y[at[Q]].tolist(), y[at[UC]].tolist(), 2 - hu)
            d = light(y, at, DC, neg)
            e = light(y, at, E, neg)
            best = max((min(u, 3), matching(y[at[Q]].tolist(), d, 2 - h) + matching([t for i, t in enumerate(low) if i != low.index(h)], e, 2 - h), h) for h in set(low))
            if best[0] >= 1 and best[1] == 6:
                visit(y)
        guard()
    return stat


def sweep(fl, img, ph, top=6):
    import plane_exchange_vacuum as pv

    lb = Labels(fl, img, ph)
    ln = Counter(lb.len.tolist())
    rec = {"fields": len(fl.f), "fields in cycles of length 2, 4": [ln[2], ln[4]], "neutral singlets in cycles": sum(lb.len[i] > 1 for i in lb.at[pv.ONE])}
    r = lb.scan()
    if r is None:
        return rec | {"gamma that pass": 0, "note": "no gamma with gamma^4 = 1 on the fields"}, lb, None
    base, group = r
    order = lb.order
    rec["generators"], rec["orders of the generators"] = len(group), dict(Counter(order))

    def table(gs):
        t = np.zeros((1, len(base)), np.int8)
        for g in gs:
            o = order[next(i for i, x in enumerate(group) if x is g)]
            t = np.concatenate([(t + k * g) % 4 for k in range(o)]).astype(np.int8)
        return t

    st = Study(fl, lb)
    kinds, sets, lost = Counter(), {}, Counter()

    def visit(y):
        a = st.ev.phases(y)
        op = set(a["allowed by phase"])
        cls = "clean" if not op & {*BAD4, "QQQL", "uude"} else ("dim 4" if op & BAD4 else "dim 5")
        up = a["up rank by phase"]
        kinds[cls, up] += 1
        k = (cls != "clean" or up < 3, bool(op & BAD4), up < 3, len(op & {"QQQL", "uude"}), len(op), -up, cls, tuple(a["allowed by phase"]), hash(tuple(i for i in lb.at[pv.ONE] if y[i] == 0)))
        if k in sets:
            sets[k][1] += 1
        elif len(sets) < 20000 or cls != "dim 4":
            sets[k] = [y.copy(), 1]
        else:
            lost[cls] += 1

    stat = stream(lb, base, group, table, visit)
    guard()
    rec["sweep"] = {k: v for k, v in stat.items() if not k.startswith("ranks")}
    rec["gamma that pass"] = sum(kinds.values())
    rec["class, up rank by phase"] = {f"{k[0]}, {k[1]}": v for k, v in sorted(kinds.items())}
    rec["dim 5 with up rank 3"] = sum(v for (c, u), v in kinds.items() if c == "dim 5" and u >= 3)
    rec["clean with up rank 3"] = sum(v for (c, u), v in kinds.items() if c == "clean" and u >= 3)
    rec["distinct (class, operators, up rank, vevs) among the passing gamma"] = len(sets) + sum(lost.values())
    sets = dict(sorted(sets.items(), key=lambda t: t[0][:6]))
    best = []
    t0 = time.time()
    for (*_r, up, cls, op, _s), (y, number) in sets.items():
        if len(best) >= int(os.environ.get("Z4R_TOP", top)) or time.time() - t0 > float(os.environ.get("Z4R_BEST_SECONDS", "300")):
            break
        try:
            b = st.best(y)
        except Exception as err:  # noqa: BLE001
            b = {"failed": repr(err)[:200]}
        best.append({"class": cls, "allowed by phase": list(op), "up rank by phase": -up, "number of gamma": number, "phases Q, u, d, L, e, H_u, H_d": st.ev.phases(y)["phases Q, u, d, L, e, H_u, H_d"], "gamma": y.tolist()} | b)
        guard()
    rec["best"] = best
    return rec, lb, (base, group)


def same_coset(lb, coset, lb2):
    """Do two actions with the same permutation of the fields give the same set of gamma?"""
    r2 = lb2.scan()
    if coset is None or r2 is None:
        return coset is None and r2 is None
    base, group = coset
    k = 16 * lb.len
    rows = (np.column_stack(group).astype(np.int64) if group else np.zeros((len(base), 1), np.int64)) * k[:, None]
    return solve64(rows, (r2[0].astype(np.int64) - base) % 4 * k) is not None


def main(key, out, quartic=""):
    import a2cubed_rules as ru  # noqa: F401
    import z4r_e16b_phases as zp
    from a2cubed_28_z4r_symmetry import setup
    from higher_couplings_algebra import DIM

    t0 = time.time()
    fl, case, h, s, ot = definition(key)
    rec = {"key": key, "case": case, "order, torsion": list(ot), "fields": len(fl.f)}

    def save():
        rec["seconds"] = round(time.time() - t0)
        rec["peak MB"] = round(ME.memory_info().peak_pagefile / 2**20)
        json.dump(rec, open(out, "w", encoding="utf8"), default=int)

    ms = maps(fl, case, h, s)
    rec["symmetries"] = [{k: v for k, v in m.items() if k != "f"} for m in ms]
    print(key, "case", case, "fields", len(fl.f), "| symmetries:", [(m["kind"], m["glue"], "frame kept" if m["frame kept"] else f"moves {m['frame vectors moved']}", "Y kept" if m["Y kept"] else "Y moved") for m in ms], f"{time.time() - t0:.0f} s", flush=True)
    save()
    good = [m for m in ms if m["frame kept"] or quartic]
    if not good:
        rec["verdict"] = "not conservable by a Standard Model vacuum: no symmetry fixes the frame" if ms else "no symmetry found"
        save()
        return
    d = zp.export(fl)
    print("   memory before the amplitude", round(ME.memory_info().private / 2**20), "MB", flush=True)
    amp = setup(d)
    print("   memory after", round(ME.memory_info().private / 2**20), "MB", flush=True)
    acts, seen = [], {}
    rec["actions"] = acts
    for m in good:
        a = {"kind": m["kind"], "glue": m["glue"]}
        acts.append(a)
        minus = [i for i, c in enumerate(m["kind"][1:]) if c == "-"]
        fs = []
        for ch in itertools.product(range(3), repeat=len(minus)):   # a half turn is a transposition of the three roots of the supercurrent of the plane
            F = np.eye(DIM)
            F[:22, :22] = m["f"]
            for i, c in zip(minus, ch, strict=True):
                F[22 + 2 * i : 24 + 2 * i, 22 + 2 * i : 24 + 2 * i] = TRANS[c]
            if all(amp.al.inside(v) for v in amp.al.b @ F):
                fs.append((ch, F))
        a["right transpositions that keep the lattice"] = [list(ch) for ch, _ in fs]
        got = None
        for ch, F in fs:
            try:
                got = action(amp, F)
                a["right transposition used"] = list(ch)
                break
            except (AssertionError, KeyError, StopIteration) as err:
                a["lift"] = "none: " + repr(err)[:200]
        if got is None:
            a.setdefault("lift", "none: no right transposition keeps the lattice")
            print("  ", m["kind"], m["glue"], a["lift"], flush=True)
            continue
        img, ph, w, a["largest number of copies of one lattice vector"] = got
        a["W phase of the lift"] = str(w)
        if w.denominator == 6:
            img, ph, w = power(img, ph, w, 3)
        n = int(np.lcm.reduce([len(c) for c in cycles(img)]))
        while n % 2 == 0:
            n //= 2
        if n > 1:
            img, ph, w = power(img, ph, w, n)
        a["W phase used"] = str(w)
        a["cycle lengths"] = dict(Counter(len(c) for c in cycles(img)))
        if w != Fr(1, 2):
            a["lift"] = "W phase is not 1/2"
            continue
        a |= checks(amp, fl, img, ph, w, bool(quartic))
        a["lift"] = "passes" if not a["cubic violations"] and a["control W + 1/2: violations"] and a["control one field changed: violations"] else "FAILS the cubic test"
        print("  ", m["kind"], m["glue"], {k: v for k, v in a.items() if k not in ("kind", "glue")}, f"{time.time() - t0:.0f} s", flush=True)
        save()
        if a["lift"] != "passes" or quartic:
            continue
        sw = {i for i, c in enumerate(cycles(img)) if len(c) > 1}
        try:
            eta = zp.aligned(list(ph), fl, d["f"], sw)
        except (AssertionError, np.linalg.LinAlgError) as err:
            a["sweep"] = "not done: no Cartan alignment " + repr(err)[:120]
            continue
        k = tuple(img)
        if k in seen:
            name, lb0, coset = seen[k]
            try:
                if same_coset(lb0, coset, Labels(fl, img, eta)):
                    a["sweep"] = f"same set of gamma as {name}"
                    continue
            except AssertionError:
                pass
        try:
            r, lb, coset = sweep(fl, img, eta)
        except AssertionError as err:
            a["sweep"] = "not done: " + repr(err)[:200]
            continue
        seen.setdefault(k, (f"{m['kind']} {m['glue']}", lb, coset))
        a["sweep"] = r
        a["image"], a["eta"] = img, [str(x) for x in eta]
        print("     sweep:", {k: v for k, v in r.items() if k != "best"}, flush=True)
        for b in r.get("best", [])[:3]:
            print("     best:", {k: v for k, v in b.items() if k != "gamma"}, flush=True)
        save()
    save()
    print("done", f"{time.time() - t0:.0f} s", rec["peak MB"], "MB", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
