# ruff: noqa: E501
r"""Massless chiral multiplets of the a2cubed models with every label the selection rules use
(a2cubed-rank).

Needs a2cubed_check_{left,engine,models}.py of branch local-a2cubed-check on the path (not copied
here).
Per multiplet: sector (theta, phi), 6 r_B, right momentum P_R, SM labels, hidden weights, U(1)
charges and,
for even theta-sectors, the part of (P_L; P_R) that the involution N reverses (a state is the
orbit {P, N P}).

Selection rules of a term with n fields (all necessary, none sufficient):
  S  sectors add up to (0 mod 6, 0 mod 3)
  G  gauge charges add up to zero; hidden groups through their invariant tensors
  R  sum r_B = -(1, 1, 1) - m, m_i >= 0 (then sum m_i = n - 3 by itself)
  P  sum P_R + (m_i roots of plane i, all from the same three) = 0. Planes 1, 2 : -(a1, a2,
  -a1-a2), plane 3 the
     opposite: dX_i is a sum of three currents e^{i a X}, and psi_i dX_i must be invariant under
     theta and phi. In
     planes 1, 2 only x1 + x2 is conserved when a field sits in an odd theta-sector.
  N  no field in an odd theta-sector: the reversed parts add up to zero too, one free sign per
  field.
"""

import itertools
from collections import Counter, defaultdict

import a2cubed_check_engine as en
import a2cubed_check_models as cm
import numpy as np

UR = 72  # units of P_R
G18 = en.G18


def states(mod, g):
    """Left-handed massless states {(6 r, P_R even, odd label): {q: [odd P_L, ...]}} of one sector."""
    lat, u, odd = mod.lat, mod.shift(g), g[0] % 2
    rs = [x for x in mod.right_states(g, 0.0) if abs(x[2][0] + 0.5) < 1e-6]
    top = 2.0 - (lat.n / 8 if odd else 0)
    if not rs or top < -en.EPS:
        return []
    pl = lat.projected(u[:22], top) if odd else lat.dual(u[:22], top)
    lev = (top - np.einsum("ni,ij,nj->n", pl, lat.gram, pl)) / 2
    f = 2 if odd else 1
    ok = np.abs(f * lev - np.round(f * lev)) < 1e-5
    pl, lev = pl[ok], np.round(f * lev[ok]) / f
    keep = [2] if odd and mod.nr else None
    groups = defaultdict(list)
    for i, x in enumerate(mod.label(pl - u[:22], keep) if len(pl) else []):
        groups[x].append(i)
    fixed = np.abs(pl @ lat.nu - pl).max(1) < en.EPS if len(pl) else np.zeros(0)
    even = pl @ lat.proj
    q = en.ints(even * en.U, 1e-3)
    o = en.ints((pl - even) * en.U, 1e-3)
    n, r0, acc = lat.n, lat.r, defaultdict(complex)
    for t, pr, r in rs:
        rkey = tuple(en.ints(6 * r).tolist())
        fr = np.abs(pr @ mod.sig - pr).max() < en.EPS
        pre = en.ints(UR * (pr + pr @ mod.sig) / 2, 1e-3)
        pro = tuple(en.ints(UR * (pr - pr @ mod.sig) / 2, 1e-3).tolist())
        labels = [(t[2],)] if keep else [lb for lb, cs in mod.right["glue"].items() if t in cs]
        for idx in (groups[lb] for lb in labels if lb in groups):
            p = np.hstack([pl[idx], np.tile(np.concatenate([pr, r]), (len(idx), 1))])
            lv = lev[idx]
            one = lv == 1
            if odd:
                w = mod.d * np.where(lv == 0, 1, np.where(one, n * (n + 1) // 2 + r0, n))
                w = {0: w, 1: w}
            else:
                w = {0: np.where(one, 22, 1), 1: np.where(one, r0 - n, 1) * fixed[idx] * fr}
            tot = np.zeros(len(idx), complex)
            for h in G18:
                tot += np.exp(2j * np.pi * (mod.base(g, h, p, lv) + mod.c[g, h])) / 18 * w[h[0] % 2]
            for i, a in zip(idx, tot, strict=True):
                x = (*o[i].tolist(), *pro)
                if next((v for v in (*pro, *o[i].tolist()) if v), 0) < 0:
                    x = tuple(-v for v in x)
                acc[rkey, tuple(pre.tolist()), tuple(q[i].tolist()), x] += a
    out = []
    for k, v in acc.items():
        m = round(v.real)
        assert abs(v - m) < 1e-4 and m >= 0, ("orbit multiplicity", g, v)
        if m:
            out.append((*k, m))
    return out


class Factor:
    """A simple hidden factor: simple roots (integers over U) and weights / raising matrices of its irreps."""

    def __init__(self, simple, lat):
        self.s, self.rank = np.array(simple), len(simple)
        self.nrm = np.einsum("ni,ij,nj->n", self.s, lat.gram, self.s)
        self.cart = np.round(2 * lat.ip(self.s, self.s) / self.nrm).astype(int)
        self.level = round(2 * en.U**2 / float(self.nrm.max()))
        self.memo = {}

    def irrep(self, lab):
        """(weights as Dynkin labels, simple roots taken off, raising matrices of the simple roots)."""
        if lab in self.memo:
            return self.memo[lab]
        if self.rank == 1:
            t = lab[0]
            w = [((t - 2 * k,), (k,)) for k in range(t + 1)]
            e = np.zeros((t + 1, t + 1))
            for k in range(t):
                e[k, k + 1] = ((k + 1) * (t - k)) ** 0.5
            self.memo[lab] = w, [e]
            return self.memo[lab]
        if sum(lab) > 1:
            self.memo[lab] = self.big(lab)
            return self.memo[lab]
        w, at = [(lab, (0,) * self.rank)], {lab: 0}
        lines = []
        for x, k in w:
            for i in range(self.rank):
                assert x[i] in (-1, 0, 1), f"irrep {lab} is not minuscule"
                if x[i] == 1:
                    y = tuple(int(a - b) for a, b in zip(x, self.cart[i], strict=True))
                    if y not in at:
                        at[y] = len(w)
                        w.append((y, tuple(a + (i == j) for j, a in enumerate(k))))
                    lines.append((i, at[x], at[y]))
        e = [np.zeros((len(w), len(w))) for _ in range(self.rank)]
        for i, a, b in lines:
            e[i][a, b] = 1
        for i in range(self.rank):
            for j in range(self.rank):
                c = e[i] @ e[j].T - e[j].T @ e[i]
                want = np.diag([x[i] for x, _ in w]) if i == j else 0
                assert np.abs(c - want).max() < 1e-9
        self.memo[lab] = w, e
        return self.memo[lab]

    def big(self, lab):
        """Irrep as the submodule of a product of fundamentals generated by its highest weight vector."""
        fund = [i for i, n in enumerate(lab) for _ in range(n)]
        reps = [self.irrep(tuple(int(i == j) for j in range(self.rank))) for i in fund]
        dims = [len(w) for w, _ in reps]
        f = []
        for s in range(self.rank):
            tot = 0
            for i in range(len(reps)):
                m = np.eye(1)
                for j, r in enumerate(reps):
                    m = np.kron(m, r[1][s].T if i == j else np.eye(dims[j]))
                tot = tot + m
            f.append(tot)
        v = np.zeros(int(np.prod(dims)))
        v[0] = 1.0
        base, lev, i = [v], [(0,) * self.rank], 0
        while i < len(base):
            for s in range(self.rank):
                x = f[s] @ base[i]
                for b in base:
                    x = x - (b @ x) * b
                if np.linalg.norm(x) > 1e-9:
                    base.append(x / np.linalg.norm(x))
                    lev.append(tuple(a + (s == j) for j, a in enumerate(lev[i])))
            i += 1
        b = np.array(base)
        w = [(tuple(int(t) for t in np.array(lab) - np.array(k) @ self.cart), k) for k in lev]
        return w, [b @ m.T @ b.T for m in f]


def simple_roots(roots, lat):
    v = np.random.default_rng(1).normal(size=22)
    pos = [r for r in roots if lat.ip(r, v) > 0]
    have = {tuple(r) for r in pos}
    return [r for r in pos if not any(tuple(np.subtract(r, s)) in have for s in pos)]


class Fields:
    """All multiplets. Arrays per component live in `comp`: (multiplet, hidden weight index)."""

    def __init__(self, mod, fr, name=""):
        self.mod, self.fr, self.name = mod, fr, name
        self.spec = sp = cm.Spectrum(mod)
        lat = self.lat = mod.lat
        a, b, w, f = fr
        self.y = f - (4 * a + 2 * b) / 3 - w
        self.sm = np.round(np.array([a, b, w]) * en.U).astype(int)
        roots = [np.array(q) for q in sp.gauge if any(q)]
        x = np.array(roots, float) / en.U
        touch = np.abs(lat.ip(x, np.array([a, b, w, self.y]))).max(1) > 1e-6
        self.extra_vectors = int(touch.sum()) - 8
        self.roots = np.array(roots)
        # factors that commute with SU(3) x SU(2): the hidden ones and those that contain part of Y (their irreps mix
        # Standard Model types, so every component has its own type)
        inside = np.abs(lat.ip(x, np.array([a, b, w]))).max(1) > 1e-6
        hid = [r for r, t in zip(roots, inside, strict=True) if not t]
        self.factors, left = [], simple_roots(hid, lat) if hid else []
        while left:
            grp = [left.pop()]
            for r in grp:
                near = [i for i, s in enumerate(left) if abs(lat.ip(r, s)) > 1e-3]
                grp += [left[i] for i in near]
                left = [s for i, s in enumerate(left) if i not in near]
            self.factors.append(Factor(grp, lat))
        self.rank = sp.gauge[(0,) * 22]
        self.t = sum(n * np.array(q, dtype=object) for q, n in sp.chiral.items())
        self.build()

    def build(self):
        lat, sp = self.lat, self.spec
        simple = np.vstack([self.sm, *(f.s for f in self.factors)])
        nrm = np.einsum("ni,ij,nj->n", simple, lat.gram, simple)
        rng = np.random.default_rng(3)
        # a functional positive on all simple roots
        gm = lat.ip(simple, simple)
        rho = np.linalg.solve(gm, nrm * (1 + 0.1 * rng.random(len(simple)))) @ simple
        self.mult, seen = [], Counter()
        for g in G18:
            grp = defaultdict(lambda: defaultdict(list))
            for r, pre, q, o, m in states(self.mod, g):
                if g == (0, 0) and r == (-3, -3, -3, -3):
                    seen[q] += m
                    continue
                grp[r, pre, tuple(abs(v) for v in o[22:])][q] += [o] * m
            for (r, pre, _), st in sorted(grp.items()):
                raw = Counter({q: len(v) for q, v in st.items()})
                while raw:
                    top = max(raw, key=lambda q: (round(float(lat.ip(np.array(q), rho)), 5), q))
                    n = raw[top]
                    lab = 2 * lat.ip(np.array(top), simple) / nrm
                    li = np.round(lab).astype(int)
                    assert np.abs(lab - li).max() < 1e-6 and li.min() >= 0, (g, lab)
                    self.peel(raw, st, top, n, tuple(li.tolist()), g, r, pre)
        assert seen == sp.gauge, "gauginos"
        assert sum(m["dim"] for m in self.mult) == sum(sp.chiral.values())
        q = [m for m in self.mult if m["sm"][:3] == (0, 1, 1)]
        nq = sum(
            m["hdim"] for m in q if m["sm"][3] == 1
        )  # Q is neutral under every factor with part of Y
        flip = nq < sum(m["hdim"] for m in self.mult if m["sm"] == (1, 0, 1, -1))
        self.flip = flip
        for m in self.mult:  # names in the convention Q = (3, 2)_{1/6}
            p, k, t, _ = m["sm"]
            ys = [round(6 * float(lat.ip(h / en.U, self.y))) for h in m["high"]]
            m["types"] = [(k, p, t, -y) if flip else (p, k, t, y) for y in ys]

    def peel(self, raw, st, top, n, lab, g, r, pre):
        q0 = np.array(top)
        sm3, rest, hw = lab[:3], lab[3:], []
        labs = []
        for f in self.factors:
            labs.append(tuple(rest[: f.rank]))
            hw.append(f.irrep(labs[-1])[0])
            rest = rest[f.rank :]
        a, b, w = self.sm
        l1, l2, t = sm3
        hidden = [
            q0
            - sum(
                (np.array(x[1]) @ f.s for x, f in zip(c, self.factors, strict=True)),
                np.zeros(22, int),
            )
            for c in itertools.product(*hw)
        ]
        smw = Counter()
        for (m1, m2, m3), c in cm.character(l1, l2, t).items():
            d1, d2 = l1 - m1, l2 - m2
            smw[(2 * d1 + d2) // 3, (d1 + 2 * d2) // 3, (t - m3) // 2] += c
        for h in hidden:
            for (x, y, z), c in smw.items():
                k = tuple((h - x * a - y * b - z * w).tolist())
                raw[k] -= n * c
                assert raw[k] >= 0, "not a sum of representations"
                if not raw[k]:
                    del raw[k]
        perp6 = 6 * q0 - 2 * (2 * l1 + l2) * a - 2 * (l1 + 2 * l2) * b - 3 * t * w
        yy = 6 * float(self.lat.ip(q0 / en.U, self.y))
        assert abs(yy - round(yy)) < 1e-4
        low = q0 - (l1 + l2) * (a + b) - t * w
        for _ in range(n):
            self.mult.append(
                {
                    "id": len(self.mult),
                    "g": g,
                    "rF": r,
                    "rB": tuple(x - 3 for x in r[1:]),
                    "PR": pre,
                    "sm": (*sm3, round(yy)),
                    "hid": tuple(labs),
                    "hdim": len(hidden),
                    "dim": len(hidden) * sum(smw.values()),
                    "perp": np.array([perp6 + 6 * (h - q0) for h in hidden]),
                    "high": np.array(hidden),
                    "low": np.array([low + h - q0 for h in hidden]),
                    "odd": st,
                    "smw": list(smw),
                }
            )

    # ---------------------------------------------------------------- content
    def content(self):
        c = Counter()
        for m in self.mult:
            c.update(m["types"])
        return c

    # ---------------------------------------------------------------- rules
    def rule_srp(self, ids):
        """Rules S, R, P for the multiplets `ids` (with repetitions)."""
        ms = [self.mult[i] for i in ids]
        g = np.array([m["g"] for m in ms]).sum(0)
        if g[0] % 6 or g[1] % 3:
            return False
        s = -np.array([m["rB"] for m in ms]).sum(0) - 6
        if (s % 6).any() or s.min() < 0:
            return False
        k = (s // 6).tolist()
        assert sum(k) == len(ids) - 3
        pr = np.array([m["PR"] for m in ms]).sum(0)
        tw = any(m["g"][0] % 2 for m in ms)
        for i in range(3):
            x = pr[2 * i : 2 * i + 2] * (1 if i < 2 else -1)  # must equal a sum of k roots of S
            if (x % UR).any() and not (i < 2):
                return False
            if i < 2:  # only x1 + x2 is stored in PR (even part), the rest is rule N
                if (x.sum() % UR) or (int(x.sum()) // UR, k[i]) not in EVEN:
                    return False
            elif (*(x // UR).tolist(), k[i]) not in FULL:
                return False
        del tw
        return True

    def rule_n(self, ids, charges):
        """Rule N for definite components (tuples of full charges); True if some choice of signs works."""
        ms = [self.mult[i] for i in ids]
        if any(m["g"][0] % 2 for m in ms):
            return True
        s = (-np.array([m["rB"] for m in ms]).sum(0) - 6) // 6
        goals = {tuple(x) for x in ODD[int(s[0])]}, {tuple(x) for x in ODD[int(s[1])]}
        pos = {(0,) * 28}
        for m, q in zip(ms, charges, strict=True):
            new = set()
            for o in set(m["odd"][tuple(int(v) for v in q)]):
                v = np.array(o)
                for p in pos:
                    new.add(tuple((np.array(p) + v).tolist()))
                    new.add(tuple((np.array(p) - v).tolist()))
            pos = new
        return any(
            not any(p[:22]) and p[22:24] in goals[0] and p[24:26] in goals[1] and not any(p[26:])
            for p in pos
        )


R3 = np.array([[1, 0], [0, 1], [-1, -1]])


def sums(kmax=7):
    full, even, odd = set(), set(), defaultdict(set)
    for k in range(kmax + 1):
        for a in range(k + 1):
            for b in range(k + 1 - a):
                v = a * R3[0] + b * R3[1] + (k - a - b) * R3[2]
                full.add((*v.tolist(), k))
                even.add((int(v.sum()), k))
                o = (v[0] - v[1]) * UR // 2
                odd[k] |= {(int(o), -int(o)), (-int(o), int(o))}
    return full, even, odd


FULL, EVEN, ODD = sums()


def load(path, row, order, torsion):
    for _, _, mod, fr in cm.models(path, row, (order,), (torsion,), (0,)):
        return Fields(mod, fr, f"{row}:{torsion}:{order}")


def key(m):
    return (m["g"], tuple(m["high"][0].tolist()), m["rF"])


def control(defs, fields):
    """The list equals the published export of a2cubed-check in contents 2 and 28."""
    import json

    d = json.load(open(fields, encoding="utf8"))
    for name, tor in (("content 2", 1), ("content 28", 0)):
        f = load(defs, int(name.split()[1]), 0, tor)
        mine = Counter((m["g"], m["rF"], m["sm"][3], m["dim"]) for m in f.mult)
        his = Counter(
            (tuple(x["sector"]), tuple(x["6 r_F"]), x["6Y"], len(x["components"]))
            for x in d[name]["fields"]
        )
        qa, qb = Counter(), Counter()
        for m in f.mult:
            for h in m["high"]:
                for x, y, z in m["smw"]:
                    qa[m["g"], tuple((h - x * f.sm[0] - y * f.sm[1] - z * f.sm[2]).tolist())] += 1
        for x in d[name]["fields"]:
            for c in x["components"]:
                qb[tuple(x["sector"]), tuple(c)] += 1
        print(
            name,
            len(f.mult),
            "multiplets; equal labels",
            mine == his,
            "; charges (weight multiplicity 1)",
            sum((qa - qb).values()),
            sum((qb - qa).values()),
            "| d",
            f.mod.d,
            "| peak MB",
            round(cm.memory()),
        )


if __name__ == "__main__":
    import sys

    control(*sys.argv[1:])
