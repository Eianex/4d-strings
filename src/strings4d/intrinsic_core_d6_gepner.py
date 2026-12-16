"""R190-R193: the Gepner version of the D = 6 branch without F (heterotic Gepner orbifolds).

R180-R183 built the no-F D = 6 vacua with a *free* right side (T^4 at the D4 / A2^2 points).  Here
the right side is the Gepner K3 (4,4,4) or (1,10,10) of R166 with its faithful det-one label
symmetry 6A, and the left side is the heterotic Gepner left side (Gepner_L x SO(12) x E8, the
bosonic-string map of Gepner 1988).  Everything is a simple-current construction:

* chiral algebra A = (left factors) x conj(right factors).  Left: three N = 2 minimal models,
  D6 = SO(12)_1, and the hidden E8 written as an extension of E6 x A2 (order-3 twists) or of
  D8 / E7 x A1 (order-2 twists).  Right: three N = 2 minimal models and D2 = SO(4)_1 (the four
  light-cone fermions);
* base invariant D: Gepner labels paired diagonally, SO(4) -> SO(12) by the bosonic map
  (O, V, S, C) -> (V, O, S, C), hidden E8 = its orbit;
* currents (Kreuzer-Schellekens): beta_0 (right spectral flow), beta_j (right s_j + 2 with the
  SO(4) vector), and the orbifold current J_g = (left gauge part of order N_L, right 6A label
  phase).  State mu = J^a d is in the spectrum iff Q_i(d) + sum_j X_ij a_j is an integer.

N = 2 minimal characters are computed exactly from the coset SU(2)_k x U(1)_2 / U(1)_{k+2}
(Weyl-Kac numerator / denominator as Laurent series in y = e^{i pi J3-charge}).  Massless counting
uses only exact rational weights.  Validations: the standard Gepner models give E8 x E7 with
10 x 56 and H - V + 29T = 273.

Only the primes 2 and 3 (MANDATE section 4); the k = 10 factor is the label carrier of R166.
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction as Fr
from functools import cache
from itertools import product
from math import lcm

import numpy as np

# ------------------------------------------------------------------ exact series helpers

WMAX = Fr(3, 2)  # weight cut-off for all characters (absolute conformal weights)


def _ldiv(num: dict[int, int], den: dict[int, int]) -> dict[int, int]:
    """Exact division of Laurent polynomials in y (den has a leading term +-1)."""
    num = {e: c for e, c in num.items() if c}
    if not num:
        return {}
    dtop = max(den)
    dlead = den[dtop]
    out: dict[int, int] = {}
    while num:
        top = max(num)
        c = num[top]
        assert c % dlead == 0
        q = c // dlead
        shift = top - dtop
        out[shift] = q
        for e, dc in den.items():
            num[e + shift] = num.get(e + shift, 0) - q * dc
            if num[e + shift] == 0:
                del num[e + shift]
    return out


@cache
def su2_character(k: int, l: int, grades: int) -> tuple[tuple[int, int, int], ...]:  # noqa: E741
    """Affine SU(2)_k character of spin l/2: tuples (grade N, a = 2 J3, multiplicity), N <= grades.

    Weyl-Kac: sum_n q^{K n^2 + (l+1) n} (y^{l+1+2Kn} - y^{-(l+1)-2Kn}) over the same with
    (K, l) -> (2, 0), K = k + 2."""
    big = k + 2

    def series(kk: int, ll: int) -> list[dict[int, int]]:
        out = [defaultdict(int) for _ in range(grades + 1)]
        for n in range(-grades - 3, grades + 4):
            g = kk * n * n + (ll + 1) * n
            if 0 <= g <= grades:
                out[g][ll + 1 + 2 * kk * n] += 1
                out[g][-(ll + 1) - 2 * kk * n] -= 1
        return [dict(x) for x in out]

    num = series(big, l)
    den = series(2, 0)
    assert den[0] == {1: 1, -1: -1}
    chi: list[dict[int, int]] = []
    for g in range(grades + 1):
        rest = dict(num[g])
        for i in range(1, g + 1):
            for ea, ca in den[i].items():
                for eb, cb in chi[g - i].items():
                    rest[ea + eb] = rest.get(ea + eb, 0) - ca * cb
        chi.append(_ldiv(rest, den[0]))
    return tuple((g, a, c) for g, d in enumerate(chi) for a, c in sorted(d.items()) if c)


class MinimalModel:
    """N = 2 minimal model at level k (c = 3k/(k+2)); labels (l, m mod 2K, s mod 4)."""

    def __init__(self, k: int):
        self.k = k
        self.big = k + 2
        self.c = Fr(3 * k, k + 2)

    def canon(self, lab: tuple[int, int, int]) -> tuple[int, int, int]:
        l, m, s = lab  # noqa: E741
        K = self.big
        a = (l, m % (2 * K), s % 4)
        b = (self.k - l, (m + K) % (2 * K), (s + 2) % 4)
        return min(a, b)

    def labels(self) -> list[tuple[int, int, int]]:
        K = self.big
        out = set()
        for l in range(self.k + 1):  # noqa: E741
            for m in range(2 * K):
                for s in range(4):
                    if (l + m + s) % 2 == 0:
                        out.add(self.canon((l, m, s)))
        return sorted(out)

    def h_mod1(self, lab) -> Fr:
        l, m, s = lab  # noqa: E741
        K = self.big
        return (Fr(l * (l + 2) - m * m, 4 * K) + Fr(s * s, 8)) % 1

    def act(self, lab, shift) -> tuple[int, int, int]:
        l, m, s = lab  # noqa: E741
        return self.canon((l, m + shift[0], s + shift[1]))

    def current_label(self, shift) -> tuple[int, int, int]:
        return self.canon((0, shift[0], shift[1]))

    @cache  # noqa: B019 - few instances, kept for the whole run
    def character(self, lab) -> dict[Fr, int]:
        """{absolute weight: multiplicity} up to WMAX (coset formula, exact)."""
        l, m, s = lab  # noqa: E741
        K = self.big
        M = m % (2 * K)
        if M > K:
            M -= 2 * K
        hl = Fr(l * (l + 2), 4 * K)
        grades = int(WMAX + Fr(M * M, 4 * K)) + 2
        out: dict[Fr, int] = defaultdict(int)
        for g, a, c in su2_character(self.k, l, grades):
            b = M - a
            if (b - s) % 4:
                continue
            w = hl + g + Fr(b * b, 8) - Fr(M * M, 4 * K)
            if w <= WMAX:
                out[w] += c
        res = {w: c for w, c in out.items() if c}
        assert all(c > 0 for c in res.values()), (lab, res)
        return res


class Lattice:
    """Level-one lattice factor with abelian fusion: classes in Z_n1 x Z_n2, weights up to 1."""

    def __init__(self, name: str, group: tuple[int, ...],
                 table: dict[tuple[int, ...], dict[Fr, int]]):
        self.name = name
        self.group = group
        self.table = table

    def canon(self, lab):
        return tuple(x % n for x, n in zip(lab, self.group, strict=True))

    def labels(self):
        return sorted(self.table)

    def h_mod1(self, lab) -> Fr:
        return min(self.table[self.canon(lab)]) % 1

    def act(self, lab, shift):
        return self.canon(tuple(x + y for x, y in zip(lab, shift, strict=True)))

    def current_label(self, shift):
        return self.canon(shift)

    def character(self, lab):
        return self.table[self.canon(lab)]


def _d(n: int) -> Lattice:
    """SO(2n)_1, n even: O = (0,0), S = (1,0), C = (0,1), V = (1,1).  Weights up to 1."""
    sp = Fr(n, 8)
    tab = {(0, 0): {Fr(0): 1, Fr(1): n * (2 * n - 1)}, (1, 1): {Fr(1, 2): 2 * n}}
    for lab in ((1, 0), (0, 1)):
        tab[lab] = {sp: 2 ** (n - 1)} if sp <= 1 else {}
    return Lattice(f"D{n}", (2, 2), tab)


D2, D6, D8 = _d(2), _d(6), _d(8)
D8.table[(1, 0)] = {Fr(1): 128}
D8.table[(0, 1)] = {Fr(1): 128}
E6 = Lattice("E6", (3,), {(0,): {Fr(0): 1, Fr(1): 78}, (1,): {Fr(2, 3): 27}, (2,): {Fr(2, 3): 27}})
A2 = Lattice("A2", (3,), {(0,): {Fr(0): 1, Fr(1): 8}, (1,): {Fr(1, 3): 3}, (2,): {Fr(1, 3): 3}})
E7 = Lattice("E7", (2,), {(0,): {Fr(0): 1, Fr(1): 133}, (1,): {Fr(3, 4): 56}})
A1 = Lattice("A1", (2,), {(0,): {Fr(0): 1, Fr(1): 3}, (1,): {Fr(1, 4): 2}})

# bosonic string map SO(4) -> SO(12): (O, V, S, C) -> (V, O, S, C)
BOSONIC_MAP = {(0, 0): (1, 1), (1, 1): (0, 0), (1, 0): (1, 0), (0, 1): (0, 1)}

# hidden E8 as an extension: (factors, orbit of the vacuum = the E8 module)
HIDDEN = {
    "E6A2": ((E6, A2), [((i,), (i,)) for i in range(3)]),
    "D8": ((D8,), [((0, 0),), ((1, 0),)]),
    "E7A1": ((E7, A1), [((0,), (0,)), ((1,), (1,))]),
}


def _conv(chars: list[dict[Fr, int]], cut: Fr) -> dict[Fr, int]:
    out = {Fr(0): 1}
    for ch in chars:
        new: dict[Fr, int] = defaultdict(int)
        for w1, c1 in out.items():
            for w2, c2 in ch.items():
                if w1 + w2 <= cut:
                    new[w1 + w2] += c1 * c2
        out = new
    return dict(out)


# ------------------------------------------------------------------ the heterotic model


@cache
def _qf(f, shift, lab) -> Fr:
    """Per-factor monodromy charge h(J) + h(x) - h(Jx) mod 1."""
    return (f.h_mod1(f.current_label(shift)) + f.h_mod1(lab) - f.h_mod1(f.act(lab, shift))) % 1


class HeteroticGepner:
    """Heterotic Gepner model with Gepner levels ``levels`` (c = 6), a hidden E8 presentation and
    an optional orbifold current.

    ``twist`` = None (the standard (2,2) model) or a dict with keys
      'phases': integers n_j: right label phase x_j -> exp(2 pi i n_j / K_j)
                (the current (0, 2 n_j, 0)),
      'so4':    SO(4) class added to the right part (the sign of the trivial factor w^2),
      'left':   {factor name: class shift} on the left gauge factors ('D6', 'H0', 'H1').
    """

    def __init__(self, levels, hidden: str = "E6A2", twist: dict | None = None,
                 x_extra: dict | None = None):
        self.levels = tuple(levels)
        self.mm = [MinimalModel(k) for k in levels]
        self.hidden_name = hidden
        self.hidden, self.hidden_orbit = HIDDEN[hidden]
        self.left = [*self.mm, D6, *self.hidden]
        self.right = [*self.mm, D2]
        self.nl = len(self.left)
        self.twist = twist
        self.x_extra = x_extra or {}
        self._build_currents()

    # currents: (left shifts per left factor, right shifts per right factor)
    def _zero_left(self):
        return [(0, 0)] * len(self.mm) + [(0, 0)] + [tuple(0 for _ in f.group) for f in self.hidden]

    def _build_currents(self):
        n = len(self.mm)
        cur = []
        b0r = [(1, 1)] * n + [(1, 0)]
        cur.append((self._zero_left(), b0r))
        for j in range(n):
            r = [(0, 0)] * n + [(1, 1)]
            r[j] = (0, 2)
            cur.append((self._zero_left(), r))
        if self.twist is not None:
            left = self._zero_left()
            names = ["D6"] + [f"H{i}" for i in range(len(self.hidden))]
            for j, pj in enumerate(self.twist.get("left_phases", [0] * n)):
                left[j] = (2 * pj, 0)
            for nm, sh in self.twist.get("left", {}).items():
                left[n + names.index(nm)] = tuple(sh)
            r = [(2 * p, 0) for p in self.twist["phases"]] + [tuple(self.twist.get("so4", (0, 0)))]
            cur.append((left, r))
        self.currents = cur
        self.orders = [self._order(c) for c in cur]
        self.R = [[self.Q(ci, self._as_state(cj)) for cj in cur] for ci in cur]
        self.spin = [self._spin(c) for c in cur]
        self.X = self._x_matrix()
        # Gepner's GSO: odd total U(1) charge on the right (bosonic-map sign):
        # offset 1/2 on beta_0
        self.offset = [Fr(1, 2)] + [Fr(0)] * (len(cur) - 1)

    def _as_state(self, cur):
        left, right = cur
        return ([f.current_label(s) for f, s in zip(self.left, left, strict=True)],
                [f.current_label(s) for f, s in zip(self.right, right, strict=True)])

    def _order(self, cur) -> int:
        vac = self._as_state((self._zero_left(), [(0, 0)] * len(self.right)))
        x = vac
        for n in range(1, 200):
            x = self.apply(cur, x)
            if x == vac:
                return n
        raise ValueError("order")

    def nsv_ok(self) -> bool:
        """Level matching of the orbifold current (NSV analogue): N * spin(J_g) is an integer."""
        return self.twist is None or (self.orders[-1] * self.spin[-1]) % 1 == 0

    def apply(self, cur, state, power: int = 1):
        left, right = state
        cl, cr = cur
        for _ in range(power):
            left = [f.act(x, s) for f, x, s in zip(self.left, left, cl, strict=True)]
            right = [f.act(x, s) for f, x, s in zip(self.right, right, cr, strict=True)]
        return (left, right)

    def h_total(self, state) -> Fr:
        left, right = state
        return (sum(f.h_mod1(x) for f, x in zip(self.left, left, strict=True))
                - sum(f.h_mod1(x) for f, x in zip(self.right, right, strict=True))) % 1

    def _spin(self, cur) -> Fr:
        return self.h_total(self._as_state(cur))

    def Q(self, cur, state) -> Fr:
        """Monodromy charge of the current on a state of A = L x conj(R)."""
        cl, cr = cur
        left, right = state
        q = Fr(0)
        for i, (x, s) in enumerate(zip(left, cl, strict=True)):
            q += _qf(self.left[i], tuple(s), x)
        for i, (x, s) in enumerate(zip(right, cr, strict=True)):
            q -= _qf(self.right[i], tuple(s), x)
        return q % 1

    def _x_matrix(self):
        n = len(self.currents)
        X = [[Fr(0)] * n for _ in range(n)]
        for i in range(n):
            for j in range(i + 1, n):
                X[i][j] = self.R[i][j]
            X[i][i] = (-self.spin[i]) % 1 if i else Fr(0)
        for (i, j), v in self.x_extra.items():
            X[i][j] = Fr(v)
        return X

    # -------------------------------------------------------------- spectrum

    def group(self):
        return list(product(*[range(o) for o in self.orders]))

    def _mul(self, a):
        """Current J^a as per-factor shifts."""
        left = [[0] * len(s) for s in self.currents[0][0]]
        right = [[0] * len(s) for s in self.currents[0][1]]
        for ai, (cl, cr) in zip(a, self.currents, strict=True):
            for x, s in zip(left, cl, strict=True):
                for t in range(len(s)):
                    x[t] += ai * s[t]
            for x, s in zip(right, cr, strict=True):
                for t in range(len(s)):
                    x[t] += ai * s[t]
        return [tuple(x) for x in left], [tuple(x) for x in right]

    def right_massless(self):
        """Right reps with states at weight exactly 1/2: {rep: {SO(4) class: multiplicity}}."""
        half = Fr(1, 2)
        per = []
        for f in self.mm:
            per.append([(lab, f.character(lab)) for lab in f.labels()
                        if f.character(lab) and min(f.character(lab)) <= half])
        out = {}
        for combo in product(*per):
            hsum = sum(min(ch) for _, ch in combo)
            if hsum > half:
                continue
            gep = _conv([ch for _, ch in combo], half)
            for cls in D2.labels():
                ch = D2.character(cls)
                tot = sum(c1 * ch.get(half - w, 0) for w, c1 in gep.items())
                if tot:
                    out[(tuple(lab for lab, _ in combo), cls)] = tot
        return out

    def left_counts(self, left) -> tuple[int, int]:
        """(multiplicity at internal weight 0, at internal weight 1) of a left rep."""
        ch = _conv([f.character(x) for f, x in zip(self.left, left, strict=True)], Fr(1))
        return ch.get(Fr(0), 0), ch.get(Fr(1), 0)

    def _tables(self):
        """Integer tables (weights mod 1 in units of 1/L) for the vectorised spectrum loop."""
        facs = list({id(f): f for f in [*self.left, *self.right]}.values())
        L = 1
        for f in facs:
            for lab in f.labels():
                L = lcm(L, f.h_mod1(lab).denominator)
        self.L = L
        self.idx = {id(f): {lab: n for n, lab in enumerate(f.labels())} for f in facs}
        self.labs = {id(f): f.labels() for f in facs}
        self.h_int = {id(f): np.array([int(f.h_mod1(x) * L) for x in f.labels()], dtype=np.int64)
                      for f in facs}
        self._act_cache: dict = {}

    def _act_tab(self, f, shift):
        key = (id(f), tuple(shift))
        if key not in self._act_cache:
            ix = self.idx[id(f)]
            act = np.array([ix[f.act(x, shift)] for x in self.labs[id(f)]], dtype=np.int64)
            hj = int(f.h_mod1(f.current_label(shift)) * self.L)
            h = self.h_int[id(f)]
            q = (hj + h - h[act]) % self.L
            self._act_cache[key] = (act, q)
        return self._act_cache[key]

    def spectrum(self, check: bool = True, free: tuple[int, ...] = (),
                 record: bool = False) -> dict:
        """Massless spectrum sector by sector (sector = exponent of J_g, or 0 without twist).

        ``free``: generator indices whose projection is *not* imposed (to list the candidates of a
        sector before the orbifold projection).  ``record``: keep every massless state in
        ``self.records`` as (sector, SO(4) kind, right labels, left labels, mult, n0, n1)."""
        self._tables()
        self.records: list = []
        L = self.L
        rm = list(self.right_massless().items())
        n = len(self.mm)
        nr = len(self.right)
        ridx = np.array([[self.idx[id(f)][x] for f, x in zip(self.right, [*gep, cls], strict=True)]
                         for (gep, cls), _ in rm], dtype=np.int64)
        mult = np.array([m for _, m in rm], dtype=np.int64)
        kinds = [{(0, 0): "O", (1, 1): "V", (1, 0): "S", (0, 1): "C"}[cls] for (_, cls), _ in rm]
        d2 = self.idx[id(D2)]
        d6 = self.idx[id(D6)]
        bmap = np.array([d6[BOSONIC_MAP[x]] for x in self.labs[id(D2)]], dtype=np.int64)
        hid_idx = [[self.idx[id(f)][x] for f, x in zip(self.hidden, hid, strict=True)]
                   for hid in self.hidden_orbit]
        ng = len(self.currents)
        Xi = [[int(self.X[i][k] * L) for k in range(ng)] for i in range(ng)]
        offs = [int(o * L) for o in self.offset]
        twisted = self.twist is not None
        res: dict = defaultdict(lambda: defaultdict(int))
        bad = 0
        lcache: dict = {}
        for a in self.group():
            cl, cr = self._mul(a)
            dr = np.stack([self._act_tab(f, tuple(-x for x in s))[0][ridx[:, t]]
                           for t, (f, s) in enumerate(zip(self.right, cr, strict=True))], axis=1)
            for hid in hid_idx:
                dl_cols = [dr[:, t] for t in range(n)] + [bmap[dr[:, n]]]
                dl_cols += [np.full(len(rm), x, dtype=np.int64) for x in hid]
                ok = np.ones(len(rm), dtype=bool)
                for i, (gl, gr) in enumerate(self.currents):
                    if i in free:
                        continue
                    q = np.zeros(len(rm), dtype=np.int64)
                    for f, sh, col in zip(self.left, gl, dl_cols, strict=True):
                        q += self._act_tab(f, tuple(sh))[1][col]
                    for t, (f, sh) in enumerate(zip(self.right, gr, strict=True)):
                        q -= self._act_tab(f, tuple(sh))[1][dr[:, t]]
                    q += offs[i] + sum(Xi[i][k] * a[k] for k in range(ng))
                    ok &= (q % L) == 0
                for r in np.nonzero(ok)[0]:
                    left = tuple(self.labs[id(f)][self._act_tab(f, tuple(sh))[0][col[r]]]
                                 for f, sh, col in zip(self.left, cl, dl_cols, strict=True))
                    if left not in lcache:
                        hl = sum(f.h_mod1(x) for f, x in zip(self.left, left, strict=True)) % 1
                        lcache[left] = (hl,) + self.left_counts(list(left))
                    hl, n0, n1 = lcache[left]
                    if hl != 0:
                        bad += 1
                        continue
                    sec = a[-1] if twisted else 0
                    res[sec][kinds[r] + "1"] += int(mult[r]) * n1
                    res[sec][kinds[r] + "0"] += int(mult[r]) * n0
                    if record:
                        self.records.append((sec, kinds[r], rm[r][0], left, int(mult[r]), n0, n1))
        del d2, nr
        if check:
            assert bad == 0, f"{bad} level-mismatched states"
        return {s: dict(v) for s, v in res.items()}


def summary(spec: dict) -> dict:
    """V, H, T and gravitino counts from the sector table.

    Light-cone bookkeeping (calibrated on the standard model, which has one gravitino): the
    gravitino and the gauginos sit in the SO(4) class 'C', the hyperinos in 'S'.  A vector or
    hypermultiplet gives 4 fermion states, a gravitino (with its tensorino) 16 = 4 x 2 x 2."""
    tot: dict[str, int] = defaultdict(int)
    for v in spec.values():
        for k, c in v.items():
            tot[k] += c
    out = {
        "V": Fr(tot["C1"], 4), "V_bosons": Fr(tot["V1"], 4),
        "H": Fr(tot["S1"], 4), "H_bosons": Fr(tot["O1"], 4),
        "gravitini": Fr(4 * tot["C0"], 16), "gravitini_opposite": Fr(4 * tot["S0"], 16),
        "T": Fr(4 * tot["V0"], 16), "alpha_scalars": Fr(4 * tot["O0"], 4),
    }
    out["anomaly"] = out["H"] - out["V"] + 29 * out["T"]
    return out


# ------------------------------------------------------------------ R190: the models

# 6A label phases (R166): (4,4,4): x -> zeta_6 x, y -> zeta_6^5 y (det = 1, w fixed);
# (1,10,10): x -> e^{2 pi i/3} x, y -> zeta_6 y, w -> -w (det = 1 needs the SO(4) vector: the sign
# of the trivial factor w^2 is (-1)^{F_s} on the right).
SIX_A = {(4, 4, 4): {"phases": (1, 5, 0)}, (1, 10, 10): {"phases": (1, 2, 0), "so4": (1, 1)}}

# left gauge part of J_g: order 3 = A2 class of E8 > E6 x SU(3); order 2 = vector class of
# E8 > SO(16); 'none' = left trivial (the analogue of the shape 1^24); 'e7a1' = A1 class of
# E8 > E7 x SU(2) (fails level matching: a negative control).
LEFT = {
    "A": ("E6A2", {"H1": (1,)}),
    "B": ("D8", {"H0": (1, 1)}),
    "none": ("E6A2", {}),
    "e7a1": ("E7A1", {"H1": (1,)}),
}


def gepner_model(levels=(4, 4, 4), left: str | None = "A") -> HeteroticGepner:
    """The heterotic Gepner model on ``levels`` orbifolded by J_g = (left gauge part, right 6A);
    ``left=None`` gives the standard (2,2) model (E8 x E7 at the Gepner point)."""
    if left is None:
        return HeteroticGepner(levels)
    hidden, lsh = LEFT[left]
    tw = dict(SIX_A[tuple(levels)])
    tw["left"] = lsh
    return HeteroticGepner(levels, hidden, tw)


def left_untwisted_sectors(model: HeteroticGepner) -> list[int]:
    """Sectors k (powers of J_g) in which the left gauge part is untwisted (F fails there)."""
    if model.twist is None or not model.twist.get("left"):
        return list(range(1, model.orders[-1]))
    nl = 1
    for nm, sh in model.twist["left"].items():
        names = ["D6"] + [f"H{i}" for i in range(len(model.hidden))]
        f = model.left[len(model.mm) + names.index(nm)]
        o = 1
        x = f.canon(sh)
        while any(x):
            x = f.act(x, sh)
            o += 1
        nl = lcm(nl, o)
    return [k for k in range(1, model.orders[-1]) if k % nl == 0]


def opposite_gravitino_candidates(model: HeteroticGepner) -> dict[int, int]:
    """Light-cone states (left vacuum x right R ground state of the opposite chirality) in each
    sector of J_g *before* the J_g projection (only the GSO projections are imposed)."""
    sp = model.spectrum(check=False, free=(len(model.currents) - 1,))
    return {k: v.get("S0", 0) for k, v in sorted(sp.items())}


def vacuum_orbit_ramond_ground(levels, phases, kmax: int = 6) -> dict[int, int]:
    """Lemma behind R190: in the sector J_g^k the left vacuum pairs with right labels
    (0, n0 + 2 k n_j, s_j) per factor.  Count those that are R ground states (m_j = +-1 = s_j,
    possibly through the field identification) for k = 0..kmax-1."""
    out = {}
    mms = [MinimalModel(k) for k in levels]
    ground = []
    for f in mms:
        g = set()
        for l in range(f.k + 1):  # noqa: E741
            for sgn in (1, -1):
                g.add(f.canon((l, sgn * (l + 1), sgn)))
        ground.append(g)
    for k in range(kmax):
        cnt = 0
        for n0 in range(lcm(*[2 * f.big for f in mms], 4)):
            if n0 % 2 == 0:
                continue
            for ts in product(range(2), repeat=len(mms)):
                labs = [f.canon((0, n0 + 2 * k * p, n0 + 2 * t))
                        for f, p, t in zip(mms, phases, ts, strict=True)]
                if all(x in g for x, g in zip(labs, ground, strict=True)):
                    cnt += 1
        out[k] = cnt
    return out


# ------------------------------------------------------------------ R192: A2' and the duality

# Nikulin (1979) / Mukai (1988): a symplectic automorphism of order n of a K3 surface has a finite
# number of fixed points, depending only on n.  Orders with primes 2 and 3 only:
NIKULIN_FIXED_POINTS = {2: 8, 3: 6, 4: 4, 6: 2, 8: 2}


def six_a_lefschetz(levels=(4, 4, 4)) -> list[int]:
    """Tr(g^k | 24 RR ground states) of the 6A label symmetry, k = 1..6 (Vafa's formula, R166)."""
    from strings4d.intrinsic_core_d6 import lg_exponents, twining_index
    ks = lg_exponents(levels, 2)
    sa = SIX_A[tuple(levels)]
    ph = [Fr(p, kk) for p, kk in zip(sa["phases"], ks, strict=False)]
    ph += [Fr(1, 2) if "so4" in sa else Fr(0)] * (len(ks) - len(ph))
    return [twining_index(ks, [(k * x) % 1 for x in ph]) for k in range(1, 7)]


def _mpow(m, k):
    n = len(m)
    r = [[int(i == j) for j in range(n)] for i in range(n)]
    for _ in range(k):
        r = [[sum(r[i][t] * m[t][j] for t in range(n)) for j in range(n)] for i in range(n)]
    return r


def _tr(m) -> int:
    return sum(m[i][i] for i in range(len(m)))


def narain_traces() -> dict[str, list[dict[str, int]]]:
    """R180 models: Tr(g^k) on the 20 left internal bosons, the 4 right ones, on all of
    Gamma^{20,4} = H*(K3) (the IIA side of Hull-Townsend / Witten) and m_1 over the 24 left
    bosons (4 transverse + 20)."""
    from strings4d.intrinsic_core_d6_orbifold import a2_rho, d4_sigma, e8_iota, e8_tau
    tau, iota, sig, rho = e8_tau(), e8_iota(), d4_sigma(), a2_rho()
    out = {}
    for name in ("A", "B"):
        rows = []
        for k in range(1, 7):
            if name == "A":
                left = 2 * _tr(_mpow(tau, k)) + _tr(_mpow(sig, k))
                right = (-1) ** k * _tr(_mpow(sig, k))
            else:
                left = 8 + _tr(_mpow(iota, k)) + 4 * (-1) ** k
                right = 2 * (-1) ** k * _tr(_mpow(rho, k))
            rows.append({"k": k, "left20": left, "right4": right, "H*": left + right,
                         "m1": 4 + left})
        out[name] = rows
    return out

