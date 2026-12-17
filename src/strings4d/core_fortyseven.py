"""core-47: the AFIU level-2 SU(5) point through our checks, and Spin(32)/Z2 Z6-II variants
with Wilson lines (R820-R826).

Author: opus-5.5-high (2026-12-17). Note: notes/core-47.md. Only the primes 2 and 3.

Part A, the Aldazabal-Font-Ibanez-Uranga model (hep-th/9508033 sec. 5.2, rebuilt in core-46):
  * physical-charge audit (R641 rule: free = fractional Q_em and no charge under colour or an
    unbroken hidden group in the centralizer of Y) on the full massless spectrum, in the
    SU(5)_2 vacuum and in the SU(3)_2 x SU(2)_2 x U(1)_Y vacuum (R820);
  * charge quantisation on the whole Spin(32)/Z2 lattice and the level-(2, 2) ladder of R770
    (lean: FourDStrings.HyperchargeGlueLevel) (R821);
  * the colour-sextet index: the net number of 15bar of SU(5)_2 is the SU(3)_c index of the
    sextet, so one Weyl sextet stays massless in every vacuum with unbroken colour (R822);
  * the top Yukawa with gauge + Z6 + H-momentum + space-group (fixed point, gamma) rules (R823);
  * gauge couplings at k = 2 with and without spacetime SUSY (R824).

Part B, variants (R825): symmetric Z6-II shifts V = a/6 of Spin(32)/Z2 with two unitary blocks
of size >= 5 and order-3 (plane 2) and order-2 (plane 3) Wilson lines, searched for a diagonal
SU(5)_2 with 3 net families and no net 15 (no chiral sextet).

Wilson lines (SU(3)^3 lattice, v = (1, 2, -3)/6). Plane 1 (order-6 rotation): det(1 - theta) = 1,
no Wilson line. Plane 2 (order 3 on A2): e3 ~ e4, one line W of order 3. Plane 3 (order 2 on
A2): two independent lines W5, W6 of order 2. Every sector is split into fixed-point classes
with the local shift V_g of its constructing element g = (theta^k, l) and the shift V_h of the
element h = (theta, m) that fixes the same point (h^k = g up to the translations of the fixed
torus); the projection phases are (orbifolder form, Ploger-Ramos-Sanchez-Ratz-Vaudrevange,
hep-th/0702176 conventions as in core-46)

    Phi_h = p_sh.V_h - q_sh.v + osc.v - (1/2)(V_g.V_h - v_g.v)   == -gamma (mod 1),
    Phi_t = p_sh.W_t - (1/2) V_g.W_t                               ==  0     (mod 1)

for h and for the translations t of the fixed torus, with p_sh = P + V_g, q_sh = q + k v. With
W = W5 = W6 = 0 this is exactly core-46 (test). The exact translation parts (not reduced mod 3W
or 2W) matter for the phases and are used: plane 2, m in {0, e3, e3 + e4} (W_j = 0, W, 2W),
l(theta^2) = l(theta^5) = (0, 2W, W)_j, l(theta^4) = (0, W, 2W)_j; plane 3, m = l = a5 e5 + a6 e6
for odd k, 0 for even k (fixed torus).
"""

from __future__ import annotations

import itertools
import math
from collections import Counter
from fractions import Fraction
from functools import cache

from strings4d import core_fortysix as c46

Fr = Fraction
HALF = Fr(1, 2)
TWIST = c46.TWIST
ZERO16 = (Fr(0),) * 16
dot = c46.dot
frac = c46.frac

GAMMA_THETA2 = {Fr(0): 2, HALF: 1}             # per plane-2 point: plane-1 origin + one pair
GAMMA_THETA3 = {Fr(0): 2, Fr(1, 3): 1, Fr(2, 3): 1}   # per plane-3 point: origin + 3-orbit


def vec(xs) -> tuple:
    return tuple(Fr(x) for x in xs)


def add(*vs) -> tuple:
    return tuple(sum(c, Fr(0)) for c in zip(*vs, strict=True))


def scal(a, v) -> tuple:
    return tuple(Fr(a) * x for x in v)


# ------------------------------------------------------------------ model and fixed points

class Model:
    """Spin(32)/Z2 on T6/Z6-II (SU(3)^3), shift V, Wilson lines W (plane 2, order 3) and
    W5, W6 (plane 3, order 2)."""

    def __init__(self, V, W=ZERO16, W5=ZERO16, W6=ZERO16, lattice: str = "spin32"):
        self.V, self.W, self.W5, self.W6 = vec(V), vec(W), vec(W5), vec(W6)
        self.lattice = lattice

    def key(self) -> tuple:
        return (self.V, self.W, self.W5, self.W6, self.lattice)

    def modular(self) -> dict:
        """Modular invariance / level matching for Z_N with Wilson lines, all conditions mod 2:
        6(V^2 - v^2), 3 V.W, 2 V.W5, 2 V.W6, 3 W^2, 2 W5^2, 2 W6^2, W.W5, W.W6 (gcd(3, 2) = 1)
        and 2 W5.W6 in 2Z; 6V, 3W, 2W5, 2W6 in the lattice. The mod-2 form of N V.W is checked
        on the data (R825): on the first 444 order-3 models of the w3 scan, 3 V.W odd <=> a
        non-abelian anomaly (247 / 247), 3 V.W even <=> anomaly free (197 / 197)."""
        V, W, W5, W6 = self.V, self.W, self.W5, self.W6
        v2 = dot(TWIST, TWIST)

        def z(x):
            return x.denominator == 1

        def ev(x):
            return z(x) and x.numerator % 2 == 0
        conds = {
            "V": ev(6 * (dot(V, V) - v2)),
            "VW": ev(3 * dot(V, W)), "VW5": ev(2 * dot(V, W5)), "VW6": ev(2 * dot(V, W6)),
            "WW": ev(3 * dot(W, W)), "W5W5": ev(2 * dot(W5, W5)), "W6W6": ev(2 * dot(W6, W6)),
            "WW5": ev(dot(W, W5)), "WW6": ev(dot(W, W6)), "W5W6": ev(2 * dot(W5, W6)),
            "lattice": all(in_lattice(scal(n, x), self.lattice)
                           for n, x in ((6, V), (3, W), (2, W5), (2, W6))),
        }
        conds["ok"] = all(conds.values())
        return conds

    def classes(self, k: int) -> list[dict]:
        """Fixed-point classes of the theta^k sector: V_g, V_h, translation shifts, gamma table,
        label (j, a5, a6)."""
        V, W, W5, W6 = self.V, self.W, self.W5, self.W6
        Wj = [ZERO16, W, scal(2, W)]
        out = []
        if k == 0:
            return [{"Vg": ZERO16, "Vh": V, "trans": [W, W5, W6], "gamma": {Fr(0): 1},
                     "label": ()}]
        if k in (1, 5):
            l2 = [ZERO16, scal(2, W), W] if k == 5 else Wj
            for j, a5, a6 in itertools.product(range(3), (0, 1), (0, 1)):
                w3 = add(scal(a5, W5), scal(a6, W6))
                vh = add(V, Wj[j], w3)
                vg = add(scal(k, V), l2[j], w3)
                out.append({"Vg": vg, "Vh": vh, "trans": [], "gamma": {Fr(0): 1},
                            "label": (j, a5, a6)})
            return out
        if k in (2, 4):
            l2 = [ZERO16, scal(2, W), W] if k == 2 else Wj
            for j in range(3):
                out.append({"Vg": add(scal(k, V), l2[j]), "Vh": add(V, Wj[j]),
                            "trans": [W5, W6], "gamma": GAMMA_THETA2, "label": (j,)})
            return out
        if k == 3:
            for a5, a6 in itertools.product((0, 1), (0, 1)):
                w3 = add(scal(a5, W5), scal(a6, W6))
                out.append({"Vg": add(scal(3, V), w3), "Vh": add(V, w3), "trans": [W],
                            "gamma": GAMMA_THETA3, "label": (a5, a6)})
            return out
        raise ValueError(k)


def in_lattice(x, lattice: str = "spin32") -> bool:
    """x in D16+ (Spin(32)/Z2) or D8+ + D8+ (E8 x E8)."""
    blocks = c46.LATTICES[lattice]
    i = 0
    for b in blocks:
        part = x[i:i + b]
        i += b
        if all(t.denominator == 1 for t in part):
            pass
        elif all((t - HALF).denominator == 1 for t in part):
            pass
        else:
            return False
        if sum(part).denominator != 1 or sum(part).numerator % 2:
            return False
    return True


# ------------------------------------------------------------------ oscillators by plane

def oscillator_sets(k: int, nmax: Fraction) -> list[tuple]:
    """[(N, phase, (n1, n2, n3))]: left internal oscillator products of the theta^k sector with
    N <= nmax; phase = sum (N_i - Nbar_i) v_i; n_i = (#holomorphic - #antiholomorphic) in plane i
    (the oscillator correction to the H-momentum: R_i = r_i - n_i)."""
    modes = []
    for i, v in enumerate(TWIST[1:]):
        e = frac(k * v)
        if e:
            modes.append((e, v, i, 1))
            modes.append((1 - e, -v, i, -1))
    out = [(Fr(0), Fr(0), (0, 0, 0))]
    for freq, ph, i, s in modes:
        new = []
        for n0, p0, c0 in out:
            m = 1
            while n0 + m * freq <= nmax:
                cc = list(c0)
                cc[i] += s * m
                new.append((n0 + m * freq, p0 + m * ph, tuple(cc)))
                m += 1
        out += new
    return out


# ------------------------------------------------------------------ the spectrum

def spectrum(model: Model) -> list[dict]:
    """Left-handed massless matter (gauginos excluded): list of states
    {k, label, gamma, p, qs, osc, mult}. Cached per model."""
    return _spectrum(model.key())


@cache
def _spectrum(key) -> list[dict]:
    V, W, W5, W6, lattice = key
    m = Model(V, W, W5, W6, lattice)
    out = []
    for k in range(6):
        e0 = c46.vacuum_e0(k)
        rs = c46.right_states(k)
        vgv = scal(k, TWIST)
        for cl in m.classes(k):
            vg, vh = cl["Vg"], cl["Vh"]
            if k == 0:
                lefts = [(x, Fr(0), (0, 0, 0)) for x in c46.roots(lattice)]
            else:
                lefts = []
                for n_osc, ph, cnt in oscillator_sets(k, 1 - e0):
                    r2 = 2 * (1 - e0 - n_osc)
                    for x in _shifted_vectors(lattice, vg, r2):
                        if dot(x, x) == r2:
                            lefts.append((x, ph, cnt))
            vac = (dot(vg, vh) - dot(vgv, TWIST)) / 2
            tvac = [dot(vg, t) / 2 for t in cl["trans"]]
            for x, ph, cnt in lefts:
                if any(frac(dot(x, t) - tv) for t, tv in zip(cl["trans"], tvac, strict=True)):
                    continue
                for qs in rs:
                    if k == 0 and len(set(qs[1:])) == 1:
                        continue
                    phi = frac(dot(x, vh) - dot(qs, TWIST) + ph - vac)
                    g = frac(-phi)
                    mult = cl["gamma"].get(g, 0)
                    if mult:
                        out.append({"k": k, "label": cl["label"], "gamma": g, "p": x, "qs": qs,
                                    "osc": cnt, "mult": mult})
    return out


@cache
def _shifted_vectors(lattice: str, shift: tuple, r2: Fraction) -> tuple:
    return tuple(c46.lattice_vectors(lattice, shift, r2))


def plane_of(st: dict) -> int:
    return c46.untwisted_plane(st["qs"]) if st["k"] == 0 else 0


def r_boson(st: dict) -> tuple:
    """Bosonic H-momentum R = q_sh + 1/2 - (oscillator numbers), per plane."""
    return tuple(q + HALF - n for q, n in zip(st["qs"][1:], st["osc"], strict=True))


def gauge_roots(model: Model) -> list[tuple]:
    return [a for a in c46.roots(model.lattice)
            if all(dot(a, s).denominator == 1 for s in (model.V, model.W, model.W5, model.W6))]


def components(model: Model) -> list[list[tuple]]:
    return [c46.order_chain(c) for c in c46.simple_components(gauge_roots(model))]


def group_name(model: Model) -> str:
    out = []
    for c in components(model):
        cm = c46.cartan(c)
        deg = max((sum(1 for j in range(len(c)) if j != i and cm[i][j]) for i in range(len(c))),
                  default=0)
        n = len(c)
        if deg <= 2 and all(cm[i][j] in (0, -1, 2) for i in range(n) for j in range(n)):
            out.append(f"A{n}")
        else:
            out.append(f"D{n}" if n >= 4 and deg == 3 and not _is_e(c) else f"E{n}")
    return "+".join(sorted(out, key=lambda s: (s[0], -int(s[1:]))))


def _is_e(comp) -> bool:
    return len(comp) in (6, 7, 8) and sum(1 for a in comp if sum(
        1 for b in comp if b != a and dot(a, b)) == 3) == 1 and _branch_lengths(comp) != {1}


def _branch_lengths(comp) -> set:
    node = next(a for a in comp if sum(1 for b in comp if b != a and dot(a, b)) == 3)
    lens = set()
    for nb in (b for b in comp if b != node and dot(node, b)):
        n, prev, cur = 1, node, nb
        while True:
            nxt = [b for b in comp if b not in (prev, cur) and dot(cur, b)]
            if not nxt:
                break
            prev, cur, n = cur, nxt[0], n + 1
        lens.add(n)
    return lens if len(lens) > 1 else {1} if lens == {1} else lens


# ------------------------------------------------------------------ the diagonal SU(5)_2

class Diagonal:
    """Diagonal SU(5) of two unitary blocks: coordinates a_1..a_5 (signs s_i) and b_1..b_5
    (signs t_i). Simple roots alpha_i = s_i e_{a_i} - s_{i+1} e_{a_{i+1}} + t_i e_{b_i} -
    t_{i+1} e_{b_{i+1}} (norm 4: level 2); vev weights x_i = s_i e_{a_i} - t_i e_{b_i}."""

    def __init__(self, a, b, s=(1,) * 5, t=(1,) * 5):
        self.a, self.b, self.s, self.t = tuple(a), tuple(b), tuple(s), tuple(t)
        e = [[Fr(0)] * 16 for _ in range(4)]
        for i in range(4):
            e[i][a[i]] += s[i]
            e[i][a[i + 1]] -= s[i + 1]
            e[i][b[i]] += t[i]
            e[i][b[i + 1]] -= t[i + 1]
        self.simple = [tuple(r) for r in e]
        self.vevs = []
        for i in range(5):
            x = [Fr(0)] * 16
            x[a[i]] += s[i]
            x[b[i]] -= t[i]
            self.vevs.append(tuple(x))
        self.y = self.vector([Fr(-1, 3)] * 3 + [HALF] * 2)
        self.t3 = self.vector([0, 0, 0, HALF, -HALF])

    def vector(self, d) -> tuple:
        """Cartan vector acting as diag(d) on both fundamentals."""
        x = [Fr(0)] * 16
        for i in range(5):
            x[self.a[i]] += self.s[i] * Fr(d[i])
            x[self.b[i]] += self.t[i] * Fr(d[i])
        return tuple(x)

    def labels(self, p) -> tuple[int, ...]:
        return tuple(int(dot(p, r)) for r in self.simple)

    def gram_ok(self) -> bool:
        from strings4d.lie_weights import cartan_a
        return [[dot(x, y) for y in self.simple] for x in self.simple] == [
            [2 * v for v in row] for row in cartan_a(4)]


AFIU_DIAG = Diagonal(range(5), range(6, 11))


def diag_counts(model: Model, d: Diagonal) -> Counter:
    """{SU(5)_2 irrep name: number} over all left-handed matter of the model."""
    from strings4d.lie_weights import cartan_a, decompose
    w: Counter = Counter()
    for st in spectrum(model):
        w[((d.labels(st["p"]),), ())] += st["mult"]
    out: Counter = Counter()
    for ((hw,), _), n in decompose(w, (4,)).items():
        out[c46.rep_name(cartan_a(4), hw)] += n
    return out


def net(counts: Counter) -> dict:
    """Net chiral indices: families (10b - 10), 15 index (15 - 15b), 5 index (5 - 5b), and the
    SU(5)_2 cubic anomaly."""
    g = counts.get
    return {"fam": g("10b", 0) - g("10", 0), "n15": g("15", 0) - g("15b", 0),
            "n5": g("5", 0) - g("5b", 0), "n24": g("24", 0),
            "other": {r: n for r, n in counts.items()
                      if r not in ("1", "5", "5b", "10", "10b", "15", "15b", "24")},
            "anomaly": c46.su5_anomaly(Counter({r: n for r, n in counts.items()
                                                if r in c46.SU5_ANOMALY}))
            if set(counts) <= set(c46.SU5_ANOMALY) else None}


# ------------------------------------------------------------------ R820: charge audit

def sm_labels(d: Diagonal, p) -> tuple:
    """(colour labels (l1, l2), su(2) label, Y, Q_em of this weight) under SU(3) x SU(2) x U(1)
    inside SU(5)_2 (colour = first two simple roots, su(2) = the last)."""
    lab = d.labels(p)
    y = dot(p, d.y)
    return (lab[0], lab[1]), lab[3], y, y + dot(p, d.t3)


def charge_audit(model: Model, d: Diagonal, hidden_roots=None) -> dict:
    """R641-style audit on every weight of every massless state: Q_em = Y + T3 with Y, T3 inside
    SU(5)_2. A weight is fractional if Q_em is not an integer; it is free if, in addition, it is
    a singlet of colour (the whole colour multiplet: all its weights are checked) and of every
    unbroken hidden simple group (hidden_roots: roots commuting with Y outside SU(5)_2; default:
    the non-SU(5) roots of the model). Also checks the colour-triality rule 3 Q_em = -t mod 3
    (t = l1 + 2 l2) on every weight. Returns counts and the list of free charges."""
    if hidden_roots is None:
        hidden_roots = hidden_centralizer(model, d)
    frac_w = free_w = bad_triality = total = 0
    free_q: Counter = Counter()
    for st in spectrum(model):
        p = st["p"]
        (l1, l2), _, _, q = sm_labels(d, p)
        total += st["mult"]
        t = (l1 + 2 * l2) % 3
        if (3 * q + t).denominator != 1 or (3 * q + t) % 3:
            bad_triality += st["mult"]
        if q.denominator == 1:
            continue
        frac_w += st["mult"]
        coloured = t != 0
        hidden = any(dot(p, r) for r in hidden_roots)
        if not coloured and not hidden:
            free_w += st["mult"]
            free_q[str(q)] += st["mult"]
    return {"weights": total, "fractional": frac_w, "free": free_w,
            "free_charges": dict(free_q), "triality_violations": bad_triality}


def hidden_centralizer(model: Model, d: Diagonal) -> list[tuple]:
    """Roots of the model orthogonal to Y and to the SU(5)_2 Cartan and to the vev weights
    (unbroken by the diagonal vevs): the hidden confining candidates (SO(8) for AFIU)."""
    out = []
    for r in gauge_roots(model):
        if dot(r, d.y) == 0 and all(dot(r, x) == 0 for x in d.vevs) and \
                all(r[i] == 0 for i in d.a + d.b):
            out.append(r)
    return out


def lattice_quantisation(d: Diagonal, lattice: str = "spin32") -> dict:
    """Charge quantisation on the whole lattice (premise of R720/R770): Q_em(x) + t(x)/3 in Z for
    every x in a generating set of the lattice (roots e_i - e_{i+1}, e_15 + e_16, the spinor
    (1/2)^16), with t = l1 + 2 l2 the colour triality of the diagonal colour labels. Returns the
    residues mod 1 (all zero = quantised) and |Y|^2, k_Y = 2|Y|^2."""
    gens = []
    for i in range(15):
        x = [Fr(0)] * 16
        x[i], x[i + 1] = Fr(1), Fr(-1)
        gens.append(tuple(x))
    x = [Fr(0)] * 16
    x[14], x[15] = Fr(1), Fr(1)
    gens.append(tuple(x))
    if lattice == "spin32":
        gens.append((HALF,) * 16)
    res = []
    for g in gens:
        (l1, l2), _, _, q = sm_labels(d, g)
        res.append(frac(q + Fr(l1 + 2 * l2, 3)))
    return {"residues": res, "quantised": not any(res), "Y2": dot(d.y, d.y),
            "k_Y": 2 * dot(d.y, d.y)}


# ------------------------------------------------------------------ R822: sextet index

def sm_index(model: Model, d: Diagonal) -> Counter:
    """Net SM chiral index by (colour rep, su(2) rep, Y) from the SU(5)_2 decomposition: each
    SU(5)_2 irrep contributes its SM branching; returns the multiset with conjugates subtracted
    (key canonicalised so that the positive-index member is listed)."""
    br = SU5_BRANCHING
    cnt = diag_counts(model, d)
    tot: Counter = Counter()
    for r, n in cnt.items():
        for piece, m in br[r].items():
            tot[piece] += n * m
    out: Counter = Counter()
    seen = set()
    for (c, w, y), n in tot.items():
        conj = (CONJ3[c], w, -y)
        if (c, w, y) in seen or conj in seen:
            continue
        seen.add((c, w, y))
        k = n - tot.get(conj, 0)
        if k > 0:
            out[(c, w, y)] = k
        elif k < 0:
            out[conj] = -k
    return out


CONJ3 = {"1": "1", "3": "3b", "3b": "3", "6": "6b", "6b": "6", "8": "8"}
_F = Fr
SU5_BRANCHING = {   # SU(5) -> SU(3) x SU(2) x U(1)_Y, Y = diag(-1/3^3, 1/2^2)
    "1": {("1", 1, _F(0)): 1},
    "5": {("3", 1, _F(-1, 3)): 1, ("1", 2, _F(1, 2)): 1},
    "5b": {("3b", 1, _F(1, 3)): 1, ("1", 2, _F(-1, 2)): 1},
    "10": {("3b", 1, _F(-2, 3)): 1, ("3", 2, _F(1, 6)): 1, ("1", 1, _F(1)): 1},
    "10b": {("3", 1, _F(2, 3)): 1, ("3b", 2, _F(-1, 6)): 1, ("1", 1, _F(-1)): 1},
    "15": {("6", 1, _F(-2, 3)): 1, ("3", 2, _F(1, 6)): 1, ("1", 3, _F(1)): 1},
    "15b": {("6b", 1, _F(2, 3)): 1, ("3b", 2, _F(-1, 6)): 1, ("1", 3, _F(-1)): 1},
    "24": {("8", 1, _F(0)): 1, ("1", 3, _F(0)): 1, ("1", 1, _F(0)): 1,
           ("3", 2, _F(-5, 6)): 1, ("3b", 2, _F(5, 6)): 1},
}


def sm_from_weights(model: Model, d: Diagonal) -> Counter:
    """Independent check of sm_index: decompose the weights directly under SU(3) x SU(2) x U(1)_Y
    (lie_weights.decompose with ranks (2, 1) and the Y charge) and return net indices."""
    from strings4d.lie_weights import decompose
    w: Counter = Counter()
    for st in spectrum(model):
        lab = d.labels(st["p"])
        w[(((lab[0], lab[1]), (lab[3],)), (dot(st["p"], d.y),))] += st["mult"]
    names3 = {(0, 0): "1", (1, 0): "3", (0, 1): "3b", (2, 0): "6", (0, 2): "6b", (1, 1): "8"}
    tot: Counter = Counter()
    for ((c, s), (y,)), n in decompose(w, (2, 1)).items():
        tot[(names3.get(tuple(c), str(c)), s[0] + 1, y)] += n
    out: Counter = Counter()
    seen = set()
    for (c, s, y), n in tot.items():
        conj = (CONJ3.get(c, c), s, -y)
        if (c, s, y) in seen or conj in seen:
            continue
        seen.add((c, s, y))
        k = n - tot.get(conj, 0)
        if k > 0:
            out[(c, s, y)] = k
        elif k < 0:
            out[conj] = -k
    return out


# ------------------------------------------------------------------ R823: Yukawa couplings

def h_cubic(sts) -> bool:
    """Exact H-momentum rule for a cubic: sum of bosonic R = (1, 1, 1)."""
    return [sum(r_boson(s)[i] for s in sts) for i in range(3)] == [1, 1, 1]


def space_group_cubic(sts) -> bool:
    """Space-group / gamma rule for the Z6-II cubics with Wilson-line labels: sectors sum to 0
    mod 6; twisted fields of the same sector type sit at the same fixed-point class (label) and
    the gamma phases sum to 0 mod 1. For theta^k theta^(6-k) U and theta theta^2 theta^3 the
    labels must be compatible: here only equality of labels for equal sectors is imposed
    (necessary condition) plus the gamma sum."""
    if sum(s["k"] for s in sts) % 6:
        return False
    if frac(sum((s["gamma"] for s in sts), Fr(0))):
        return False
    tw = [s for s in sts if s["k"]]
    if len(tw) == 2 and tw[0]["k"] == tw[1]["k"] and tw[0]["label"] != tw[1]["label"]:
        return False
    return True


def su5_states(model: Model, d: Diagonal, hw: tuple) -> list[int]:
    """Indices of states whose weight lies in an SU(5)_2 multiplet of highest weight hw
    (identified by labels belonging to the weight system; multiplicities ignored)."""
    from strings4d.lie_weights import weights_a
    ws = {w for w, _ in weights_a(4, hw)}
    return [i for i, st in enumerate(spectrum(model)) if d.labels(st["p"]) in ws]


def top_yukawa(model: Model, d: Diagonal) -> dict:
    """All cubic couplings 10b 10b 5b (top type in the conjugate reading, families = 10b + 5),
    10b 5 5 (down type) and 10 10 5 (mirror) among the massless states at weight level:
    full 16-dim weights summing to zero, Z6, exact H-momentum, space group + gamma.
    Returns the sector patterns found for each and one example."""
    sp = spectrum(model)
    reps = {"10b": (0, 0, 1, 0), "5b": (0, 0, 0, 1), "5": (1, 0, 0, 0), "10": (0, 1, 0, 0)}
    # restrict to the multiplets that decompose as that rep: use states with SU(5)_2 weights
    # in the rep and a fixed (non-SU(5)) remainder
    idx = {r: su5_states(model, d, hw) for r, hw in reps.items()}
    by_w: dict = {}
    for r in ("5b", "5"):
        for i in idx[r]:
            by_w.setdefault((r, sp[i]["p"]), []).append(i)
    out = {}
    for name, (r1, r2, r3) in {"top": ("10b", "10b", "5b"), "down": ("10b", "5", "5"),
                               "mirror": ("10", "10", "5b")}.items():
        pats: Counter = Counter()
        ex = None
        a_list = idx[r1]
        for x, i in enumerate(a_list):
            for j in (idx[r2] if r2 != r1 else a_list[x:]):
                tgt = tuple(-u - v for u, v in zip(sp[i]["p"], sp[j]["p"], strict=True))
                for k in by_w.get((r3, tgt), []):
                    if len({i, j, k}) < 3:
                        continue
                    trio = [sp[i], sp[j], sp[k]]
                    if not space_group_cubic(trio) or not h_cubic(trio):
                        continue
                    pat = tuple(sorted(_sector_name(s) for s in trio))
                    pats[pat] += 1
                    if ex is None:
                        ex = [(_sector_name(s), [str(v) for v in s["p"]]) for s in trio]
        out[name] = {"patterns": {" ".join(k): v for k, v in pats.items()}, "example": ex}
    return out


def _sector_name(st: dict) -> str:
    return f"U{plane_of(st)}" if st["k"] == 0 else f"T{st['k']}"


# ------------------------------------------------------------------ R824: couplings at k = 2

def running_table(k: int = 2) -> dict:
    """Gauge couplings at the level-k SU(5)_k point: (a) SUSY, MSSM below the GUT (flat-direction)
    scale, the chiral exotics 15b + 9 x 5 light (they cannot get SM-invariant masses) — one loop
    and the two-loop string prediction; (b) the same with the exotics at 1 TeV; (c) no spacetime
    SUSY, SM + exotic Weyl fermions. Returns a dict of results (see notes/core-47.md)."""
    import numpy as np

    from strings4d import gauge_running as gr
    F = Fr
    exotic = [(6, 1, F(2, 3), 1), (3, 2, F(-1, 6), 1), (1, 3, F(-1), 1),
              (3, 1, F(-1, 3), 9), (1, 2, F(1, 2), 9)]
    out = {}
    # (a) SUSY with the chiral exotics at m_ex: one-loop Delta b (complete SU(5) multiplets:
    # 15b + 9 x 5 shift every b_i by T(15) + 9 T(5) = 7/2 + 9/2 = 8)
    db = _susy_db(exotic)
    out["db_exotic"] = [float(x) for x in db]
    b_mssm = gr.susy_betas(gr.MSSM)[0]
    # alpha_GUT^-1 at 2e16 GeV with MSSM (approx 24.3 from the measured couplings), then the
    # exotics from m_ex to M_GUT
    mg, au_mssm = 2.0e16, 24.3
    for m_ex in (1.0e3, 1.0e4, 1.0e6):
        a_inv = au_mssm - float(db[2]) / (2 * math.pi) * math.log(mg / m_ex)
        out[f"alpha_gut_inv_ex_{m_ex:.0e}"] = a_inv
    # (b) k = 2 string-scale relation: M_string = g_string * 5.27e17 GeV with
    # g_string^2 = k g_GUT^2 (alpha_string = k alpha_GUT)
    out["m_string_k2"] = math.sqrt(4 * math.pi * k / au_mssm) * gr.KAPLUNOVSKY
    out["m_string_k1"] = math.sqrt(4 * math.pi / au_mssm) * gr.KAPLUNOVSKY
    # (c) non-SUSY: SM one-loop with the exotic Weyl fermions at m_ex: Delta b_i = (2/3) S_i
    s_ex = np.zeros(3)
    for d3, d2, y, n in exotic:
        s_ex += n * np.array(_dynkin_any(d3, d2, y))
    out["db_exotic_nonsusy"] = [float(x) for x in 2 / 3 * s_ex]
    out["sm_b"] = [float(x) for x in gr.SM_B]
    out["b3_qcd_with_sextet_weyl"] = float(gr.SM_B[2] + 2 / 3 * 5 / 2)
    out["mssm_b"] = [float(x) for x in b_mssm]
    return out


def _dynkin_any(d3: int, d2: int, y) -> tuple:
    """Dynkin indices (U(1) GUT-normalised) for colour 1, 3, 6, 8 and su(2) 1, 2, 3."""
    t3 = {1: 0.0, 3: 0.5, 6: 2.5, 8: 3.0}[d3]
    t2 = {1: 0.0, 2: 0.5, 3: 2.0}[d2]
    return (0.6 * float(y) ** 2 * d3 * d2, t2 * d3, t3 * d2)


def _susy_db(chiral) -> list:
    tot = [0.0, 0.0, 0.0]
    for d3, d2, y, n in chiral:
        s = _dynkin_any(d3, d2, y)
        for i in range(3):
            tot[i] += n * s[i]
    return tot


def unification_scan(k: int = 2, m_ex_list=(1.0e3, 1.0e5, 1.0e8, 1.0e12, 1.0e16)) -> list:
    """Two-loop SUSY string prediction (gauge_running.string_prediction) with the level-k
    string relation (alpha_string = k alpha_GUT, so the Kaplunovsky scale is sqrt(k) higher) and
    the chiral exotics 15b + 9 x 5 decoupled at m_ex (an upper bound on how heavy they may be is
    the electroweak scale: they are SM-chiral; larger m_ex are shown for comparison).
    Hypercharge at k_Y = 10/3 = (5/3) k is GUT-normalised, so the boundary condition is the
    SU(5) one; the k-dependence enters only through M_string."""
    from strings4d import gauge_running as gr
    F = Fr
    exotic = [(6, 1, F(2, 3), 1), (3, 2, F(-1, 6), 1), (1, 3, F(-1), 1),
              (3, 1, F(-1, 3), 9), (1, 2, F(1, 2), 9)]
    rows = []
    for m_ex in m_ex_list:
        s = gr.Setup(m_susy=1.0e3, thresholds=[gr.Threshold(m_ex, _as_chiral(exotic))],
                     two_loop=True)
        r = _string_prediction_any(s, gr.KAPLUNOVSKY * math.sqrt(k))
        rows.append({"m_ex": m_ex, **{a: r[a] for a in ("sin2", "alpha_s", "alpha_u_inv",
                                                        "m_string", "perturbative")}})
    s = gr.Setup(m_susy=1.0e3, thresholds=[], two_loop=True)
    r = _string_prediction_any(s, gr.KAPLUNOVSKY * math.sqrt(k))
    rows.append({"m_ex": None, **{a: r[a] for a in ("sin2", "alpha_s", "alpha_u_inv",
                                                    "m_string", "perturbative")}})
    return rows


def _as_chiral(exotic) -> list:
    """gauge_running only knows 1, 3 of colour and 1, 2 of su(2): encode the sextet as 5 copies
    of a triplet (T(6) = 5 T(3); two-loop Casimir terms then approximate) and the su(2) triplet
    as 4 doublets (T(3) = 4 T(2)), with the hypercharge index preserved."""
    out = []
    for d3, d2, y, n in exotic:
        if d3 == 6:
            out.append((3, d2, y, 2 * n))               # 6 states of charge y
            out.append((3, d2, Fr(0), 3 * n))           # T(6) = 5/2 = 5 x 1/2
        elif d2 == 3:
            out.append((d3, 2, y, n))                   # 2 states of y (U(1) index 2/3 of 3)
            out.append((d3, 1, y, n))                   # + 1 singlet of y: 3 states total
            out.append((d3, 2, Fr(0), 3 * n))           # T(3) = 2 = 4 x 1/2
        else:
            out.append((d3, d2, y, n))
    return out


def _string_prediction_any(s, kaplunovsky: float) -> dict:
    from strings4d import gauge_running as gr
    return gr.string_prediction(s, kaplunovsky=kaplunovsky)


def gut_scenario(susy: bool, m_ex: float, k: int = 2, m_susy: float = 1.0e3,
                 b5_above: float | None = None) -> dict:
    """One-loop R814 scenario: SM (+ MSSM above m_susy if susy) + the chiral exotics 15b + 9 x 5
    above m_ex (a complete SU(5) set: universal Delta b = 8 for superfields, 16/3 for Weyl
    fermions only), up to M_X where alpha_1 = alpha_2 (the flat-direction GUT scale, a modulus);
    then SU(5)_2 up to M_string = g_string 5.27e17 GeV with g_string^2 = k g_X^2.
    Returns M_X, alpha_X^-1, the alpha_3 mismatch at M_X, the alpha_s(M_Z) predicted by exact
    unification at M_X, the lowest scale where a coupling hits a Landau pole (if any) and the
    string-scale consistency. b5_above: SU(5)_2 beta coefficient above M_X (default: 3 families
    + exotics + one 24 + one 5 + 5b with SUSY: b5 = -15 + 6 + 8 + 5 + 1 = 5)."""
    from strings4d import gauge_running as gr
    s2, ainv = gr.SIN2_MZ, gr.ALPHA_EM_INV_MZ
    a0 = [0.6 * (1 - s2) * ainv, s2 * ainv, 1 / gr.ALPHA_S_MZ]
    mssm = list(gr.susy_betas(gr.MSSM)[0])
    sm = list(gr.SM_B)
    dex = 8.0 if susy else 16 / 3
    marks = sorted({m_susy if susy else 1e40, m_ex})
    t_mz = math.log(gr.M_Z)

    def b_at(t):
        mu = math.exp(t)
        b = list(mssm) if (susy and mu > m_susy) else list(sm)
        if mu > m_ex:
            b = [x + dex for x in b]
        return b

    # piecewise-linear running: alpha^-1(t) = alpha^-1(t0) - b/(2 pi) (t - t0)
    edges = [t_mz] + [math.log(m) for m in marks if m > gr.M_Z and m < 1e30] + [math.log(1e30)]
    a = list(a0)
    landau = None
    mx = ax = a3x = None
    for t0, t1 in zip(edges, edges[1:], strict=False):
        b = b_at((t0 + t1) / 2)
        # alpha_1 = alpha_2 crossing inside the segment?
        d12, db = a[0] - a[1], b[0] - b[1]
        tc = t0 + 2 * math.pi * d12 / db if db else None
        for i in range(3):
            if b[i] > 0:
                tl = t0 + 2 * math.pi * a[i] / b[i]
                if t0 <= tl <= t1 and (landau is None or tl < landau):
                    landau = tl
        if tc is not None and t0 <= tc <= t1 and mx is None:
            mx = tc
            ax = a[0] - b[0] / (2 * math.pi) * (tc - t0)
            a3x = a[2] - b[2] / (2 * math.pi) * (tc - t0)
        a = [a[i] - b[i] / (2 * math.pi) * (t1 - t0) for i in range(3)]
        if mx is not None:
            break
    out = {"susy": susy, "m_ex": m_ex, "landau": math.exp(landau) if landau else None}
    if mx is None or (landau is not None and landau < mx):
        out.update({"M_X": None, "ok": False})
        return out
    # alpha_s(M_Z) if alpha_3 = alpha_X at M_X: alpha_3^-1(M_Z) shifts by (ax - a3x)
    als = 1 / (a0[2] + (ax - a3x))
    if b5_above is None:
        b5_above = 5.0
    # SU(5)_2 from M_X to M_string, self-consistent M_s = sqrt(4 pi k alpha_s) * 5.27e17
    ms = 5e17
    for _ in range(100):
        a_s = ax - b5_above / (2 * math.pi) * math.log(ms / math.exp(mx))
        if a_s <= 0:
            ms = None
            break
        ms = math.sqrt(4 * math.pi * k / a_s) * gr.KAPLUNOVSKY
    out.update({"M_X": math.exp(mx), "alpha_X_inv": float(ax), "delta3_at_MX": float(a3x - ax),
                "alpha_s_pred": float(als), "M_string": ms,
                "ok": bool(ms is not None and ms > math.exp(mx)
                           and abs(als - gr.ALPHA_S_MZ) < 0.01)})
    return out


# ------------------------------------------------------------------ R825: the variant scan

def anomalies_ok(model: Model) -> bool:
    """Cubic anomaly of every SU(n >= 3) factor vanishes (validates the Wilson-line phases)."""
    sp = spectrum(model)
    for comp in components(model):
        cm = c46.cartan(comp)
        n = len(comp)
        if n < 2 or any(cm[i][j] not in (0, -1, 2) for i in range(n) for j in range(n)):
            continue
        if max(sum(1 for j in range(n) if j != i and cm[i][j]) for i in range(n)) > 2:
            continue
        coef = [Fr(j * j + 3 * j + 1) for j in range(n)]
        h = [sum(cf * a[i] for cf, a in zip(coef, comp, strict=True)) for i in range(16)]
        if sum((st["mult"] * dot(st["p"], h) ** 3 for st in sp), Fr(0)):
            return False
    return True


def shift_family_integer():
    """V = a/6, a in Z^16: classes of |a| in {0, 1, 2, 3} with counts (n0, n1, n2, n3), n1, n2
    >= 5, at most one negative entry (in class 1, 2 or 3; pair flips are Weyl), sum a even,
    level matching sum a^2 = 2 mod 12. Yields (V, block A coords+signs, block B coords+signs)."""
    for n1 in range(5, 12):
        for n2 in range(5, 17 - n1):
            for n3 in range(0, 17 - n1 - n2):
                n0 = 16 - n1 - n2 - n3
                if (n1 + 3 * n3) % 2 or (n1 + 4 * n2 + 9 * n3) % 12 != 2:
                    continue
                for flip in (None, 1, 2, 3):
                    if flip == 3 and n3 == 0:
                        continue
                    a = [1] * n1 + [2] * n2 + [3] * n3 + [0] * n0
                    pos = {1: 0, 2: n1, 3: n1 + n2}.get(flip)
                    if pos is not None:
                        a[pos] = -a[pos]
                    yield _blocks_from(a, 6)


def shift_family_half():
    """V = b/12, b odd (6V in the spinor class): classes |b| in {1, 3, 5} with counts, two of
    them >= 5, at most one negative entry, sum b = 0 mod 4, sum b^2 = 8 mod 48."""
    for n1 in range(0, 17):
        for n3 in range(0, 17 - n1):
            n5 = 16 - n1 - n3
            if sum(1 for x in (n1, n3, n5) if x >= 5) < 2:
                continue
            for flip in (None, 1, 3, 5):
                cnt = {1: n1, 3: n3, 5: n5}
                if flip is not None and cnt[flip] == 0:
                    continue
                b = [1] * n1 + [3] * n3 + [5] * n5
                pos = {1: 0, 3: n1, 5: n1 + n3}.get(flip)
                if pos is not None:
                    b[pos] = -b[pos]
                if sum(b) % 4 or sum(x * x for x in b) % 48 != 8:
                    continue
                yield from _blocks_pairs(b, 12)


def _blocks_from(a, den):
    """(V, [(coords, signs)] for |a| = 1 and |a| = 2)."""
    V = tuple(Fr(x, den) for x in a)
    blocks = []
    for val in (1, 2):
        idx = [i for i, x in enumerate(a) if abs(x) == val]
        blocks.append((tuple(idx), tuple(1 if a[i] > 0 else -1 for i in idx)))
    return V, blocks


def _blocks_pairs(b, den):
    V = tuple(Fr(x, den) for x in b)
    classes = {}
    for val in (1, 3, 5):
        idx = [i for i, x in enumerate(b) if abs(x) == val]
        if len(idx) >= 5:
            classes[val] = (tuple(idx), tuple(1 if b[i] > 0 else -1 for i in idx))
    for v1, v2 in itertools.combinations(sorted(classes), 2):
        yield V, [classes[v1], classes[v2]]


def diag_candidates(model: Model, blocks) -> list[Diagonal]:
    """Diagonal SU(5)s of the two blocks (first 5 coordinates of each, both relative signs)
    whose vev weights x_i and -x_i are all massless states (D-flat pairs) and whose roots are
    unbroken gauge roots."""
    (ia, sa), (ib, sb) = blocks
    weights = {st["p"] for st in spectrum(model)}
    roots = set(gauge_roots(model))
    out = []
    for sign in (1, -1):
        d = Diagonal(ia[:5], ib[:5], sa[:5], tuple(sign * t for t in sb[:5]))
        if not all(x in weights and tuple(-t for t in x) in weights for x in d.vevs):
            continue
        ok = True
        for i in range(4):
            ra = [Fr(0)] * 16
            ra[ia[i]] += sa[i]
            ra[ia[i + 1]] -= sa[i + 1]
            rb = [Fr(0)] * 16
            rb[ib[i]] += sb[i]
            rb[ib[i + 1]] -= sb[i + 1]
            if tuple(ra) not in roots or tuple(rb) not in roots:
                ok = False
        if ok:
            out.append(d)
    return out


def evaluate(model: Model, blocks) -> dict:
    """Scan record of one model: modular invariance, group, diagonal directions and for each
    the SU(5)_2 net indices; anomalies (validation)."""
    rec = {"V": [str(x) for x in model.V], "W": [str(x) for x in model.W],
           "W5": [str(x) for x in model.W5], "W6": [str(x) for x in model.W6]}
    mod = model.modular()
    rec["modular"] = mod["ok"]
    if not mod["ok"]:
        return rec
    rec["group"] = group_name(model)
    diags = diag_candidates(model, blocks)
    rec["diags"] = []
    for d in diags:
        cnt = diag_counts(model, d)
        nt = net(cnt)
        rec["diags"].append({"t": list(d.t), "fam": nt["fam"], "n15": nt["n15"],
                             "n5": nt["n5"], "n24": nt["n24"], "anomaly": nt["anomaly"],
                             "other": nt["other"]})
    rec["anomaly_free"] = anomalies_ok(model)
    return rec


def is_candidate(rec: dict) -> bool:
    return any(abs(d["fam"]) == 3 and d["n15"] == 0 and not d["other"]
               for d in rec.get("diags", []))


def wilson_options(V, blocks, order: int, rest_values, block_values):
    """Wilson lines constant on the 10 diagonal coordinates (value w times the block signs, so
    the vev weights and SU(5) roots stay invariant) and free on the other coordinates, which
    are grouped by their V entry (permutations within a group are equivalent: multisets)."""
    (ia, sa), (ib, sb) = blocks
    used = set(ia[:5]) | set(ib[:5])
    rest = [i for i in range(16) if i not in used]
    groups: dict = {}
    for i in rest:
        groups.setdefault((abs(V[i]), i in ia, i in ib), []).append(i)
    glist = list(groups.values())
    per_group = [list(itertools.combinations_with_replacement(rest_values, len(g)))
                 for g in glist]
    for w in block_values:
        for choice in itertools.product(*per_group):
            x = [Fr(0)] * 16
            for i, s in zip(ia[:5], sa[:5], strict=True):
                x[i] = s * w
            for i, s in zip(ib[:5], sb[:5], strict=True):
                x[i] = s * w
            for g, vals in zip(glist, choice, strict=True):
                for i, v in zip(g, vals, strict=True):
                    x[i] = Fr(v)
            yield tuple(x)


def clear_caches():
    _spectrum.cache_clear()
    _shifted_vectors.cache_clear()


def candidate_report(model: Model, d: Diagonal) -> dict:
    """All Part-A checks on a variant: group, SU(5)_2 counts and net indices, charge audit,
    lattice quantisation (ladder premise), net SM index (sextets), top/down Yukawa patterns."""
    cnt = diag_counts(model, d)
    nt = net(cnt)
    au = charge_audit(model, d)
    lq = lattice_quantisation(d, model.lattice)
    idx = sm_index(model, d)
    yk = top_yukawa(model, d)
    return {"group": group_name(model), "counts": dict(cnt), "net": nt,
            "anomaly_free": anomalies_ok(model),
            "audit": {k: au[k] for k in ("fractional", "free", "triality_violations")},
            "quantised": lq["quantised"], "k_Y": str(lq["k_Y"]),
            "sm_index": {f"{a},{b},{c}": n for (a, b, c), n in sorted(idx.items(), key=str)},
            "sextets": sum(n for (a, _, _), n in idx.items() if a in ("6", "6b")),
            "top": yk["top"]["patterns"], "down": yk["down"]["patterns"],
            "mirror": yk["mirror"]["patterns"]}


def u1_anomaly_check(model: Model) -> dict:
    """Green-Schwarz consistency of the abelian factors (a second validation of the phases):
    every U(1) direction u orthogonal to all non-abelian roots and to the anomalous vector
    T = sum of weights must have Tr u = 0 and zero mixed anomaly with every simple factor
    (sum over states of (u.p) * sum_{roots a of G} (a.p)^2), and the mixed anomalies of T are
    universal: A_G(T) / (2 h_G-normalised index) = Tr T^... is reported per factor as
    A_G(T) / A_grav(T) with A_grav = Tr(T) (all equal up to the factor 1/24 * index norm)."""
    import numpy as np
    sp = spectrum(model)
    comps = components(model)
    rts = gauge_roots(model)
    T = [Fr(0)] * 16
    for st in sp:
        for i in range(16):
            T[i] += st["mult"] * st["p"][i]
    # U(1) space: orthogonal complement of the roots
    a = np.array([[float(x) for x in r] for r in rts]) if rts else np.zeros((0, 16))
    _, s, vt = np.linalg.svd(np.vstack([a, np.zeros((1, 16))]))
    rank = int((s > 1e-9).sum())
    u1s = vt[rank:]
    tv = np.array([float(x) for x in T])
    P = np.array([[float(x) for x in st["p"]] for st in sp])
    mult = np.array([st["mult"] for st in sp], dtype=float)
    out = {"T": [str(x) for x in T], "n_u1": len(u1s)}
    # project out T
    if np.linalg.norm(tv) > 1e-9:
        t = tv / np.linalg.norm(tv)
        u1p = u1s - np.outer(u1s @ t, t)
    else:
        u1p = u1s
    worst = 0.0
    for u in u1p:
        q = P @ u
        worst = max(worst, abs(float(mult @ q)))
        for comp in comps:
            croots = [np.array([float(x) for x in r]) for r in rts
                      if any(abs(np.dot(np.array([float(x) for x in r]),
                                        np.array([float(x) for x in s0]))) > 1e-9
                             for s0 in comp)]
            idx = sum((P @ r) ** 2 for r in croots)
            worst = max(worst, abs(float(mult @ (q * idx))))
    out["max_violation"] = worst
    ratios = []
    tr = float(mult @ (P @ tv))
    for comp in comps:
        croots = [np.array([float(x) for x in r]) for r in rts
                  if any(abs(np.dot(np.array([float(x) for x in r]),
                                    np.array([float(x) for x in s0]))) > 1e-9 for s0 in comp)]
        idx = sum((P @ r) ** 2 for r in croots)
        ratios.append(float(mult @ ((P @ tv) * idx)) / (2 * len(croots)) if croots else None)
    out["mixed_T_over_dim"] = ratios
    out["trace_T"] = tr
    return out


def fi_cancellation(model: Model, d: Diagonal, sm_only: bool = False) -> dict:
    """Cartan-level D-flatness with the FI term keeping SU(5)_2 (core-46 R812 generalised): find
    n_j >= 0 for massless weights x_j orthogonal to the simple roots of both SU(5) (singlets of
    SU(5)_a x SU(5)_b, hence of SU(5)_2; they may carry the trace U(1)s) and a free imbalance d
    of the vev pair (w = sum_i x_i of the
    Diagonal) with sum_j n_j x_j + d w = -T (T = sum of all weights, the anomalous direction).
    sm_only=True: allow every weight with zero SU(5)_2 Dynkin labels (Standard-Model singlet
    weights of the diagonal, Y = 0), i.e. vacua that break SU(5)_2 to the SM (R814 style).
    Linear programming (scipy); returns feasibility and the support (sector, weight, n)."""
    import numpy as np
    from scipy.optimize import linprog
    simple = []
    for idx, sg in ((d.a, d.s), (d.b, d.t)):
        for i in range(4):
            r = [Fr(0)] * 16
            r[idx[i]] += sg[i]
            r[idx[i + 1]] -= sg[i + 1]
            simple.append(tuple(r))
    T = [Fr(0)] * 16
    cand: dict = {}
    for st in spectrum(model):
        for i in range(16):
            T[i] += st["mult"] * st["p"][i]
        keep = (d.labels(st["p"]) == (0, 0, 0, 0)) if sm_only else \
            all(dot(st["p"], r) == 0 for r in simple)
        if keep and any(st["p"]):
            cand.setdefault(st["p"], _sector_name(st))
    xs = list(cand)
    w = [sum(v[i] for v in d.vevs) for i in range(16)]
    a_eq = np.array([[float(x[i]) for x in xs] + [float(w[i]), -float(w[i])] for i in range(16)])
    b_eq = np.array([-float(v) for v in T])
    res = linprog(np.ones(len(xs) + 2), A_eq=a_eq, b_eq=b_eq, bounds=(0, None), method="highs")
    support = []
    if res.status == 0:
        for j, val in enumerate(res.x[:len(xs)]):
            if val > 1e-9:
                support.append((cand[xs[j]], [str(t) for t in xs[j]], round(float(val), 6)))
    return {"T": [str(t) for t in T], "feasible": res.status == 0, "support": support,
            "imbalance": round(float(res.x[-2] - res.x[-1]), 6) if res.status == 0 else None,
            "n_candidates": len(xs)}


# the representative three-family level-2 point found by the w2sw2 stage (R825)
V47 = vec([Fr(-1, 6)] + [Fr(1, 6)] * 8 + [Fr(1, 3)] * 5 + [HALF, 0])
W5_47 = vec([Fr(-1, 4)] + [Fr(1, 4)] * 4 + [Fr(-1, 4)] + [Fr(3, 4)] * 3 + [Fr(-1, 4)] * 6
            + [Fr(3, 4)])
W6_47 = vec([0] * 6 + [HALF] * 3 + [0] * 5 + [-HALF, 1])
