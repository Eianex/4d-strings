"""R180-R183: the smallest D = 6 asymmetric orbifolds of the no-F branch, built explicitly.

R165-R167 (notes/intrinsic-core-d6.md) left one question open: without F (fidelity) the D = 6
branch survives with left shapes 1^8 2^8 or 1^6 3^6 and a right Z_6 symplectic (6A-type) twist, but
the sectors g^k that are untwisted on the left might add gravitini of the opposite 6D chirality.
Here we build two explicit Narain asymmetric orbifolds (heterotic string on T^4, light cone) and
count them.

Model A (left 1^6 3^6, N_L = 3).  Gamma^{20,4} = E8 + E8 + (D4 + D4(-1))_glued (the SO(8) point of
T^4).  g = (t1 + t2 + s, -s): t_i in W(E8) of type A2 x A2 (frame 1^2 3^2, fixed lattice A2 + A2),
s an order-3 isoclinic automorphism of D4 (char. poly (x^2 + x + 1)^2, it involves triality), and
on the right -s, a Z_6 rotation (1/6, -1/6) of T^4 (SU(2), preserves 6D (1,0) supersymmetry).
Left frame on the 24 light-cone bosons: 1^4 (transverse) x 1^2 3^2 x 1^2 3^2 x 1^-2 3^2 = 1^6 3^6.
Left-untwisted sector: k = 3 (h = g^3 = (1, -1)).

Model B (left 1^8 2^8, N_L = 2).  Gamma = E8 + E8 + (A2^2 + A2^2(-1))_glued, g = (1 + i + (-1), -r):
i = -1 on a D4 inside the second E8 (frame 2^4, fixed D4), -1 on the left A2^2, r = Coxeter element
on each right A2.  Left frame 1^4 x 1^8 x 2^4 x 1^-4 2^4 = 1^8 2^8.
Left-untwisted sectors: k = 2, 4.

Method.  Every block Z(g^k, g^l) is the modular image of an untwisted trace Z(1, g^m) (an exact
operator trace: theta series of the fixed lattice over an eta product on the left, a pure oscillator
twining on the right, since g_R^m has no fixed vectors for m != 0).  We evaluate the image with
mpmath at two points, divide by an explicit twisted-sector template, check that the ratio is
constant (this is the test that the template is right) and read the massless coefficients from the
exact q-series of the template.  Spin structures are tracked numerically on one free complex
fermion (``spin_image``).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from fractions import Fraction as Fr
from functools import cache
from math import gcd

import mpmath as mp

mp.mp.dps = 20
HALF = Fr(1, 2)
SPIN = [(Fr(0), Fr(0)), (Fr(0), HALF), (HALF, Fr(0)), (HALF, HALF)]
GSO_SIGN = {(Fr(0), Fr(0)): 1, (Fr(0), HALF): -1, (HALF, Fr(0)): -1, (HALF, HALF): -1}
ORDER = 6
PHI = (Fr(1, 6), Fr(-1, 6))  # right twist angles of g_R on the two complex internal directions
_I = mp.mpc(0, 1)
_NT = 45  # theta sum cut-off
_NP = 320  # eta product cut-off

# ------------------------------------------------------------------ numerics (mpmath)


def _th(a: Fr, b: Fr, t):
    s = mp.mpc(0)
    for n in range(-_NT, _NT + 1):
        x = n + mp.mpf(a.numerator) / a.denominator
        bb = mp.mpf(b.numerator) / b.denominator
        s += mp.exp(_I * mp.pi * t * x * x + 2 * _I * mp.pi * x * bb)
    return s


def _eta(t):
    q = mp.exp(2 * _I * mp.pi * t)
    p = mp.mpc(1)
    qn = mp.mpc(1)
    for _ in range(1, _NP):
        qn *= q
        p *= 1 - qn
    return mp.exp(2 * _I * mp.pi * t / 24) * p


def _a2(t):
    """Theta series of A2: theta3(2t) theta3(6t) + theta2(2t) theta2(6t)."""
    z, h = Fr(0), HALF
    return _th(z, z, 2 * t) * _th(z, z, 6 * t) + _th(h, z, 2 * t) * _th(h, z, 6 * t)


def _lat(name: str, t):
    h, z = HALF, Fr(0)
    if name == "E8":
        return (_th(h, z, t) ** 8 + _th(z, z, t) ** 8 + _th(z, h, t) ** 8) / 2
    if name == "D4":
        return (_th(z, z, t) ** 4 + _th(z, h, t) ** 4) / 2
    if name == "D4*":
        return _th(z, z, t) ** 4 + _th(h, z, t) ** 4
    if name == "A2":
        return _a2(t)
    if name == "A2*":  # A2* is A2 scaled by 1/sqrt(3)
        return _a2(t / 3)
    raise ValueError(name)


def _osc_untwisted(beta: Fr, t):
    """Complex boson, zero momentum only, rotated by e^{2 pi i beta}: an exact operator trace."""
    q = mp.exp(2 * _I * mp.pi * t)
    z = mp.exp(2 * _I * mp.pi * mp.mpf(beta.numerator) / beta.denominator)
    p = mp.mpc(1)
    qn = mp.mpc(1)
    for _ in range(1, _NP):
        qn *= q
        p *= (1 - z * qn) * (1 - qn / z)
    return mp.exp(-2 * _I * mp.pi * t / 12) / p


# A left block is a dict {lattice name: power, ("eta", scale): power}; value = prod over entries.


def _left_value(block: dict, t, shift: int = 0):
    t = t + shift
    v = mp.mpc(1)
    for key, pw in block.items():
        if isinstance(key, tuple):
            v *= _eta(t * key[1]) ** pw
        else:
            v *= _lat(key, t) ** pw
    return v


def right_untwisted(m: int, a: Fr, b: Fr, t):
    """Right movers, g^m inserted, spin structure (a, b): 2 complex transverse bosons and fermions,
    2 complex internal bosons (zero momentum) and fermions rotated by m * PHI.  Exact trace."""
    v = 1 / _eta(t) ** 4 * (_th(a, b, t) / _eta(t)) ** 2
    for ph in PHI:
        v *= _th(a, b + m * ph, t) / _eta(t) * _osc_untwisted(m * ph, t)
    return v


def right_template(k: int, ins: int, a: Fr, b: Fr, t):
    """Twisted-sector template: internal characteristics shifted by (k PHI, ins PHI)."""
    v = 1 / _eta(t) ** 4 * (_th(a, b, t) / _eta(t)) ** 2
    for ph in PHI:
        al, be = (k * ph) % 1, (ins * ph) % 1
        v *= _th(a + al, b + be, t) / _th(HALF + al, HALF + be, t)
    return v


# ------------------------------------------------------------------ exact q-series of templates


def _s_mul(x: dict, y: dict, cut: Fr) -> dict:
    out: dict = {}
    for e1, c1 in x.items():
        for e2, c2 in y.items():
            e = e1 + e2
            if e <= cut:
                out[e] = out.get(e, 0) + c1 * c2
    return {e: c for e, c in out.items() if abs(c) > 1e-12}


def _s_pow(x: dict, n: int, cut: Fr) -> dict:
    out = {Fr(0): 1}
    if n < 0:
        x, n = _s_inv(x, cut), -n
    for _ in range(n):
        out = _s_mul(out, x, cut)
    return out


def _s_inv(x: dict, cut: Fr) -> dict:
    e0 = min(x)
    c0 = x[e0]
    rest = {e - e0: c / c0 for e, c in x.items() if e != e0}
    # 1 / (1 + r) = sum (-r)^j, with r of positive exponents
    out = {Fr(0): 1}
    term = {Fr(0): 1}
    span = cut + abs(e0) * 2 + 2
    for _ in range(200):
        term = _s_mul(term, {e: -c for e, c in rest.items()}, span)
        if not term:
            break
        for e, c in term.items():
            out[e] = out.get(e, 0) + c
    return {e - e0: c / c0 for e, c in out.items() if e - e0 <= cut}


def _s_theta(a: Fr, b: Fr, scale: Fr, cut: Fr) -> dict:
    out: dict = {}
    for n in range(-40, 41):
        x = n + a
        e = x * x / 2 * scale
        if e <= cut:
            out[e] = out.get(e, 0) + complex(mp.exp(2 * _I * mp.pi * float(x * b)))
    return out


def _s_eta(scale: Fr, cut: Fr) -> dict:
    out = {scale / 24: 1}
    n = 1
    while n * scale <= cut + 2:
        out = _s_mul(out, {Fr(0): 1, n * scale: -1}, cut + 2)
        n += 1
    return out


def _s_lat(name: str, cut: Fr) -> dict:
    h, z, one = HALF, Fr(0), Fr(1)
    if name == "E8":
        parts = [_s_pow(_s_theta(a, b, one, cut), 8, cut) for a, b in ((h, z), (z, z), (z, h))]
        s: dict = {}
        for p in parts:
            for e, c in p.items():
                s[e] = s.get(e, 0) + c / 2
        return s
    if name in ("D4", "D4*"):
        p1 = _s_pow(_s_theta(z, z, one, cut), 4, cut)
        p2 = _s_pow(_s_theta(z, h, one, cut), 4, cut) if name == "D4" else _s_pow(
            _s_theta(h, z, one, cut), 4, cut)
        w = Fr(1, 2) if name == "D4" else Fr(1)
        s = {}
        for p in (p1, p2):
            for e, c in p.items():
                s[e] = s.get(e, 0) + c * float(w)
        return s
    if name in ("A2", "A2*"):
        sc = Fr(1) if name == "A2" else Fr(1, 3)
        s = {}
        for m in range(-12, 13):
            for n in range(-12, 13):
                e = (m * m + m * n + n * n) * sc
                if e <= cut:
                    s[e] = s.get(e, 0) + 1
        return s
    raise ValueError(name)


def left_series(block: dict, cut: Fr = Fr(1)) -> dict:
    out = {Fr(0): 1}
    for key, pw in block.items():
        base = _s_eta(key[1], cut + 3) if isinstance(key, tuple) else _s_lat(key, cut + 3)
        out = _s_mul(out, _s_pow(base, pw, cut + 3), cut + 3)
    return {e: c for e, c in out.items() if e <= cut}


def right_template_series(k: int, ins: int, a: Fr, b: Fr, cut: Fr = Fr(1, 2)) -> dict:
    c2 = cut + 2
    out = _s_pow(_s_eta(Fr(1), c2), -6, c2)
    out = _s_mul(out, _s_pow(_s_theta(a, b, Fr(1), c2), 2, c2), c2)
    for ph in PHI:
        al, be = (k * ph) % 1, (ins * ph) % 1
        out = _s_mul(out, _s_theta(a + al, b + be, Fr(1), c2), c2)
        out = _s_mul(out, _s_inv(_s_theta(HALF + al, HALF + be, Fr(1), c2), c2), c2)
    return {e: c for e, c in out.items() if e <= cut}


# ------------------------------------------------------------------ models


@dataclass
class Model:
    name: str
    left_frame: dict  # frame shape of g_L on the 24 left light-cone bosons
    n_left: int  # order of g_L
    untwisted: dict  # m -> left block of Z(1, g^m), m = 0..5 (m = 0: left part with p_R = 0)
    left_untwisted_blocks: dict  # ins mod n_left -> left block of a left-untwisted sector
    twisted_block: dict  # left block of a left-twisted sector without insertion (S-image)
    left_untwisted_k: tuple
    notes: list = field(default_factory=list)

    def template(self, k: int, ins: int) -> tuple[dict, int]:
        """Left template of Z(g^k, g^l) and the shift j (evaluate at tau + j)."""
        if k % self.n_left == 0:  # (k, l0) T^j = (k, l0 + j k): lattice phases come from the shift
            j = min(range(ORDER), key=lambda jj: (ins - jj * k) % ORDER)
            return self.left_untwisted_blocks[((ins - j * k) % ORDER) % self.n_left], j
        for j in range(self.n_left):
            if (j * k - ins) % self.n_left == 0:
                return self.twisted_block, j
        raise ValueError((k, ins))


def _eta_block(frame: dict, scale_div: bool = False) -> dict:
    """1 / eta_g: eta(d tau)^{-m_d}; with scale_div the S-image eta(tau / d)^{-m_d}."""
    return {("eta", Fr(1, d) if scale_div else Fr(d)): -m for d, m in frame.items()}


_A_FIX = {"A2": 4, **_eta_block({1: 6, 3: 6})}
MODEL_A = Model(
    name="A: left 1^6 3^6 on E8+E8+D4, right Z6 on D4(-1)",
    left_frame={1: 6, 3: 6},
    n_left=3,
    untwisted={0: {"E8": 2, "D4": 1, ("eta", Fr(1)): -24}, 1: _A_FIX, 2: _A_FIX,
               3: {"E8": 2, "D4": 1, ("eta", Fr(1)): -24}, 4: _A_FIX, 5: _A_FIX},
    left_untwisted_blocks={0: {"E8": 2, "D4*": 1, ("eta", Fr(1)): -24}, 1: _A_FIX, 2: _A_FIX},
    twisted_block={"A2*": 4, **_eta_block({1: 6, 3: 6}, True)},
    left_untwisted_k=(3,),
)

_B_FIX = {"E8": 1, "D4": 1, **_eta_block({1: 8, 2: 8})}
MODEL_B = Model(
    name="B: left 1^8 2^8 on E8+E8+A2^2, right Z6 on A2^2(-1)",
    left_frame={1: 8, 2: 8},
    n_left=2,
    untwisted={0: {"E8": 2, "A2": 2, ("eta", Fr(1)): -24}, 1: _B_FIX,
               2: {"E8": 2, "A2": 2, ("eta", Fr(1)): -24}, 3: _B_FIX,
               4: {"E8": 2, "A2": 2, ("eta", Fr(1)): -24}, 5: _B_FIX},
    left_untwisted_blocks={0: {"E8": 2, "A2*": 2, ("eta", Fr(1)): -24}, 1: _B_FIX},
    twisted_block={"E8": 1, "D4*": 1, **_eta_block({1: 8, 2: 8}, True)},
    left_untwisted_k=(2, 4),
)
MODELS = {"A": MODEL_A, "B": MODEL_B}

# ------------------------------------------------------------------ modular bookkeeping


def gamma_for(k: int, ins: int) -> tuple[int, tuple[int, int, int, int]]:
    """m and gamma = (A, B, C, D) in SL(2, Z) with (0, m) gamma = (k, ins) mod 6,
    m = gcd(k, ins, 6)."""
    m = gcd(gcd(k, ins), ORDER)
    for size in range(1, 13):
        for c in range(-size, size + 1):
            for d in range(-size, size + 1):
                if (c * m - k) % ORDER or (d * m - ins) % ORDER or gcd(c, d) != 1:
                    continue
                for a in sorted(range(-12, 13), key=abs):
                    if (a * d - 1) % c == 0 if c else a * d == 1:
                        b = (a * d - 1) // c if c else 0
                        return m, (a, b, c, d)
    raise ValueError((k, ins))


def _mob(g, t):
    a, b, c, d = g
    return (a * t + b) / (c * t + d)


@cache
def _spin_map(g) -> dict:
    imgs = {}
    for src in SPIN[:3]:
        for tgt in SPIN[:3]:
            vals = [_th(src[0], src[1], _mob(g, t)) / mp.sqrt(g[2] * t + g[3])
                    / _th(tgt[0], tgt[1], t) for t in _PTS]
            if abs(vals[0] ** 2 - vals[1] ** 2) < 1e-10 * abs(vals[0] ** 2):
                imgs[src] = tgt
    assert len(set(imgs.values())) == 3, imgs
    imgs[SPIN[3]] = next(t for t in SPIN if t not in imgs.values())
    return imgs


def spin_image(ab: tuple[Fr, Fr], g) -> tuple[Fr, Fr]:
    """Image of a spin structure under gamma, found numerically from one free complex fermion:
    theta[ab](gamma tau) (C tau + D)^{-1/2} is a constant times theta[image](tau).  theta[1/2, 1/2]
    vanishes identically, so its image is the one left over."""
    imgs = _spin_map(tuple(g))
    return imgs[ab]


_PTS = (mp.mpc(-0.61, 0.73), mp.mpc(-0.37, 0.58))


def _const(vals) -> complex:
    v0, v1 = vals
    if abs(v0 - v1) > 1e-10 * max(1, abs(v0)):
        raise ArithmeticError(f"template ratio not constant: {v0} vs {v1}")
    return complex(v0)


def left_constant(model: Model, k: int, ins: int) -> complex:
    m, g = gamma_for(k, ins)
    a, b, c, d = g
    tmpl, shift = model.template(k, ins)
    return _const([_left_value(model.untwisted[m], _mob(g, t)) * (c * t + d) ** 2
                   / _left_value(tmpl, t, shift) for t in _PTS])


@cache
def right_constant_r(k: int, ins: int) -> complex:
    """(1/2) GSO sign x constant of the R-sector (spin structure (1/2, 0)) block of Z(g^k, g^l).
    Right movers are antiholomorphic: as functions of sigma = -tau-bar they transform with
    gamma' = (A, -B, -C, D), so their twist label is (-k, ins) in the holomorphic template."""
    m, (a, b, c, d) = gamma_for(k, ins)
    gp = (a, -b, -c, d)  # right movers depend on tau-bar
    found = {}
    for s in SPIN:
        vals = [right_untwisted(m, s[0], s[1], _mob(gp, t)) * (-c * t + d) ** 2
                / right_template(-k % ORDER, ins, HALF, Fr(0), t) for t in _PTS]
        if abs(vals[0]) > 1e-20 and abs(vals[0] - vals[1]) < 1e-10 * abs(vals[0]):
            found[s] = complex(vals[0])
    if len(found) > 1:  # degenerate templates (k = 3: R and NS coincide): the rule decides
        found = {s: v for s, v in found.items() if spin_image(s, gp) == (HALF, Fr(0))}
    if len(found) != 1:
        raise ArithmeticError(f"no unique R-sector source for {(k, ins)}")
    ((s, val),) = found.items()
    return GSO_SIGN[s] * val / 2


def sector_massless_fermions(model: Model, k: int) -> dict[str, complex]:
    """Projected massless R-sector states in sector g^k (1/6 sum over ins).  Returns the counts of
    states (fermion number, positive) split into 'gravitino' (left alpha^mu_{-1}|0>, only for
    left-untwisted sectors) and 'matter' (all other left states at L0 = 0)."""
    grav = mat = 0
    for ins in range(ORDER):
        cl = left_constant(model, k, ins)
        cr = right_constant_r(k, ins)
        ls = left_series(model.template(k, ins)[0], Fr(0))
        rs = right_template_series(-k % ORDER, ins, HALF, Fr(0), Fr(0))
        r0 = rs.get(Fr(0), 0)
        vac = ls.get(Fr(-1), 0)
        # the shift tau -> tau + j multiplies q^e by e^{2 pi i j e}; at e = 0 and e = -1 it is 1
        lg = 4 * vac
        lm = ls.get(Fr(0), 0) - lg
        grav += -cl * cr * lg * r0
        mat += -cl * cr * lm * r0
    return {"gravitino": grav / ORDER, "matter": mat / ORDER}


def untwisted_counts(model: Model) -> dict[str, int]:
    """Sector k = 0 by hand.  Left currents: 20 internal oscillators + 504 roots (E8^2 D4) or 486
    roots + 20 (E8^2 A2^2); traces of g_L^m on them are the q^0 coefficients of the untwisted left
    blocks minus the 4 transverse oscillators.  Right: R ground states of the 2 internal complex
    fermions, (s1, s2) in {+-1/2}^2, phase e^{2 pi i m (s1 phi1 + s2 phi2)}; q = s1 + s2."""
    cur = []
    for m in range(ORDER):
        ser = left_series(model.untwisted[m], Fr(0))
        cur.append(ser[Fr(0)] - 4)
    vec = sum(cur) / ORDER
    hyp_states = 0
    for m in range(ORDER):
        ph = sum(complex(mp.exp(2 * _I * mp.pi * float(m * (s1 * PHI[0] + s2 * PHI[1]))))
                 for s1 in (HALF, -HALF) for s2 in (HALF, -HALF) if s1 + s2 == 0)
        hyp_states += cur[m] * ph
    # graviphotons / extra untwisted gravitini: left alpha^mu with internal right states
    grav_a = sum(sum(complex(mp.exp(2 * _I * mp.pi * float(m * (s1 * PHI[0] + s2 * PHI[1]))))
                     for s1 in (HALF, -HALF) for s2 in (HALF, -HALF) if s1 + s2 == 0)
                 for m in range(ORDER)) / ORDER
    return {"vectors": round(vec.real), "half_hyper_pairs": round((hyp_states / ORDER).real),
            "gravitino_A_pairs": round(grav_a.real), "currents": [round(c.real) for c in cur]}


def spectrum(model: Model) -> dict:
    """Massless 6D spectrum: gravitini by chirality, V, H, T and the anomaly H - V + 29 T."""
    u = untwisted_counts(model)
    pairs_a = u["half_hyper_pairs"]
    grav_a = 2 * u["gravitino_A_pairs"]
    per_sector = {}
    for k in range(1, ORDER):
        s = sector_massless_fermions(model, k)
        per_sector[k] = {key: round(v.real, 6) for key, v in s.items()}
        pairs_a += s["matter"].real / 2  # 2 spinor components (chirality A) per internal state
        grav_a += s["gravitino"].real
    hypers = pairs_a / 2
    tensors = 1
    return {
        "gravitino_B_states": 4, "gravitino_A_states": round(grav_a, 6),
        "V": u["vectors"], "H": round(hypers, 6), "T": tensors,
        "anomaly": round(hypers - u["vectors"] + 29 * tensors, 6), "sectors": per_sector,
    }


# ------------------------------------------------------------------ the lattices, explicitly


def _cartan(n: int, edges) -> list[list[int]]:
    g = [[2 if i == j else 0 for j in range(n)] for i in range(n)]
    for i, j in edges:
        g[i][j] = g[j][i] = -1
    return g


E8_GRAM = _cartan(8, [(0, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 7), (1, 3)])  # Bourbaki
D4_GRAM = _cartan(4, [(0, 1), (1, 2), (1, 3)])  # node 1 is the centre
A2_GRAM = _cartan(2, [(0, 1)])


def _mat_mul(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(len(b))) for j in range(len(b[0]))]
            for i in range(len(a))]


def _ident(n: int):
    return [[1 if i == j else 0 for j in range(n)] for i in range(n)]


def _refl(gram, i: int):
    """Simple reflection in root coordinates: c -> c - (G c)_i e_i."""
    n = len(gram)
    return [[(1 if r == c else 0) - (gram[i][c] if r == i else 0) for c in range(n)]
            for r in range(n)]


def _refl_root(gram, root):
    """Reflection in an arbitrary root (coordinates): c -> c - (root . c) root."""
    n = len(gram)
    rg = [sum(root[k] * gram[k][c] for k in range(n)) for c in range(n)]
    return [[(1 if r == c else 0) - root[r] * rg[c] for c in range(n)] for r in range(n)]


def _prod(ms, n: int):
    out = _ident(n)
    for m in ms:
        out = _mat_mul(out, m)
    return out


def _preserves(gram, m) -> bool:
    mt = [list(r) for r in zip(*m, strict=True)]
    return _mat_mul(_mat_mul(mt, gram), m) == gram


def _fixed_roots(gram, m) -> int:
    """Number of roots r (norm 2, found by reflection closure) with m r = r."""
    n = len(gram)
    roots = {tuple(1 if j == i else 0 for j in range(n)) for i in range(n)}
    frontier = list(roots)
    refls = [_refl(gram, i) for i in range(n)]
    while frontier:
        new = []
        for r in frontier:
            for s in refls:
                v = tuple(sum(s[a][b] * r[b] for b in range(n)) for a in range(n))
                if v not in roots:
                    roots.add(v)
                    new.append(v)
        frontier = new
    fixed = [r for r in roots
             if tuple(sum(m[a][b] * r[b] for b in range(n)) for a in range(n)) == r]
    return len(roots), len(fixed)


def e8_tau():
    """Model A: Coxeter elements of the two orthogonal A2's {a1, a3} and {a6, a7} of E8."""
    return _prod([_refl(E8_GRAM, 0), _refl(E8_GRAM, 2), _refl(E8_GRAM, 5), _refl(E8_GRAM, 6)], 8)


def e8_iota():
    """Model B: -1 on the D4 {a2, a3, a4, a5}: reflections in a2, a3, a5 and a2 + a3 + 2 a4 + a5."""
    theta = [0, 1, 1, 2, 1, 0, 0, 0]
    return _prod([_refl(E8_GRAM, 1), _refl(E8_GRAM, 2), _refl(E8_GRAM, 4),
                  _refl_root(E8_GRAM, theta)], 8)


def d4_sigma():
    """Model A: an order-3 fixed-point-free automorphism of D4 (triality times a Weyl element):
    sigma^2 + sigma + 1 = 0.  Found by search over triality x W(D4) (192 elements)."""
    tri = [[0, 0, 0, 1], [0, 1, 0, 0], [1, 0, 0, 0], [0, 0, 1, 0]]  # a1 -> a3 -> a4 -> a1
    refls = [_refl(D4_GRAM, i) for i in range(4)]
    seen = {tuple(map(tuple, _ident(4)))}
    frontier = [_ident(4)]
    while frontier:
        new = []
        for w in frontier:
            for s in refls:
                v = _mat_mul(w, s)
                key = tuple(map(tuple, v))
                if key not in seen:
                    seen.add(key)
                    new.append(v)
        frontier = new
    assert len(seen) == 192
    for w in sorted(seen):
        sig = _mat_mul(tri, [list(r) for r in w])
        s2 = _mat_mul(sig, sig)
        if all(s2[i][j] + sig[i][j] + (1 if i == j else 0) == 0
               for i in range(4) for j in range(4)):
            return sig
    raise ValueError("no fixed-point-free order-3 automorphism")


def a2_rho():
    return _mat_mul(_refl(A2_GRAM, 0), _refl(A2_GRAM, 1))


def _glue_checks(gram, left, right, order: int) -> dict:
    """L + L(-1) glued along the diagonal: {(x, y) in L* + L*: x - y in L}, form x.x - y.y.
    Checks: unimodular, g = (left, right) preserves it, g^order = 1, and no order doubling:
    <v, g^{order/2} v> even on a basis (enough, since g^{order/2} is a symmetric involution)."""
    n = len(gram)
    gi = [[Fr(x) for x in row] for row in _inverse(gram)]
    basis = [([Fr(1 if j == i else 0) for j in range(n)], [Fr(0)] * n) for i in range(n)]
    basis += [(list(gi[i]), list(gi[i])) for i in range(n)]  # dual basis f_i, glued diagonally

    def form(u, v):
        return (sum(u[0][a] * gram[a][b] * v[0][b] for a in range(n) for b in range(n))
                - sum(u[1][a] * gram[a][b] * v[1][b] for a in range(n) for b in range(n)))

    def act(mats, v):
        ml, mr = mats
        return ([sum(ml[a][b] * v[0][b] for b in range(n)) for a in range(n)],
                [sum(mr[a][b] * v[1][b] for b in range(n)) for a in range(n)])

    def in_lattice(v):
        x, y = v
        gx = [sum(gram[a][b] * x[b] for b in range(n)) for a in range(n)]
        gy = [sum(gram[a][b] * y[b] for b in range(n)) for a in range(n)]
        return all(c.denominator == 1 for c in gx + gy + [x[a] - y[a] for a in range(n)])

    gm = [[form(u, v) for v in basis] for u in basis]
    det = _det(gm)
    gpow = (_ident(n), _ident(n))
    for _ in range(order):
        gpow = (_mat_mul(gpow[0], left), _mat_mul(gpow[1], right))
    half = (_ident(n), _ident(n))
    for _ in range(order // 2):
        half = (_mat_mul(half[0], left), _mat_mul(half[1], right))
    return {
        "unimodular": abs(det) == 1,
        "even": all(form(v, v) % 2 == 0 for v in basis),
        "preserved": all(in_lattice(act((left, right), v)) for v in basis),
        "order": gpow == (_ident(n), _ident(n)),
        "no_order_doubling": all(form(v, act(half, v)) % 2 == 0 for v in basis),
    }


def _inverse(m):
    n = len(m)
    a = [[Fr(x) for x in row] + [Fr(1 if i == j else 0) for j in range(n)]
         for i, row in enumerate(m)]
    for c in range(n):
        p = next(r for r in range(c, n) if a[r][c] != 0)
        a[c], a[p] = a[p], a[c]
        piv = a[c][c]
        a[c] = [x / piv for x in a[c]]
        for r in range(n):
            if r != c and a[r][c] != 0:
                f = a[r][c]
                a[r] = [x - f * y for x, y in zip(a[r], a[c], strict=True)]
    return [row[n:] for row in a]


def _det(m) -> Fr:
    a = [[Fr(x) for x in row] for row in m]
    n, d = len(a), Fr(1)
    for c in range(n):
        p = next((r for r in range(c, n) if a[r][c] != 0), None)
        if p is None:
            return Fr(0)
        if p != c:
            a[c], a[p] = a[p], a[c]
            d = -d
        d *= a[c][c]
        for r in range(c + 1, n):
            f = a[r][c] / a[c][c]
            a[r] = [x - f * y for x, y in zip(a[r], a[c], strict=True)]
    return d


def _neg(m):
    return [[-x for x in row] for row in m]


def lattice_checks() -> dict:
    """Both models are honest Narain asymmetric orbifolds (R180)."""
    tau, iota, sig, rho = e8_tau(), e8_iota(), d4_sigma(), a2_rho()
    out = {
        "tau_in_aut_e8": _preserves(E8_GRAM, tau),
        "tau_order3": _prod([tau] * 3, 8) == _ident(8),
        "tau_roots_fixed": _fixed_roots(E8_GRAM, tau),  # (240, 12): fixed lattice A2 + A2
        "iota_in_aut_e8": _preserves(E8_GRAM, iota),
        "iota_order2": _prod([iota] * 2, 8) == _ident(8),
        "iota_roots_fixed": _fixed_roots(E8_GRAM, iota),  # (240, 24): fixed lattice D4
        "sigma_in_aut_d4": _preserves(D4_GRAM, sig),
        "sigma_fixed_roots": _fixed_roots(D4_GRAM, sig),  # (24, 0)
        "rho_order3": _prod([rho] * 3, 2) == _ident(2),
        # model A glue: left sigma, right -sigma on D4(-1); model B: left -1, right -rho per A2
        "glue_A": _glue_checks(D4_GRAM, sig, _neg(sig), ORDER),
    }
    a22 = [[2, -1, 0, 0], [-1, 2, 0, 0], [0, 0, 2, -1], [0, 0, -1, 2]]
    rho2 = [[rho[0][0], rho[0][1], 0, 0], [rho[1][0], rho[1][1], 0, 0],
            [0, 0, rho[0][0], rho[0][1]], [0, 0, rho[1][0], rho[1][1]]]
    out["glue_B"] = _glue_checks(a22, _neg(_ident(4)), _neg(rho2), ORDER)
    # order doubling on the E8 summands: <v, g^3 v> = v . iota v (model B) must be even
    out["iota_even"] = all(sum(e[a] * E8_GRAM[a][b] * sum(iota[b][c] * e[c] for c in range(8))
                               for a in range(8) for b in range(8)) % 2 == 0
                           for e in _ident(8))
    return out


# ------------------------------------------------------------------ level matching, gravitini


def level_matching(model: Model) -> dict[int, bool]:
    """NSV level matching sector by sector: in the sector twisted by g^k (order N_k = 6/(k, 6)),
    N_k (L0 - L0bar) is an integer for every pair of left and right levels (NS and R) up to the
    first massive level.  The lattice part enters through the theta series of (Gamma^{g^k})*.
    Right movers: the R sector (its levels do not depend on the GSO phases; the GSO-projected NS
    levels coincide with them by the spacetime supersymmetry that g preserves)."""
    out = {}
    for k in range(1, ORDER):
        nk = ORDER // gcd(k, ORDER)
        left = left_series(model.template(k, 0)[0], Fr(1))
        right = set(right_template_series(-k % ORDER, 0, HALF, Fr(0), Fr(1)))
        out[k] = all(((el - er) * nk).denominator == 1 for el in left for er in right)
    return out


def left_untwisted_gravitino_traces(model: Model) -> dict[int, list[complex]]:
    """Tr(g^l) / Tr(1) on the would-be gravitini of the opposite chirality (left alpha^mu_{-1}|0>
    times a right twisted R ground state) in each left-untwisted sector g^k (R181)."""
    out = {}
    for k in model.left_untwisted_k:
        tr = []
        for ins in range(ORDER):
            vac = left_series(model.template(k, ins)[0], Fr(0)).get(Fr(-1), 0)
            r0 = right_template_series(-k % ORDER, ins, HALF, Fr(0), Fr(0)).get(Fr(0), 0)
            tr.append(-left_constant(model, k, ins) * right_constant_r(k, ins) * 4 * vac * r0)
        out[k] = [complex(round((t / tr[0]).real, 9), round((t / tr[0]).imag, 9)) for t in tr]
        out[k].insert(0, complex(round(tr[0].real, 9)))  # first entry: Tr(1), states
    return out


def right_twist_unimodularity() -> dict[str, Fr]:
    """R183: det(1 - g_R) on the right lattice.  It is 1 for both right twists (a symplectic Z_6
    rotation has eigenvalues e^{+-2 pi i/6}, |1 - e^{2 pi i/6}| = 1),
    so 1 - g_R is invertible over Z.
    If g_L were trivial (shape 1^24), (1 - g) Gamma inside Gamma would force Gamma_R^* = Gamma_R:
    an even unimodular definite lattice of rank 4, which does not exist (rank must be 0 mod 8)."""
    sig, rho = d4_sigma(), a2_rho()
    msig = _neg(sig)
    rho2 = [[rho[0][0], rho[0][1], 0, 0], [rho[1][0], rho[1][1], 0, 0],
            [0, 0, rho[0][0], rho[0][1]], [0, 0, rho[1][0], rho[1][1]]]
    mrho = _neg(rho2)
    return {name: _det([[(1 if i == j else 0) - m[i][j] for j in range(4)] for i in range(4)])
            for name, m in (("A: -sigma on D4", msig), ("B: -rho on A2^2", mrho))}
