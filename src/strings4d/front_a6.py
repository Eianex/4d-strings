"""Front A-6: the hypercharge floor, the vacuum and the origin of model B (front A-5).

Author: opus-5.5-high (2026-12-17). Note: notes/front-a-6.md (R1150-...). Issue #605.

Model B of front A-5 (R1145): N(A5^4 D4), diagonal spacetime plane, shift V = (SM element
(1,2,5)/6 in block 1, 0, 0, 0; d = (6, 2, 2, -2)/12). With one hypercharge it reads as exactly
three chiral Standard-Model families at k_Y = 25/3, but the search of front A-5 was not exhaustive.

1. ky_floor: an EXACT, COMPLETE minimum-norm search for a hypercharge. Y runs over a linear space
   of Cartan directions (the abelian part, or the whole commutant of SU(3)_c x SU(2)_L, which lets
   Y mix with the Cartans of SU(3)_F and of every hidden factor). The condition "the net chiral
   content under SU(3) x SU(2) x U(1)_Y is exactly n Standard-Model families, everything else
   vector-like or neutral" is a condition on the multiset of the numbers y_e = Y.q_e. Its solution
   set is a finite union of affine subspaces (flats of the arrangement {y_e = y_f}, {y_e = -y_f},
   {y_e = t}), and it is CLOSED: a cancellation that holds identically on a flat holds at every
   point of it. Best-first branch and bound over flats, ordered by their least norm, is therefore
   exact: at a flat that is not valid at its generic point, pick an affine function f whose formal
   net count differs from the target; at any valid point f must coincide with another function of
   its class (or its negative, for self-conjugate classes), with a target value or with 0, so the
   valid set lies in a finite union of hyperplanes and the branching is complete. The first valid
   flat popped from the heap realises the minimum k_Y = 2 |Y|^2 (roots of norm 2).

2. ky_window_needs: one-loop running with the model's own light extras (core_sixtyfour.ky_interval).

Coordinates are Cartesian (28 entries: four A5 blocks of 6, then D4), as in front_a5.
"""

from __future__ import annotations

import heapq
from collections import Counter, defaultdict
from fractions import Fraction as Fr

import sympy as sp

from strings4d import front_a5 as f5

MODEL_B = ((1, 2, 5), (6, 2, 2, -2))
MODEL_D = ((2, 1, 4), (6, 4, 4, -2))
PLANE = "diagonal"

# SM classes: highest weights ((SU(3) Dynkin), 2j)
Q32, Q3B2, T3, T3B, D12, S11 = ((1, 0), 1), ((0, 1), 1), ((1, 0), 0), ((0, 1), 0), ((0, 0), 1), \
    ((0, 0), 0)


def a5_of(t) -> tuple:
    return (f5.sm_block_vector(t), f5.Z6, f5.Z6, f5.Z6)


# ======================================================================= the hypercharge space

def _rat(x) -> Fr:
    r = sp.Rational(x)
    return Fr(int(r.p), int(r.q))


def gauge_factors(plane: str, a5, d4) -> dict[str, list[tuple[int, ...]]]:
    """Simple factors of the unbroken algebra as {label: roots (Cartesian integer vectors)}.
    Labels: 'c' (SU(3) colour) and 'L' (SU(2) isospin) of the SM block; otherwise
    '<type><rank>@<support>' with the support given by the blocks touched ('b1'..'b4', 'D4'),
    e.g. 'A2@D4' for SU(3)_F of model B, 'A5@b2' for the hidden SU(6)."""
    roots = f5.surviving_roots(plane, a5, d4)
    comps: list[set] = []
    for r in roots:
        hit = [c for c in comps if any(sum(x * y for x, y in zip(r, s, strict=True)) for s in c)]
        new = {r}.union(*hit)
        comps = [c for c in comps if c not in hit] + [new]
    blk = next(i for i, b in enumerate(a5) if f5.sm_pattern(b))
    col, iso, _ = f5.sm_indices(a5[blk])
    out = {}
    for c in comps:
        idx = {i for r in c for i, x in enumerate(r) if x}
        if idx <= {6 * blk + i for i in col}:
            out["c"] = sorted(c)
            continue
        if idx <= {6 * blk + i for i in iso}:
            out["L"] = sorted(c)
            continue
        sup = sorted({f"b{i // 6 + 1}" if i < 24 else "D4" for i in idx})
        n = len(c)
        rank = sp.Matrix(sorted(c)).rank()
        kind = "A" if n == rank * (rank + 1) else ("D" if n == 2 * rank * (rank - 1) else "?")
        lab = f"{kind}{rank}@{'+'.join(sup)}"
        while lab in out:
            lab += "'"
        out[lab] = sorted(c)
    return out


def y_space(plane: str, a5, d4, mixing="abelian") -> list[list[Fr]]:
    """Orthogonal (Cartesian metric) basis of the allowed hypercharge directions: the Cartan
    directions orthogonal to the plane and to the roots of every unbroken factor that Y must
    commute with. mixing = 'abelian' (Y commutes with every factor, front_a5.u1_basis),
    'commutant' (Y commutes only with SU(3)_c x SU(2)_L) or a collection of gauge_factors labels
    that Y may break (it then contains Cartan generators of those factors)."""
    facs = gauge_factors(plane, a5, d4)
    if mixing == "abelian":
        allowed: set = set()
    elif mixing == "commutant":
        allowed = set(facs) - {"c", "L"}
    else:
        allowed = set(mixing)
    cons = [list(r) for lab, rs in facs.items() if lab not in allowed for r in rs]
    cons += (f5.PLANES[plane]() * f5.CART).tolist()
    for b in range(4):
        cons.append([1 if 6 * b <= i < 6 * b + 6 else 0 for i in range(28)])
    rows = [[_rat(x) for x in v] for v in sp.Matrix(cons).nullspace()]
    out: list[list[Fr]] = []
    for v in rows:                                      # Gram-Schmidt, exact
        w = list(v)
        for u in out:
            c = sum(a * b for a, b in zip(w, u, strict=True)) / sum(a * a for a in u)
            w = [a - c * b for a, b in zip(w, u, strict=True)]
        out.append(w)
    return out


def broken_factors(plane: str, a5, d4, y) -> list[str]:
    """Labels of the unbroken factors whose roots are charged under the Cartesian vector y."""
    return [lab for lab, rs in gauge_factors(plane, a5, d4).items()
            if any(sum(a * b for a, b in zip(r, y, strict=True)) for r in rs)]


# ======================================================================= class data

def sm_classes_data(net_content: Counter, basis) -> dict:
    """Signed entries per SM class, charges as coordinate vectors on `basis` (so that
    y = sum_i x_i * charge_i with Y = sum_i x_i basis_i).

    Complex classes 'Q' ((3,2) vs (3bar,2)) and 'T' ((3bar,1) vs (3,1)): (R, q) -> (+1, q),
    (Rbar, q) -> (-1, -q), so the net number of R at hypercharge y is the signed count at y.
    Self-conjugate classes 'L' ((1,2)) and 'E' ((1,1)): unsigned entries; the net count of y is
    #(y) - #(-y). Other representations (adjoints, hidden-only) must be absent from the net."""
    data: dict[str, list] = {"Q": [], "T": [], "L": [], "E": []}
    other = Counter()
    for (hw, rem), n in net_content.items():
        ch = tuple(sum(a * b for a, b in zip(rem, u, strict=True)) for u in basis)
        neg = tuple(-x for x in ch)
        if hw == Q32:
            data["Q"] += [(1, ch)] * n
        elif hw == Q3B2:
            data["Q"] += [(-1, neg)] * n
        elif hw == T3B:
            data["T"] += [(1, ch)] * n
        elif hw == T3:
            data["T"] += [(-1, neg)] * n
        elif hw == D12:
            data["L"] += [(1, ch)] * n
        elif hw == S11:
            data["E"] += [(1, ch)] * n
        else:
            other[hw] += n
    data["other"] = other
    return data


def targets(n: int, orient: int) -> dict:
    """Formal net counts {value: count} per class for n families. orient = +1: helicity states
    are (3,2,1/6), (3bar,1,-2/3), (3bar,1,1/3), (1,2,-1/2), (1,1,1); orient = -1: all conjugated.
    For self-conjugate classes the antisymmetrised count #(y) - #(-y) is given for y and -y."""
    s = orient
    q = {Fr(1, 6): n * s}                        # signed convention: conjugation flips the sign
    t = {Fr(-2, 3): n * s, Fr(1, 3): n * s}
    lval, eval_ = Fr(-1, 2) * s, Fr(1) * s
    return {"Q": q, "T": t, "L": {lval: n, -lval: -n}, "E": {eval_: n, -eval_: -n}}


# ======================================================================= affine machinery

class Flat:
    """Affine subspace {x : A x = b} of R^m in RREF; parametrised as x = x0 + N t."""

    def __init__(self, m: int, rows=()):
        self.m = m
        self.rows: list[list[Fr]] = []     # augmented rows [a | b], RREF
        self.ok = True
        for r in rows:
            self.add(r)

    def copy(self) -> Flat:
        f = Flat(self.m)
        f.rows = [list(r) for r in self.rows]
        f.ok = self.ok
        return f

    def add(self, row) -> bool:
        """Add a·x = b (row = a + [b]); False if inconsistent. Returns True if it cut the flat."""
        r = list(row)
        for p in self.rows:
            c = next(i for i in range(self.m) if p[i] != 0)
            if r[c] != 0:
                k = r[c]
                r = [x - k * y for x, y in zip(r, p, strict=True)]
        piv = next((i for i in range(self.m) if r[i] != 0), None)
        if piv is None:
            if r[-1] != 0:
                self.ok = False
            return False
        inv = 1 / r[piv]
        r = [x * inv for x in r]
        new = []
        for p in self.rows:
            if p[piv] != 0:
                k = p[piv]
                p = [x - k * y for x, y in zip(p, r, strict=True)]
            new.append(p)
        new.append(r)
        new.sort(key=lambda p: next(i for i in range(self.m) if p[i] != 0))
        self.rows = new
        return True

    def key(self) -> tuple:
        return tuple(tuple(r) for r in self.rows)

    def param(self):
        """(x0, N) with x = x0 + sum_k t_k N[k]."""
        pivs = [next(i for i in range(self.m) if p[i] != 0) for p in self.rows]
        free = [i for i in range(self.m) if i not in pivs]
        x0 = [Fr(0)] * self.m
        for p, c in zip(self.rows, pivs, strict=True):
            x0[c] = p[-1]
        ns = []
        for fc in free:
            v = [Fr(0)] * self.m
            v[fc] = Fr(1)
            for p, c in zip(self.rows, pivs, strict=True):
                v[c] = -p[fc]
            ns.append(v)
        return x0, ns


def least_norm(flat: Flat, g: list[Fr]):
    """Point of the flat of least sum_i g_i x_i^2 (g = diagonal metric)."""
    x0, ns = flat.param()
    k = len(ns)
    if k == 0:
        return x0
    M = [[sum(g[i] * ns[a][i] * ns[b][i] for i in range(flat.m)) for b in range(k)]
         for a in range(k)]
    r = [-sum(g[i] * ns[a][i] * x0[i] for i in range(flat.m)) for a in range(k)]
    sol = f5._solve(M, r)
    t = sol[0]
    return [x0[i] + sum(t[a] * ns[a][i] for a in range(k)) for i in range(flat.m)]


def _affine(q, x0, ns) -> tuple:
    """y = q.x on the flat as (constant, coefficients on t)."""
    return (sum(a * b for a, b in zip(q, x0, strict=True)),
            tuple(sum(a * b for a, b in zip(q, v, strict=True)) for v in ns))


def _neg(fn):
    return (-fn[0], tuple(-x for x in fn[1]))


def _is_const(fn) -> bool:
    return not any(fn[1])


def class_functions(data: dict, x0, ns) -> dict:
    """{class: {function: (formal signed count, representative ambient charge)}} on the flat.
    Self-conjugate classes are antisymmetrised (f and -f with opposite counts; f = 0 dropped)."""
    out = {}
    for cls in ("Q", "T", "L", "E"):
        tab: dict = {}
        for s, q in data[cls]:
            fn = _affine(q, x0, ns)
            if cls in ("L", "E"):
                nf = _neg(fn)
                if fn == nf:
                    continue                       # identically zero
                c, r = tab.get(fn, (0, q))
                tab[fn] = (c + 1, r)
                c, r = tab.get(nf, (0, tuple(-x for x in q)))
                tab[nf] = (c - 1, r)
            else:
                c, r = tab.get(fn, (0, q))
                tab[fn] = (c + s, r)
        out[cls] = tab
    return out


def formal_mismatch(funcs: dict, tgt: dict, k: int):
    """[(class, function, excess, representative charge)] where the formal net count minus the
    target is non-zero (k = number of flat parameters)."""
    bad = []
    zero = (Fr(0),) * k
    for cls in ("Q", "T", "L", "E"):
        cnt = Counter({fn: c for fn, (c, _) in funcs[cls].items()})
        for val, n in tgt[cls].items():
            cnt[(val, zero)] -= n
        for fn, n in cnt.items():
            if n:
                bad.append((cls, fn, n, funcs[cls].get(fn, (0, None))[1]))
    return bad


def _branches(funcs, tgt, cls, fn, qrep):
    """Hyperplanes (rows a.x = b in the ambient coordinates) one of which must hold at any valid
    point where the formal excess at fn is not realised: fn coincides with another function of
    the class (or its negative for self-conjugate classes, already in the table), a target value,
    or 0 (self-conjugate classes)."""
    out = []
    tab = funcs[cls]
    consts = list(tgt[cls]) + ([Fr(0)] if cls in ("L", "E") else [])
    if qrep is not None:
        if not _is_const(fn):
            for c in consts:
                out.append(list(qrep) + [c])
        for g, (_, q) in tab.items():
            if g == fn or g[1] == fn[1]:
                continue                           # same, or parallel: never equal on the flat
            out.append([a - b for a, b in zip(qrep, q, strict=True)] + [Fr(0)])
    else:                                          # a target value with a missing count
        for g, (_, q) in tab.items():
            if not _is_const(g):
                out.append(list(q) + [fn[0]])
    return out


def ky_floor(data: dict, n: int = 3, bound: Fr | None = None, max_nodes: int = 200000,
             all_below: bool = False):
    """Exact minimum of k_Y = 2|Y|^2 over hypercharges giving exactly n SM families with no
    chiral exotics (both orientations). data: sm_classes_data output plus 'g' (diagonal metric of
    the orthogonal basis). Returns dict(k=..., x=..., orient=..., nodes=..., complete=bool,
    flats=[(k, orient, x)] if all_below). k = None if no valid Y with k <= bound exists."""
    g = data["g"]
    m = len(g)
    if data["other"]:
        return {"k": None, "x": None, "orient": None, "nodes": 0, "complete": True,
                "reason": f"non-SM net representations {dict(data['other'])}"}
    heap: list = []
    seen = set()
    cnt = 0
    for orient in (1, -1):
        fl = Flat(m)
        heapq.heappush(heap, (Fr(0), cnt, orient, fl))
        cnt += 1
    nodes = 0
    found = []
    best = None
    while heap:
        kb, _, orient, fl = heapq.heappop(heap)
        if bound is not None and kb > bound:
            break
        if best is not None and kb > best and not all_below:
            break
        nodes += 1
        if nodes > max_nodes:
            return {"k": best, "x": found[0][2] if found else None, "nodes": nodes,
                    "complete": False, "orient": found[0][1] if found else None,
                    "flats": found}
        tgt = targets(n, orient)
        x0, ns = fl.param()
        funcs = class_functions(data, x0, ns)
        bad = formal_mismatch(funcs, tgt, len(ns))
        if not bad:
            x = least_norm(fl, g)
            k = 2 * sum(g[i] * x[i] * x[i] for i in range(m))
            found.append((k, orient, x))
            if best is None:
                best = k
            if not all_below:
                break
            continue
        # branch on the mismatched function with the fewest options (smallest class first)
        choice = None
        first = bad[0][0]
        for cls, fn, _, qrep in bad:
            if cls != first:
                break
            br = _branches(funcs, tgt, cls, fn, qrep)
            if choice is None or len(br) < len(choice):
                choice = br
                if len(br) <= 1:
                    break
        for row in choice:
            child = fl.copy()
            if not child.add(row) or not child.ok:
                continue
            key = (orient, child.key())
            if key in seen:
                continue
            seen.add(key)
            x = least_norm(child, g)
            k = 2 * sum(g[i] * x[i] * x[i] for i in range(m))
            if bound is not None and k > bound:
                continue
            heapq.heappush(heap, (k, cnt, orient, child))
            cnt += 1
    found.sort(key=lambda t: t[0])
    return {"k": found[0][0] if found else None, "x": found[0][2] if found else None,
            "orient": found[0][1] if found else None, "nodes": nodes, "complete": True,
            "flats": found}


def prepare(net_content: Counter, plane: str, a5, d4, mixing="abelian") -> dict:
    basis = y_space(plane, a5, d4, mixing)
    data = sm_classes_data(net_content, basis)
    data["g"] = [sum(a * a for a in u) for u in basis]
    data["basis"] = basis
    return data


def y_vector(data: dict, x) -> list[Fr]:
    """Cartesian hypercharge vector from coordinates x on the orthogonal basis."""
    return [sum(x[i] * data["basis"][i][j] for i in range(len(x))) for j in range(28)]


def hypercharge_content(net_content: Counter, y: list[Fr]) -> Counter:
    """{(hw, y): multiplicity} of the net content under a Cartesian hypercharge vector."""
    out = Counter()
    for (hw, rem), n in net_content.items():
        out[(hw, sum(a * b for a, b in zip(rem, y, strict=True)))] += n
    return out


def check_reading(net_content: Counter, y: list[Fr], n: int = 3) -> tuple[int, Counter]:
    """(number of chiral exotics, their content) after removing n SM families (either
    orientation) and neutral singlets; uses front_a5._sm_check."""
    best = None
    for s in (1, -1):
        cy = Counter()
        for (hw, yy), m in hypercharge_content(net_content, y).items():
            (p, q), j = hw
            if s == 1:
                cy[(hw, yy)] += m
            else:
                cy[(((q, p), j), -yy)] += m
        r = f5._sm_check(cy, n)
        if best is None or r[0] < best[0]:
            best = r
    return best


# ======================================================================= light extras and running

def vector_like_menu(total: Counter, y: list[Fr], n: int = 3) -> Counter:
    """Vector-like pairs under SU(3) x SU(2) x U(1)_Y of the full massless spectrum `total`
    (front_a5.full()['total'], helicity +1/2 states), after removing n chiral SM families:
    {(d3, d2, |y|): number of pairs}. Gauginos ((8,1) and (1,3) at y = 0) and neutral singlets are
    skipped. Pairs: (R, y) with (Rbar, -y); for self-conjugate R, (R, y) with (R, -y)."""
    cy = hypercharge_content(total, y)
    dims = {((1, 0), 1): (3, 2), ((0, 1), 1): (3, 2), ((1, 0), 0): (3, 1), ((0, 1), 0): (3, 1),
            ((0, 0), 1): (1, 2), ((0, 0), 0): (1, 1)}
    out = Counter()
    done = set()
    for (hw, yy), m in cy.items():
        if hw not in dims or (hw, yy) in done:
            continue
        (p, q), j = hw
        partner = (((q, p), j), -yy)
        done.add((hw, yy))
        done.add(partner)
        if hw == ((0, 0), 0) and yy == 0:
            continue
        pairs = min(m, cy.get(partner, 0)) if partner != (hw, yy) else m // 2
        if pairs:
            d3, d2 = dims[hw]
            out[(d3, d2, abs(yy))] += pairs
    return out


def running_menu(menu: Counter, kind: str = "vl") -> tuple[dict, dict]:
    """(menu, counts) for core_sixtyfour.ky_interval from vector_like_menu: one entry per type."""
    m, c = {}, {}
    for (d3, d2, y), k in sorted(menu.items()):
        name = f"({d3},{d2},{y})"
        m[name] = (d3, d2, y, kind)
        c[name] = k
    return m, c


def fractional_colourless(total: Counter, y: list[Fr], plane: str, a5, d4) -> tuple[int, int]:
    """(number of colourless states with fractional electric charge Q = T3 + Y, number of those
    that carry no weight of any non-abelian factor left unbroken by y): the second are the ones a
    hidden confining force cannot bind (a weight orthogonal to every root is counted as a
    singlet)."""
    unb = [r for lab, rs in gauge_factors(plane, a5, d4).items() if lab not in ("c", "L")
           for r in rs if sum(a * b for a, b in zip(r, y, strict=True)) == 0]
    tot = free = 0
    for (hw, rem), n in total.items():
        (p, q), j = hw
        if (p, q) != (0, 0):
            continue
        yy = sum(a * b for a, b in zip(rem, y, strict=True))
        if all((yy + Fr(m, 2)).denominator == 1 for m in range(-j, j + 1, 2)):
            continue
        tot += n * (j + 1)
        if not any(sum(a * b for a, b in zip(r, rem, strict=True)) for r in unb):
            free += n * (j + 1)
    return tot, free


# ======================================================================= couplings (Q2)

def chiral_states(plane: str, a5, d4, orb=None, spec=None) -> list[tuple[int, tuple, tuple]]:
    """Helicity +1/2 states as (sector, Cartesian left weight, internal right weight r_f) - one
    left-chiral superfield per state (the scalar has r_b = r_f + s, s the gaugino weight)."""
    if orb is None:
        orb = f5.shift_model(plane, a5, d4)
    if spec is None:
        spec = f5.fa.spectrum(orb)
    conv = f5.cartesian_map(plane, orb)
    out = []
    for a, st in spec.items():
        for (ch, r, _), n in st.items():
            if r[0] == f5.HALF:
                w = f5._cart(conv, ch)
                out += [(a, w, tuple(r[1:]))] * n
    return out


def gaugino_weight(orb, spec) -> tuple:
    """Internal right weight s of the untwisted gaugino (charge 0, r.v integral)."""
    for (ch, r, pl2), _ in spec[0].items():
        if any(ch) or pl2 or r[0] != f5.HALF:
            continue
        if sum(x * y for x, y in zip(r, orb.v, strict=True)).denominator == 1:
            return tuple(r[1:])
    raise ValueError("no gaugino")


# ======================================================================= origin (Q3)

def plane_blocks_cycles_ok(cycles) -> bool:
    """A block permutation can fix the diagonal plane only if it moves at most the three
    coordinates {0, 1, 2} of the block (the plane lives on coordinates 3, 4, 5 of blocks 3, 4):
    cycle types (1^6), (2,1^4), (3,1^3)."""
    return sum(c for c in cycles if c > 1) <= 3 and sorted(cycles).count(1) >= 3


def diagonal_weyl_profiles() -> list:
    """6A-shaped Weyl profiles (frame_profiles) with at least two blocks able to fix the
    diagonal plane (so some assignment of blocks 3 and 4 fixes it)."""
    from strings4d.niemeier_a5d4 import frame_profiles
    return [(left, right) for left, right in frame_profiles()
            if sum(plane_blocks_cycles_ok(b) for b in left) >= 2]


def su6_block_possible(cycles) -> bool:
    """A lift V = Kostant + mu leaves a whole SU(6) block unbroken only if the six entries are
    equal mod 1, i.e. only for the identity (1^6): inside an l-cycle the Kostant entries differ by
    multiples of 1/l."""
    return all(c == 1 for c in cycles)


def _sm_label(w, y, col, iso, blk) -> tuple:
    """(colour tag, SU(2) doublet?, y) of a weight: colour tag from the colour entries' deviation
    from their mean (+1 for a 3 weight, -1 for a 3bar weight, 0 singlet, 9 otherwise); doublet if
    the two isospin entries differ by exactly 1."""
    c = [w[6 * blk + i] for i in col]
    mean = sum(c) / 3
    dev = sorted(x - mean for x in c)
    tag = 0
    if dev == [Fr(-1, 3), Fr(-1, 3), Fr(2, 3)]:
        tag = 1
    elif dev == [Fr(-2, 3), Fr(1, 3), Fr(1, 3)]:
        tag = -1
    elif any(dev):
        tag = 9
    i0, i1 = (w[6 * blk + i] for i in iso)
    return tag, abs(i0 - i1) == 1, y


def trilinear_couplings(states, y, a5, want, s_int, extra=None):
    """Superpotential terms among chiral states with SM labels `want` (three (tag, doublet, y)
    triples, see _sm_label) allowed by the two rules we can state exactly here: gauge invariance
    (the weights sum to zero in all 28 Cartesian entries: every U(1), the colour and isospin
    contraction and every hidden factor) and the sector rule (sectors sum to 0 mod 6). Gauginos
    (r_f = s_int) are excluded. extra: optional state indices allowed as a fourth field (quartic
    terms want[0] want[1] want[2] S). The R-symmetry (H-momentum) rule of this asymmetric
    orbifold is NOT imposed: the phases of the twisted right-moving ground states under the
    separate A2 and D4 Coxeter rotations were not derived. Returns [(sectors, state indices)]."""
    blk = next(i for i, b in enumerate(a5) if f5.sm_pattern(b))
    col, iso, _ = f5.sm_indices(a5[blk])
    lab = []
    for _, w, _ in states:
        yy = sum(p * q for p, q in zip(w, y, strict=True))
        lab.append(_sm_label(w, yy, col, iso, blk))
    groups = [[i for i, L in enumerate(lab) if L == t and tuple(states[i][2]) != tuple(s_int)]
              for t in want]
    third = defaultdict(list)
    lasts = [(k,) for k in groups[2]]
    if extra is not None:
        lasts = [(k, e) for k in groups[2] for e in extra]
    for tup in lasts:
        tot = [sum(states[k][1][c] for k in tup) for c in range(28)]
        third[tuple(tot)].append(tup)
    out = []
    for i in groups[0]:
        for j in groups[1]:
            need = tuple(-(p + q) for p, q in zip(states[i][1], states[j][1], strict=True))
            for tup in third.get(need, ()):
                idx = (i, j) + tup
                sec = tuple(states[x][0] for x in idx)
                if sum(sec) % 6 == 0:
                    out.append((sec, idx))
    return out


def y_neutral_singlets(states, y, a5, s_int) -> list[int]:
    """Indices of non-gaugino SM singlets with zero hypercharge."""
    blk = next(i for i, b in enumerate(a5) if f5.sm_pattern(b))
    col, iso, _ = f5.sm_indices(a5[blk])
    return [i for i, (_, w, r) in enumerate(states) if tuple(r) != tuple(s_int)
            and _sm_label(w, sum(p * q for p, q in zip(w, y, strict=True)), col, iso, blk)
            == (0, False, 0)]
