# ruff: noqa: E501, E741
r"""A5^4 D4 a 17 (k_Y = 11/3, whole charges, plane triangle Q u H_u), written in full: neutral superpotential with 3 and 4 fields, gauge action, D-terms and mass matrices  (task relations-13, part 1)

Hidden group SU(2)_A x SU(2)_B x SU(3)_A x SU(3)_B x SO(8) x U(1)^r (nothing massless feels SO(8)).  First index of every array = copy (plane or fixed point).
planes  a b g (1)  c (3B)  d (2A)  e (2A,3bB)  f (2B);  T0  A0 B0 D0 (3A)  C0 (3B);  T1  X1 (2A,3bA)  B1 (3A)  D1 (2A)  E1 (2B)  S1;  T2  Y2 (2B,3bB)  C2 (3B)  S2  D2 (2A)  E2 (2B)  F2 (3A).
The list of terms comes from the charges (`check_terms`), the tensors from asym_planes2_tensors.  Every quartic coefficient has size 1 in units of one constant K, computed from the charges (gamma functions); the relative signs of nine mass terms are not computed.
Run: python relations13_a17.py            (prints the terms, checks them and the coefficients against the string; writes data/relations13_a17.json)
"""
import itertools
import json
import pathlib
from collections import Counter
from math import gamma

import numpy as np
from asym_planes2_strings import NAME, String
from asym_planes2_tensors import EPS, C

DATA = pathlib.Path(__file__).parents[1] / "data"
FILE = DATA / "relations13_a17.json"
J = np.array([[0, 1.], [-1, 0]])
SHAPE = {"a": (), "b": (), "g": (), "c": ("3B",), "d": ("2A",), "e": ("2A", "3bB"), "f": ("2B",), "A0": ("3A",), "B0": ("3A",), "D0": ("3A",), "C0": ("3B",),
         "X1": ("2A", "3bA"), "B1": ("3A",), "D1": ("2A",), "E1": ("2B",), "S1": (), "Y2": ("2B", "3bB"), "C2": ("3B",), "S2": (), "D2": ("2A",), "E2": ("2B",), "F2": ("3A",)}
MATTER = {"Q": (), "P": (), "Ha": ("3bB",), "Hb": (), "H2": (), "uU": (), "u2": (), "u0": (), "da": (), "db": (), "d1": (), "dbar": ("2B",), "ubar": ("2A",), "L0": ("2A", "2B"), "L2": ("3bA",)}
CLASS = {"Q": -1, "P": -1, "Ha": 1, "Hb": 1, "H2": 2, "uU": -1, "u2": 2, "u0": 0, "da": 0, "db": 0, "d1": 1, "dbar": 1, "ubar": 2, "L0": 0, "L2": 2}
W = ["a b g", "e c d", "A0 B0 D0", "X1 B1 D1", "Y2 C2 E2", "a A0 B1 F2", "b B0 X1 D2", "d B0 X1 S2", "e D0 X1 C2", "e C0 X1 F2", "f C0 S1 Y2", "g C0 E1 Y2"]
MASS = ["P L0 D1 E2", "P L0 E1 D2", "e L0 Ha Y2", "d L0 Hb E2", "f L0 Hb D2", "d L0 E1 H2", "f L0 D1 H2", "P D0 S1 L2", "c A0 Ha L2", "g D0 Hb L2", "F2 H2 L2",
        "uU A0 X1 ubar", "ubar u2 D2", "d u0 S1 ubar", "g u0 D1 ubar", "c da dbar Y2", "b db dbar E2", "f db dbar S2", "dbar d1 E1",
        "Q uU P", "Q C0 Ha u2", "Q u0 Ha C2", "Q db B1 L2", "Q B0 d1 L2"]


def klass(k):
    return CLASS.get(k, int(k[1]) if len(k) == 2 and k not in MATTER else -1)


def subs(term):
    """einsum subscripts of one term: copies with eps or C (order plane, class 0, 1, 2), SU(2) with J, SU(3) with delta or eps; returns (fields, subscripts, operators)."""
    f = term.split()
    copy = "ijkl"[:len(f)]
    want = [-1, 0, 1, 2] if len(f) == 4 else None
    assert want is None or [klass(k) for k in f] == want, term
    ops, lab = [EPS if len(f) == 3 else C], [copy]
    idx = [[c] for c in copy]
    it = iter("mnopqrstuvwxyz")
    for grp in ("2A", "2B", "3A", "3B"):
        at = [(i, r) for i, k in enumerate(f) for r in {**SHAPE, **MATTER}[k] if r[:2] in (grp, grp[0] + "b") and r[-1] == grp[-1] and r[0] == grp[0]]
        if not at:
            continue
        if grp[0] == "2":
            assert len(at) == 2
            a, b = next(it), next(it)
            ops.append(J)
            lab.append(a + b)
            use = (a, b)
        elif len(at) == 2:
            assert at[0][1] != at[1][1], term
            use = (next(it), next(it))
            ops.append(np.eye(3))
            lab.append("".join(use))
        else:
            assert len(at) == 3 and len({r for _, r in at}) == 1, term
            use = tuple(next(it) for _ in range(3))
            ops.append(EPS)
            lab.append("".join(use))
        for (i, r), u in zip(at, use, strict=True):
            idx[i].append((({**SHAPE, **MATTER}[f[i]]).index(r), u))
    out = ["".join([z[0], *[u for _, u in sorted(z[1:])]]) for z in idx]
    return f, lab, ops, out


def full(term):
    f, lab, ops, idx = subs(term)
    return f, np.einsum(",".join(lab) + "->" + "".join(idx), *ops, optimize=True).reshape([3 * int(np.prod([int(r[0]) for r in SIZES[k]], dtype=int)) for k in f])


SIZES = {**SHAPE, **MATTER}
FULL = {t: full(t) for t in W + MASS}


def slot(term, keep, x, coef):
    """The tensor of the term with the fields of x put in, open for the fields `keep` (positions)."""
    f, T = FULL[term]
    for i in reversed(range(len(f))):
        if i not in keep:
            T = np.tensordot(T, x[f[i]].ravel(), (i, 0))
    if len(keep) == 2 and keep[0] > keep[1]:
        T = T.T
    return coef * T.reshape([3 if j == 0 else int(SIZES[f[k]][j - 1][0]) for k in keep for j in range(len(SIZES[f[k]]) + 1)])


def dW(x, co):
    out = {k: np.zeros((3, *(int(r[0]) for r in s)), complex) for k, s in SHAPE.items()}
    for t in W:
        f = t.split()
        for i, k in enumerate(f):
            out[k] += slot(t, [i], x, co[t])
    return out


def block(x, co, rows, cols):
    """Mass matrix rows x cols from the terms of MASS."""
    size = lambda k: 3 * int(np.prod([int(r[0]) for r in MATTER[k]], dtype=int))  # noqa: E731
    M = [[np.zeros((size(r), size(c)), complex) for c in cols] for r in rows]
    for t in MASS:
        f = t.split()
        if "Q" in f and "Q" not in rows:
            continue
        for (i, r), (j, c) in itertools.product(enumerate(rows), enumerate(cols)):
            if r in f and c in f:
                M[i][j] += slot(t, [f.index(r), f.index(c)], x, co[t]).reshape(size(r), size(c))
    return np.block(M)


def string():
    o = json.loads(FILE.read_text())
    return String("A5^4D4 a", o["x"], o["w"]), o


# product of the colour and weak weights of the plane state with the point that closes the index (the stored charges leave them out)
SEEN = {("uU", "ubar"): -2 / 3, ("P", "L0"): -1 / 2, ("P", "L2"): -1 / 2, ("Q", "u2"): -2 / 3, ("Q", "u0"): -2 / 3, ("Q", "db"): -2 / 3, ("Q", "d1"): -2 / 3, ("Q", "Ha"): -1 / 2, ("Q", "L2"): -1 / 2}


def coefficients(charge):
    """G(1+a) G(1+b) G(1+c) / G(1/3)^3 for every four-field term, a b c the products of the plane charge with the points; the states are chosen so that the charges cancel."""
    out = {}
    for t in W + MASS:
        f = t.split()
        if len(f) == 3:
            out[t] = 1.
            continue
        got = set()
        for ch in itertools.product(*[charge[k] for k in f]):
            if np.abs(sum(ch)).max() < 1e-6:
                v = [float(ch[0] @ c) + SEEN.get((f[0], k), 0) for c, k in zip(ch[1:], f[1:], strict=True)]
                assert max(abs(3 * z - round(3 * z)) for z in v) < 1e-6 and abs(sum(v) + 2) < 1e-6, (t, v)
                got.add(round(float(np.prod([gamma(1 + round(3 * z) / 3) for z in v]) / gamma(1 / 3)**3), 6))
        assert len({abs(z) for z in got}) == 1, (t, got)               # one invariant of the hidden group: the same size for all its components
        out[t] = abs(got.pop())
    return out


def assign(s):
    """Names -> list of charges, matched by the list of terms (unique)."""
    from asym_planes_lattice import algebra, states
    o = json.loads(FILE.read_text())
    r, k, _ = states("A5^4D4", 1, [np.array(v) for v in o["x"]])
    roots = np.vstack([a for _, a in algebra(r[k == 0])])
    roots = np.vstack([roots, -roots])
    mult = {}
    for sp, b in s.st.items():
        left = set(range(len(b)))
        while left:
            orb, fr = [], [left.pop()]
            while fr:
                j = fr.pop()
                orb.append(j)
                near = [m for m in left if b[m][2] == b[j][2] and any(np.abs(b[m][1] - b[j][1] - q).max() < 1e-6 for q in roots)]
                left -= set(near)
                fr += near
            mult.setdefault((sp, b[orb[0]][2]), []).append([b[m][1] for m in sorted(orb)])
    return mult


KEY = {"Q": ("Q", 0), "P": ("H_u", 0), "Ha": ("H_u", 0), "Hb": ("H_u", 0), "H2": ("H_u", 0), "uU": ("u", 0), "u2": ("u", 0), "u0": ("u", 0), "da": ("d", 0), "db": ("d", 1), "d1": ("d", 0), "dbar": ("~d", 0), "ubar": ("~u", 0), "L0": ("L or H_d", 0), "L2": ("L or H_d", 0)}


def charges(s):
    """Match the multiplets of the string with the names: sizes first, then the terms fix the rest."""
    m = assign(s)
    size = lambda k: int(np.prod([int(r[0]) for r in {**SHAPE, **MATTER}[k]], dtype=int))  # noqa: E731
    out = {k: next(iter([z for z in m[KEY[k][0], CLASS[k]] if len(z) == size(k)][KEY[k][1]:])) for k in MATTER}
    pools = {k: [z for z in m["N", klass(k)] if len(z) == size(k)] for k in SHAPE}
    names = list(SHAPE)
    mean = lambda z: np.mean(z, 0)  # noqa: E731

    def ok(done):
        for t in W + MASS:
            f = t.split()
            if all(k in done for k in f) and np.abs(sum(mean(done[k]) for k in f)).max() > 1e-6:
                return False
        return True

    def go(done, rest):
        if not rest:
            return [done]
        k = rest[0]
        r = []
        for z in pools[k]:
            if any(z is v for v in done.values()):
                continue
            d = {**done, k: z}
            if ok(d):
                r += go(d, rest[1:])
        return r
    order = sorted(names, key=lambda k: (len(pools[k]), k))
    best = go(out, order)
    if not best:                                                       # the two d of class 0 may be exchanged
        out["da"], out["db"] = out["db"], out["da"]
        best = go(out, order)
    return best


if __name__ == "__main__":
    if not FILE.exists():
        from m25_paper_model import make
        w = [.5, .5, -.5, .5, -.5, -.5] + [0.] * 6 + [.5] * 3 + [-.5] * 3 + [0.] * 10
        FILE.write_text(json.dumps({"case": "A5^4D4 a", "kind": 17, "x": make(17, "A5^4D4 a"), "w": w}) + "\n")
    s, o = string()
    b = charges(s)
    print("assignments compatible with every term:", len(b), {k: len(v) for k, v in b[0].items()})
    # completeness: every neutral 3- and 4-field combination of multiplets allowed by charge is in the list
    ch = b[0]
    N = list(SHAPE)
    found = Counter()
    mean = {k: np.mean(v, 0) for k, v in ch.items()}
    for n in (3, 4):
        for t in itertools.combinations_with_replacement(N, n):
            if np.abs(sum(mean[k] for k in t)).max() < 1e-6:
                S = [np.zeros(len(mean["a"]))]
                for k in t:
                    S = [p + q for p in S for q in ch[k]]
                if min(np.abs(p).max() for p in S) < 1e-6:
                    found[tuple(sorted(t))] += 1
    print("terms of W by charges:", len(found), "equal to the list:", set(found) == {tuple(sorted(t.split())) for t in W})
    co = coefficients(ch)
    print({t: round(v, 4) for t, v in co.items() if len(t.split()) == 4})
    o |= {"coefficients": co, "charges": {k: np.round(v, 9).tolist() for k, v in ch.items()}, "A": s.A.tolist()}
    FILE.write_text(json.dumps(o) + "\n")
    assert NAME
