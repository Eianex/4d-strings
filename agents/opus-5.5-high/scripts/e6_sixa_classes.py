"""All automorphisms of N(E6^4) with the 6A frame shape 1^2 2^2 3^2 6^2 (task sixa-exchange, #606).

O(N(E6^4)) = W(E6)^4 . G, G = automorphisms (permutation times signs) of the tetracode, order 48; a sign
-1 on a block is -1 = (diagram automorphism) x (Weyl element). An element is a permutation with signs
and Weyl parts; W(E6)^4 conjugation moves the Weyl parts of a cycle onto one block, so a class is
(class of the element of G, one W-class of the monodromy per cycle), up to the centraliser in G.
The characteristic polynomial of a cycle of length l is P(x^l), P that of its monodromy.
For Z6-I the spacetime plane K is an A2 of roots fixed by w (R1441), so it lies in one block of cycle
length one; K is taken up to the centraliser of the block element in W(E6).
D_1^2 = 3888 / det I, I = N^w ∩ K^perp. `h1`: n.w^3 n even on L = N ∩ K^perp (no doubling of the order);
`matched`: 3 q^2 integer on I* (level matching without a shift).
Run: PYTHONPATH=src python FILE [json]
"""

import itertools
import json
import sys
from collections import Counter, defaultdict

import numpy as np

from strings4d import niemeier_e6 as ne
from strings4d.leech import _int_row_reduce

C = np.array(ne.E6_CARTAN.tolist(), int)
ROOTS = np.array(ne.roots_e6(), int)
C24 = np.kron(np.eye(4, dtype=int), C)
FRAME = (8, 4, 4, 2)                                          # Phi1, Phi2, Phi3, Phi6
PHI = {1: (1, -1), 2: (1, 1), 3: (1, 1, 1), 6: (1, -1, 1), 4: (1, 0, 1), 5: (1, 1, 1, 1, 1),
       9: (1, 0, 0, 1, 0, 0, 1), 12: (1, 0, -1, 0, 1), 8: (1, 0, 0, 0, 1), 18: (1, 0, 0, -1, 0, 0, 1), 10: (1, -1, 1, -1, 1)}


def reflections():
    return [np.eye(6, dtype=int) - np.outer(C @ r, r) for r in np.eye(6, dtype=int)]


def weyl_elements():
    """All 51840 elements of W(E6), int8 arrays (rows = images)."""
    gens = np.array(reflections())
    seen = {np.eye(6, dtype=np.int8).tobytes()}
    front, out = np.eye(6, dtype=int)[None], [np.eye(6, dtype=np.int8)[None]]
    while len(front):
        new = []
        for x in np.einsum("aij,gjk->agik", front, gens).reshape(-1, 6, 6).astype(np.int8):
            b = x.tobytes()
            if b not in seen:
                seen.add(b)
                new.append(x)
        front = np.array(new, int)
        if len(new):
            out.append(np.array(new))
    w = np.concatenate(out)
    assert len(w) == 51840
    return w


def exponents(m):
    """{n: multiplicity of Phi_n} in the characteristic polynomial."""
    p = np.round(np.poly(np.asarray(m, float))).astype(int)
    out = {}
    for n, f in PHI.items():
        while len(p) >= len(f):
            q, r = np.polydiv(p, np.array(f))
            if np.abs(r).max() > 1e-9:
                break
            p = np.round(q).astype(int)
            out[n] = out.get(n, 0) + 1
    assert len(p) == 1
    return out


def weyl_classes(w):
    """[(representative, size)] of the 25 classes, by orbits under conjugation."""
    gens = reflections()
    left, out = {x.tobytes() for x in w}, []
    for x in w:
        if x.tobytes() not in left:
            continue
        orb, front = {x.tobytes()}, [x.astype(int)]
        while front:
            nxt = []
            for y in front:
                for g in gens:
                    z = (g @ y @ g).astype(np.int8)
                    b = z.tobytes()
                    if b not in orb:
                        orb.add(b)
                        nxt.append(z.astype(int))
            front = nxt
        left -= orb
        out.append((x.astype(int), len(orb)))
    assert len(out) == 25 and sum(n for _, n in out) == 51840
    return out


def code_group():
    """Tetracode automorphisms: (perm, signs), block i -> perm[i] with sign signs[i]."""
    gen = np.array(ne.TETRACODE)
    words = {tuple((a * gen[0] + b * gen[1]) % 3) for a in range(3) for b in range(3)}
    out = []
    for p in itertools.permutations(range(4)):
        for s in itertools.product((1, -1), repeat=4):
            ok = True
            for g in gen:
                v = [0] * 4
                for i in range(4):
                    v[p[i]] = int(s[i] * g[i]) % 3
                ok &= tuple(v) in words
            if ok:
                out.append((p, s))
    assert len(out) == 48
    return out


def mul(a, b):
    """a then b."""
    return tuple(b[0][a[0][i]] for i in range(4)), tuple(a[1][i] * b[1][a[0][i]] for i in range(4))


def inv(a):
    p, s = [0] * 4, [0] * 4
    for i in range(4):
        p[a[0][i]], s[a[0][i]] = i, a[1][i]
    return tuple(p), tuple(s)


def group_classes(g):
    left, out = set(g), []
    for x in sorted(g, key=lambda t: (sum(t[0][i] != i for i in range(4)), t[1].count(-1), t)):
        if x in left:
            orb = {mul(mul(inv(y), x), y) for y in g}
            left -= orb
            out.append((x, len(orb)))
    return out


def cycles(p):
    left, out = set(range(4)), []
    while left:
        c = [min(left)]
        while p[c[-1]] != c[0]:
            c.append(p[c[-1]])
        left -= set(c)
        out.append(tuple(c))
    return out


def at_power(e, ln):
    """Exponents of P(x^ln) for P = prod Phi_n^e_n; None if some factor is not of order 1, 2, 3, 6."""
    out = Counter()
    for n, k in e.items():
        for d in range(1, n * ln + 1):                        # Phi_n(x^l) = prod Phi_d, d/(d, l) = n
            if d // np.gcd(d, ln) == n:
                out[d] += k
    return None if set(out) - {1, 2, 3, 6} else tuple(out[n] for n in (1, 2, 3, 6))


def elements(classes):
    """[(perm, signs, size of the code class, cycles, choice of (matrix, exponents) per cycle)]."""
    group = code_group()
    out = []
    for x, size in group_classes(group):
        cyc = cycles(x[0])
        opts = []
        for c in cyc:
            sg = int(np.prod([x[1][i] for i in c]))
            opts.append([(k, sg * m, e) for k, (m, _) in enumerate(classes)
                         if (e := at_power(exponents(sg * m), len(c))) is not None])
        cent = [y for y in group if mul(x, y) == mul(y, x)]
        seen = set()
        for ch in itertools.product(*opts):
            if tuple(np.sum([c[2] for c in ch], 0)) != FRAME:
                continue
            lab = {c: k[0] for c, k in zip(cyc, ch, strict=True)}
            if frozenset(lab.items()) in seen:
                continue
            for y in cent:                                    # y maps cycles to cycles
                seen.add(frozenset((next(d for d in cyc if y[0][c[0]] in d), k)
                                   for c, k in lab.items()))
            out.append((x, size, cyc, ch))
    return out


def matrix(x, cyc, ch):
    """24 x 24 matrix (rows = images), Weyl part on the first block of each cycle."""
    w = np.zeros((24, 24), int)
    for c, (_, m, _) in zip(cyc, ch, strict=True):
        sg = int(np.prod([x[1][i] for i in c]))
        for t, i in enumerate(c):
            j = x[0][i]
            w[6 * i:6 * i + 6, 6 * j:6 * j + 6] = x[1][i] * (sg * m if t == 0 else np.eye(6, dtype=int))
    return w


def null_basis(a):
    """Integer basis of the row vectors c with c a = 0."""
    _, u, r = _int_row_reduce(np.array(a, dtype=object))
    return np.array(u[r:], int).reshape(-1, len(a))


B = 3 * np.array(ne.niemeier_e6_basis().tolist(), float)
B = np.round(B).astype(int)                                   # 3 x basis of N


def fixed(w, k=None):
    """(3 x basis, Gram) of N^w, or of N^w ∩ K^perp; with w = None of N ∩ K^perp."""
    a = np.zeros((24, 0), int) if w is None else B @ (w - np.eye(24, dtype=int))
    if k is not None:
        a = np.hstack([a, B @ C24 @ k.T])
    b = null_basis(a) @ B
    g = b @ C24 @ b.T
    assert not (g % 9).any()
    return b, g // 9


def det(g):
    return round(np.linalg.det(np.array(g, float))) if len(g) else 1


def planes(m, w_all):
    """A2's of roots fixed by the block matrix m, up to its centraliser in W(E6): [(u, v)]."""
    fx = ROOTS[(ROOTS @ m == ROOTS).all(1)]
    pairs = {frozenset(map(tuple, fx[[i, j]].tolist())): None for i, a in enumerate(fx)
             for j in range(len(fx)) if a @ C @ fx[j] == -1}
    sets = {}
    for p in pairs:
        a, b = (np.array(t) for t in p)
        sets[frozenset(tuple(t) for s in (1, -1) for t in (s * a, s * b, s * (a + b)))] = (a, b)
    cent = w_all[(np.einsum("nij,jk->nik", w_all, m) == np.einsum("ij,njk->nik", m, w_all)
                  ).all((1, 2))].astype(int) if sets else []
    out, left = [], set(sets)
    for s in sets:
        if s not in left:
            continue
        x = np.array(sorted(s))
        orb = {frozenset(map(tuple, t)) for t in np.einsum("ri,nij->nrj", x, cent).tolist()}
        n = len(orb & left)
        left -= orb
        out.append((*sets[s], n))
    return out


def d1_data(w, k):
    b, g = fixed(w, k)
    lb, lg = fixed(None, k)
    w3 = w @ w @ w
    t = lb @ w3 @ C24 @ lb.T
    h1 = all(int(t[i, i]) // 9 % 2 == 0 for i in range(len(lb)))
    gi = np.linalg.inv(g) * 3
    q = np.r_[np.diag(gi), (2 * gi).ravel()]
    d = det(g)
    return {"det I": d, "D1": round(float(np.sqrt(3888 / d)), 6), "H1": h1,
            "matched": bool(np.abs(q - np.round(q)).max() < 1e-6),
            "short vectors": None}


def name(e):
    return "".join(f"{n}^{k}" for n, k in zip((1, 2, 3, 6), e, strict=True) if k)


def main(path=None):
    w_all = weyl_elements()
    cls = weyl_classes(w_all)
    print("W(E6):", len(w_all), "elements,", len(cls), "classes")
    rows, tally = [], defaultdict(Counter)
    for x, size, cyc, ch in elements(cls):
        w = matrix(x, cyc, ch)
        tot = np.linalg.matrix_power(w, 6)
        assert (tot == np.eye(24, dtype=int)).all() and (w @ C24 @ w.T == C24).all()
        assert (np.round(B @ w @ np.linalg.inv(B.astype(float)), 6) % 1 == 0).all()
        shape = "+".join(str(len(c)) for c in cyc)
        inner = all(s == 1 for s in x[1]) and shape == "1+1+1+1"
        ks = []
        for c, (_, m, _) in zip(cyc, ch, strict=True):
            if len(c) > 1:
                continue
            for a, b, n in planes(m, w_all):
                k = np.zeros((2, 24), int)
                k[0, 6 * c[0]:6 * c[0] + 6], k[1, 6 * c[0]:6 * c[0] + 6] = a, b
                ks.append({"block": c[0], "K": k.tolist(), "number of A2": n, **d1_data(w, k)})
        row = {"perm": x[0], "signs": x[1], "cycles": shape, "inner": inner,
               "monodromies": [name(exp4(m)) for _, m, _ in ch], "class ids": [c[0] for c in ch],
               "det N^w": det(fixed(w)[1]), "planes": ks, "w": w.tolist()}
        rows.append(row)
        key = f"{shape} signs {x[1]}"
        tally[key]["elements"] += 1
        tally[key]["with K"] += bool(ks)
        for q in ks:
            tally[key][f"D1 = {q['D1']:g}, H1 {q['H1']}, matched {q['matched']}"] += 1
    for k, v in tally.items():
        print(k, dict(v))
    if path:
        with open(path, "w") as f:
            json.dump(rows, f)
    return rows


def exp4(m):
    e = exponents(m)
    return tuple(e.get(n, 0) for n in (1, 2, 3, 6))


if __name__ == "__main__":
    main(*sys.argv[1:])
