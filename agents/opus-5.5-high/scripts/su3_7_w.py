# ruff: noqa: E501
"""Superpotential of the SU(3)^7 model as explicit SU(3)^6 invariants (task su3-7-vacuum).

Contents from su3_7_rules.py.  For each content the invariants are contractions (delta, epsilon) of the index structure; a maximal
independent set is picked by evaluation at random points of the full field space.  Cubic part exact, from the N = 2 structure of
the g^3 orbifold:  W3 = B1 B2 B3 + sum_i B3 [P_i, C]  with the E6 structure constants (one common coefficient; report, section on the cubic part);
det E_i, P_i E_i F_i, A^3, D_i^3 are zero.  Degree >= 4: drawn coefficients, one per independent invariant.
Terms made only of U and g^3 fields beyond W3 are left out (N = 2 of the parent: removable by a choice of coordinates).
Contents of U and g^2 fields only obey the stronger rule of split_patterns.
Adjoints: traceless matrices M with kinetic term sum |M_ij|^2.
"""

import itertools
import pickle
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import su3_7_rules as ru

EPS = np.zeros((3, 3, 3))
for _p, _s in {(0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1, (0, 2, 1): -1, (2, 1, 0): -1, (1, 0, 2): -1}.items():
    EPS[_p] = _s
CACHE = Path("/tmp/su3-7-vacuum/invariants.pkl")


def axes(nm):
    """[(factor, +1 for a 3 index, -1 for a 3bar index)] of a block, in the order of its component index."""
    return [(int(nm[1]) + 2, 1), (int(nm[1]) + 2, -1)] if nm[0] == "P" else list(ru.LEGS[nm].items())


def pairings(up, dn):
    """All complete contractions of the legs of one factor: ([(a, b)], [(a, b, c)])."""
    if len(up) < len(dn):
        for d, e in pairings(dn, up):
            yield [(b, a) for a, b in d], e
        return
    t = (len(up) - len(dn)) // 3

    def triples(left):
        if not left:
            yield []
            return
        for b, c in itertools.combinations(left[1:], 2):
            for r in triples([x for x in left[1:] if x not in (b, c)]):
                yield [(left[0], b, c), *r]

    for free in itertools.combinations(up, 3 * t):
        rest = [x for x in up if x not in free]
        for perm in itertools.permutations(dn):
            if any(a[0] == b[0] for a, b in zip(rest, perm, strict=True)):  # trace of an adjoint
                continue
            for e in triples(list(free)):
                yield list(zip(rest, perm, strict=True)), e


def patterns(fields, rng, cap=400):
    """Contractions of a list of block names: all of them, or a random sample of cap."""
    legs = defaultdict(lambda: ([], []))
    for s, nm in enumerate(fields):
        for a, (f, t) in enumerate(axes(nm)):
            legs[f][0 if t > 0 else 1].append((s, a))
    per = [list(itertools.islice(pairings(u, d), 5000)) for _, (u, d) in sorted(legs.items())]
    n = int(np.prod([len(x) for x in per], dtype=float))
    pick = (tuple(int(rng.integers(len(x))) for x in per) for _ in range(50 * cap)) if n > cap else iter(rng.permutation(np.array(list(itertools.product(*[range(len(x)) for x in per])))).tolist())
    for ix in pick:
        yield sum((x[i][0] for x, i in zip(per, ix, strict=True)), []), sum((x[i][1] for x, i in zip(per, ix, strict=True)), [])


def split_patterns(fields, rng, cap=400):
    """Contents of U and g^2 fields only: no twist field of the exchange, so the two E6 exchanged by g conserve momentum one by one.

    X_i splits in b_i and c_i: D_i has its two X legs in (b_j, c_k) (r = +) or (b_k, c_j) (r = -), j = i + 1, k = i + 2; each B lies in b or in c;
    the X index of E_i is epsilon(b_i, c_i).  First right plane: with n0 = E, n+, n- the numbers of classes, n0 = n+ = n- = 1 - B1 mod 3
    and none smaller than 1 - B1.  The image under the exchange gives the same tensor."""
    ds = [s for s, x in enumerate(fields) if x[0] == "D"]
    bs = [s for s, x in enumerate(fields) if x[0] == "B"]
    es = [s for s, x in enumerate(fields) if x[0] == "E"]
    b1 = fields.count("B1")
    virt = [((s, 0 + 1), (s, "b"), (s, "c")) for s in es]
    out = []
    for r in itertools.product((1, -1), repeat=len(ds)):
        n = (len(es), r.count(1), r.count(-1))
        if any((x + b1 - 1) % 3 or x < 1 - b1 for x in n):
            continue
        for side in itertools.product("bc", repeat=len(bs)):
            legs = defaultdict(lambda: ([], []))
            for s, nm in enumerate(fields):
                for a, (f, t) in enumerate(axes(nm)):
                    if f < 3:
                        legs[f][0 if t > 0 else 1].append((s, a))
                    elif nm[0] == "B":
                        legs[f, side[bs.index(s)]][0].append((s, a))
                    elif nm[0] == "D":
                        j = (int(nm[1]) - 1 + 1) % 3 + 3  # the factor whose leg is in b for r = +
                        legs[f, "b" if (f == j) == (r[ds.index(s)] > 0) else "c"][1].append((s, a))
            for s in es:
                f = int(fields[s][1]) + 2
                legs[f, "b"][1].append((s, "b"))
                legs[f, "c"][1].append((s, "c"))
            if any((len(u) - len(d)) % 3 for u, d in legs.values()):
                continue
            out.append([list(itertools.islice(pairings(u, d), 2000)) for u, d in legs.values()])
    tot = [int(np.prod([len(x) for x in p])) for p in out]
    if not out:
        return
    if sum(tot) <= 50 * cap:
        todo = [(p, ix) for p in out for ix in itertools.product(*[range(len(x)) for x in p])]
        todo = [todo[i] for i in rng.permutation(len(todo))]
    else:
        todo = ((p, [int(rng.integers(len(x))) for x in p]) for p in (out[int(rng.integers(len(out)))] for _ in range(50 * cap)))
    for p, ix in todo:
        yield sum((x[i][0] for x, i in zip(p, ix, strict=True)), []), sum((x[i][1] for x, i in zip(p, ix, strict=True)), []), virt


def value(fields, pat, pts):
    """Contraction evaluated on dense tensors pts[name] with a leading batch axis."""
    name, k = {}, 1
    extra = pat[2] if len(pat) > 2 else []
    for a, b in pat[0]:
        name[a] = name[b] = k
        k += 1
    for t in extra:
        name[t[0]] = k
        k += 1
    ops = []
    for t in pat[1]:
        for x in t:
            name[x] = k
            k += 1
    for s, nm in enumerate(fields):
        ops += [pts[nm], [0, *[name[s, a] for a in range(len(axes(nm)))]]]
    for t in [*pat[1], *extra]:
        ops += [EPS, [name[x] for x in t]]
    ops = [(ops[i], list(ops[i + 1])) for i in range(0, len(ops), 2)]
    while len(ops) > 1:  # pairwise, always the pair with the smallest growth
        i, j = min(itertools.combinations(range(len(ops)), 2), key=lambda p, q=[set(o[1]) for o in ops]: len(q[p[0]] ^ q[p[1]]) - max(len(q[p[0]]), len(q[p[1]])) + 100 * (not (q[p[0]] & q[p[1]]) - {0}))
        (a, x), (b, y) = ops[i], ops[j]
        o = sorted((set(x) ^ set(y)) | ({0} & (set(x) | set(y))))
        ops = [*[t for k, t in enumerate(ops) if k not in (i, j)], (np.einsum(a, x, b, y, o), o)]
    return ops[0][0]


def points(rng, n):
    out = {}
    for nm in ru.NAMES:
        s = (n, *(3,) * len(axes(nm)))
        x = rng.normal(size=s) + 1j * rng.normal(size=s)
        if nm[0] == "P":
            x = x - np.einsum("nii->n", x)[:, None, None] * np.eye(3) / 3
        out[nm] = x
    return out


def independent(c, seed=0, batch=30, quiet=60):
    """Maximal independent set of invariants of a content (Counter): list of patterns with unit-size normalisation."""
    fields = [x for x in ru.NAMES for _ in range(c.get(x, 0))]
    rng = np.random.default_rng(seed)
    pts = points(rng, batch)
    basis, out, idle = np.zeros((0, batch), complex), [], 0
    for p in split_patterns(fields, rng) if all(x[0] in "ABDE" for x in fields) else patterns(fields, rng):
        v = value(fields, p, pts)
        nv = np.linalg.norm(v)
        r = v / nv if nv > 1e-8 else 0 * v  # entries of order one: a true invariant is never that small
        for _ in range(2):
            r = r - (basis.conj() @ r) @ basis
        if np.linalg.norm(r) > 1e-7:
            basis = np.vstack([basis, r / np.linalg.norm(r)])
            out.append(p)
            idle = 0
        else:
            idle += 1
        if idle > quiet + 3 * len(out) or len(out) >= batch - 5:
            break
    if len(out) >= batch - 5:
        return independent(c, seed, 3 * batch, quiet)
    return fields, out


def only_untwisted(c):
    return all(x[0] in "ABCP" for x in c)


VAC = {"A", "B1", "B2", "B3", "C", "D2", "E2", "F2", "P1", "P2", "P3"}  # blocks with neutral components


def at_most_two(c):
    """At most two fields of the blocks that only carry colour."""
    return sum(n for x, n in c.items() if x not in VAC) <= 2


def library(top, keep=lambda c: True):
    """{content text: (fields, patterns)} for degrees 4..top, cached."""
    lib = pickle.loads(CACHE.read_bytes()) if CACHE.exists() else {}
    t0, new = time.time(), 0
    out = {}
    for n in range(4, top + 1):
        for c in ru.contents(n):
            if only_untwisted(c) or not keep(c):
                continue
            k = ru.text(c)
            if k not in lib:
                lib[k] = independent(c)
                new += 1
                if new % 20 == 0:
                    CACHE.write_bytes(pickle.dumps(lib))
                    print("   invariants", new, k, n, len(lib[k][1]), f"[{time.time() - t0:.0f} s]", flush=True)
            out[k] = lib[k]
    if new:
        CACHE.write_bytes(pickle.dumps(lib))
    return out


def cubic_terms():
    """W3 as (coefficient, fields, pattern).  E6 with M = sqrt 2 P: f gives eps eps eps / and matrix action with the same constant."""
    d = lambda *z: list(z)  # noqa: E731
    out = [(1.0, ["B1", "B2", "B3"], ([], [((0, a), (1, a), (2, a)) for a in range(3)]))]
    for i in range(3):
        rest = [a for a in range(3) if a != i]
        # M^x_y C_x.. B3^y..  : B3 index contracted with the lower leg of M, C index with the upper leg
        out.append((1.0, ["B3", "C", f"P{i + 1}"], (d(((0, i), (2, 1)), ((2, 0), (1, i)), *[((0, a), (1, a)) for a in rest]), [])))
    return out


def expand(fields, pat, comps, limit=None):
    """Polynomial of a contraction on the components comps[name] = [(index tuple, variable, coefficient)] : {sorted variables: coefficient}.

    limit(variables so far) -> bool prunes."""
    link, eps = {}, []
    for a, b in pat[0]:
        link[a], link[b] = b, a
    for t in pat[1]:
        eps.append(t)
    where = {x: (k, i) for k, t in enumerate(eps) for i, x in enumerate(t)}
    n = len(fields)
    out = defaultdict(complex)
    val = {}
    ax = [len(axes(f)) for f in fields]

    def go(s, vs, co):
        if s == n:
            sg = 1
            for t in eps:
                sg *= EPS[val[t[0]], val[t[1]], val[t[2]]]
            if sg:
                out[tuple(sorted(vs))] += co * sg
            return
        for ix, var, c in comps.get(fields[s], ()):
            ok = True
            put = []
            for a in range(ax[s]):
                key = (s, a)
                if key in link:
                    o = link[key]
                    if o in val and val[o] != ix[a]:
                        ok = False
                        break
                else:
                    k, i = where[key]
                    if any(val.get(x) == ix[a] for x in eps[k]):
                        ok = False
                        break
                val[key] = ix[a]
                put.append(key)
            if ok and (limit is None or limit(vs + (var,))):
                go(s + 1, (*vs, var), co * c)
            for key in put:
                del val[key]

    go(0, (), 1.0)
    return {k: v for k, v in out.items() if abs(v) > 1e-12}


def neutral_components():
    """64 neutral scalars: names, {block: [(index, variable, coefficient)]} and the rows of rules (block, 7 charges)."""
    import su3_7_pairs as sp
    comps, names = defaultdict(list), []

    def add(nm, entries):
        for ix, c in entries:
            comps[nm].append((ix, len(names), c))
        names.append(nm)

    for j in range(3):
        add("A", [((a, j, a), 3**-0.5) for a in range(3)])
    for nm in ("B1", "B2", "B3", "C"):
        for p in (1, 2):
            for q in range(3):
                add(nm, [((p, q, 2), 1.0)])
    for j in range(3):
        for p in (1, 2):
            add("D2", [((j, p, 2), 1.0)])
    for nm in ("E2", "F2"):
        for j in range(3):
            for q in range(3):
                add(nm, [((j, q), 1.0)])
    add("P1", [((1, 2), 1.0)])
    add("P1", [((2, 1), 1.0)])
    add("P1", [((0, 0), -2 / 6**0.5), ((1, 1), 6**-0.5), ((2, 2), 6**-0.5)])
    add("P1", [((1, 1), 2**-0.5), ((2, 2), -(2**-0.5))])
    for i in range(3):
        for j in range(3):
            if i != j:
                add("P2", [((i, j), 1.0)])
    add("P2", [((0, 0), 2**-0.5), ((1, 1), -(2**-0.5))])
    add("P2", [((0, 0), 6**-0.5), ((1, 1), 6**-0.5), ((2, 2), -2 / 6**0.5)])
    add("P3", [((0, 0), 6**-0.5), ((1, 1), 6**-0.5), ((2, 2), -2 / 6**0.5)])
    full = {(c[0], c[1]): c for c in sp.components()}
    tor = []
    for v, nm in enumerate(names):
        ix = next(ix for ix, w, _ in comps[nm] if w == v)
        if nm[0] == "P":
            tor.append((0,) * 7 if ix[0] == ix[1] else full[nm, (ix,)][2])
        else:
            tor.append(full[nm, ix][2])
    return names, dict(comps), tor


if __name__ == "__main__":
    t = time.time()
    lib = library(int(sys.argv[1]), at_most_two)
    print(len(lib), "contents;", sum(len(v[1]) for v in lib.values()), "invariants;", sum(not v[1] for v in lib.values()), "contents without any", f"{time.time() - t:.0f} s")
    by = Counter()
    for _k, v in lib.items():
        by[len(v[0]), len(v[1])] += 1
    print(sorted(by.items()))
    print([k for k, v in lib.items() if not v[1]][:60])
