"""Right-moving momentum of every massless field of the Z3 x Z3 cycle strings, and exact selection rules.

Each right plane is the lattice A2 turned by a third.  That turn is an inner element of SU(3), so it
is conjugate to a shift by a_0 = (highest root)/3 and every right-moving operator is an exponential.
Vectors a_0, a_1, a_2: the three images of a_0 (norm 2/9, sum zero), one for each class of A2*/A2.
A field whose H in the plane is 1/3 (2/3) carries a_c (-a_{-c}), c = the class glued to the left
momentum; a field with the plane at rest carries 0.  The picture changing operator lowers H_p by one
and adds one of the three roots -3 a_i of the same plane.  A term of W with n fields needs, plane by
plane, exactly d = sum H_p - 1 >= 0 of these roots and total momentum zero.
Planes 2 and 3: c is read from the left momentum.  Plane 1 is glued to E6^3[111]: in the sectors
without cycle c is read from the three E6 classes; in the sectors with cycle the classes (0,+,-) and
(0,-,+) come together and (0,0,0) alone, so the number of copies (2 or 1) tells them apart.
"""

import itertools
from collections import defaultdict
from functools import lru_cache

import four_planes_cycle as cy
import four_planes_spectrum as sp
import numpy as np
from four_planes_engine import A2, E6, INV6, S6

INV2 = np.linalg.inv(A2)


def class2(x):
    """Class in A2*/A2 of a vector in root coordinates."""
    t = np.array(x) @ A2  # Dynkin labels
    lab = np.round(t).astype(int)
    assert abs(t - lab).max() < 2e-3, x
    return int((lab[0] - lab[1]) % 3)


def class6(x):
    """Class in E6*/E6: 1 for the coset of INV6[0]."""
    x = np.array(x)
    for c, r in enumerate((np.zeros(6), INV6[0], -INV6[0])):
        d = x - r
        if abs(d - np.round(d)).max() < 1e-4:
            return c
    raise ValueError(x)


def blocks(g, model):
    """Sectors without cycle: {(K, m2, m3): list of left momenta (y1, y2, y3)} of the exponentials
    with the right mass.  Neutral oscillators are not listed."""
    v = cy.shift_of(g, model)
    room = 2.0
    ys = [[(y, cy.norm(y, E6)) for y in [S6.near(c, v[0], room)]][0] for c in range(3)]
    left = room
    out = defaultdict(list)
    planes = []
    for p in (1, 2):
        cl = (0,) if cy.right3(g, p) == 0 else (0, 1, 2)
        y = np.concatenate([cy.S2.near(c, v[p], room) for c in cl])
        planes.append((y, cy.norm(y, A2)))
    for a, b in itertools.product(range(3), repeat=2):
        if cy.right3(g, 0) == 0 and a != b:
            continue
        (ya, na), (yb, nb), (yc, nc) = ys[a], ys[b], ys[(-a - b) % 3]
        for i, j in zip(*np.nonzero(na[:, None] + nb[None, :] < left + 1e-6), strict=True):
            for k in np.nonzero(na[i] + nb[j] + nc < left + 1e-6)[0]:
                m = na[i] + nb[j] + nc[k]
                for s, n2 in enumerate(planes[0][1]):
                    if m + n2 > left + 1e-6:
                        continue
                    for t in np.nonzero(abs(m + n2 + planes[1][1] - left) < 1e-6)[0]:
                        q = np.concatenate(
                            [ya[i] + yb[j] + yc[k], planes[0][0][s], planes[1][0][t]]
                        )
                        out[tuple(np.round(q, 4) + 0.0)].append((ya[i], yb[j], yc[k]))
    return out


def plane1(g, triple, model):
    """Class of the first right plane from the three E6 classes (c, -c, 0) + (x, x, x)."""
    v = cy.shift_of(g, model)[0]
    x = [class6(y - v) for y in triple]
    assert sum(x) % 3 == 0
    c = (x[1] - x[0]) % 3
    assert (x[2] - x[1] - c) % 3 == 0
    return c


class Field:
    """One chiral multiplet with one definite right momentum."""

    def __init__(self, name, sector, h, labels, dims, free, right, orbit=None):
        self.name, self.g, self.h, self.labels, self.dims = name, sector, h, labels, dims
        self.free, self.right, self.orbit = free, right, orbit

    def __repr__(self):
        r = "/".join(
            "0" if x is None else ("+" if x[0] > 0 else "-") + str(x[1]) for x in self.right
        )
        q = np.round(np.array(self.free)[[0, 6, 7, 8, 9]] * 18).astype(int)
        return f"{self.name:5s} {self.g} {self.dims} H{self.h} right {r} charges {q}"


def top_weight(alg, f):
    """Highest weight (K, m2, m3) of a multiplet from its labels and free charges."""
    lab = np.concatenate([np.array(x) for x in f[2]])
    order = [x for b in alg.blocks for x in b]
    s = alg.simple[order] / sp.D
    gram = s @ sp.METRIC @ s.T
    norm = np.diag(gram)
    c = np.linalg.solve(gram, lab * norm / 2)
    return c @ s + np.array(f[4])


def right_labels(g, h, q, model, c1):
    out = []
    v = cy.shift_of(g, model)
    for p in range(3):
        if g == (0, 0) or h[p] in (0, 3):
            out.append(None)
            continue
        c = c1 if p == 0 else class2(q[6 + 2 * (p - 1) : 8 + 2 * (p - 1)] - v[p])
        out.append((1, c) if h[p] == 1 else (-1, -c % 3))
    return tuple(out)


def resolve(model, alg, fs, names):
    """Split the fields of sp.fields into fields of definite right momentum."""
    out, cache = [], {}
    for f, nm in zip(fs, names, strict=True):
        g, h, labels, dims, free, n = f
        q = top_weight(alg, f)
        if g == (0, 0):
            found = [(None, None)] * n
        elif g[0]:
            if h[0] in (0, 3):
                found = [(0, None)] * n
            else:
                assert n in (1, 2, 3), (nm, n)
                found = [(c, None) for c in {1: (0,), 2: (1, 2), 3: (0, 1, 2)}[n]]
        else:
            if g not in cache:
                cache[g] = blocks(g, model)
            near = [k for k in cache[g] if np.abs(np.array(k) - q).max() < 3e-3]
            triples = [t for k in near for t in cache[g][k]]
            orbits = {}
            for t in triples:
                rot = [
                    tuple(tuple(np.round(t[(i + r) % 3], 3) + 0.0) for i in range(3))
                    for r in range(3)
                ]
                orbits.setdefault(min(rot), t)
            long = [t for k, t in orbits.items() if len({k[0], k[1], k[2]}) > 1]
            short = [t for k, t in orbits.items() if len({k[0], k[1], k[2]}) == 1]
            # orbits also hold other multiplets of the same charge: only ambiguous if too many
            found = [(plane1(g, t, model), t) for t in long + short]
            if len(found) != n:
                found = found[:0] + pick(found, n, nm)
        for i, (c, t) in enumerate(found):
            tag = nm if len(found) == 1 else nm + "0+-"[c if c is not None else i % 3]
            r = right_labels(g, h, q, model, c)
            out.append(Field(tag, g, h, labels, dims, free, r, t))
    return out


def pick(found, n, nm):
    """More weights than multiplets: mark the class only if it is the same for all."""
    classes = {c for c, _ in found}
    if len(found) > n and len(classes) == 1:
        return [(classes.copy().pop(), None)] * n
    raise ValueError(f"{nm}: {n} multiplets, classes {[c for c, _ in found]}")


@lru_cache(None)
def reachable(d):
    """Vectors sum of d roots 3 a_i, as (n0, n1, n2) modulo (1, 1, 1)."""
    out = set()
    for t in itertools.combinations_with_replacement(range(3), d):
        n = [3 * t.count(i) for i in range(3)]
        out.add((n[0] - n[2], n[1] - n[2]))
    return out


def right_ok(fields):
    """Right-moving rule for a product of fields in the superpotential."""
    for p in range(3):
        total = sum(f.h[p] for f in fields)
        if total % 3 or total < 3:
            return False
        n = [0, 0, 0]
        for f in fields:
            if f.right[p] is not None:
                n[f.right[p][1]] += f.right[p][0]
        if (n[0] - n[2], n[1] - n[2]) not in reachable(total // 3 - 1):
            return False
    return True


def group_ok(fields):
    g = (0, 0)
    for f in fields:
        g = cy.mul(g, f.g)
    return g == (0, 0)


def charge_ok(fields):
    return np.abs(sum(np.array(f.free) for f in fields)).max() < 2e-3


def block_ok(alg, fields, inv):
    """Fields without cycle: the three E6 blocks conserve momentum one by one.  True if some choice
    of weights and orbit members adds up to zero in every block."""
    if any(f.g[0] for f in fields) or any(f.orbit is None for f in fields):
        return True
    a, b, c = fields
    # class of each block is enough to exclude; sum of classes of y must vanish block by block
    for r, s in itertools.product(range(3), repeat=2):
        t = [a.orbit[i] + b.orbit[(i + r) % 3] + c.orbit[(i + s) % 3] for i in range(3)]
        try:
            if all(class6(x) == 0 for x in t):
                return True
        except ValueError:
            continue
    return False


def cubic(alg, fields, inv):
    """[(a, b, c, right rule, block rule)] for all triples allowed by the older filter."""
    out = []
    idx = range(len(fields))
    for a in idx:
        for b in range(a, len(fields)):
            for c in range(b, len(fields)):
                x = fields[a], fields[b], fields[c]
                if not (group_ok(x) and charge_ok(x)):
                    continue
                if any(sum(f.h[p] for f in x) != 3 for p in range(3)):
                    continue
                if not inv(*(f.labels for f in x)):
                    continue
                out.append((a, b, c, right_ok(x), block_ok(alg, x, inv)))
    return out


def main():
    import four_planes_best as best

    alg, fs, old, inv = best.build()
    names = best.names(fs)
    fields = resolve(best.MODEL, alg, fs, names)
    for f in fields:
        cl = "" if f.orbit is None else str([class6(3 * y) for y in f.orbit])
        print(f, cl)
    terms = cubic(alg, fields, inv)
    alive = defaultdict(list)
    for a, b, c, r, k in terms:
        t = tuple(fields[i].name.rstrip("0+-") for i in (a, b, c))
        alive[t].append((" ".join(fields[i].name for i in (a, b, c)), r, k))
    print(len(old), "triples in the older filter")
    n = 0
    for t, v in alive.items():
        good = [x[0] for x in v if x[1] and x[2]]
        n += bool(good)
        print(" ".join(t), "|", "; ".join(good) if good else "ZERO " + str([x[1:] for x in v]))
    print(n, "survive")


if __name__ == "__main__":
    main()
