# ruff: noqa: E501
"""Does the half turn with W -> -W that E62FC0CF2572 has in the lattice test forbid terms of W among its neutral fields? (task e62f-set)

For each symmetry (g; glue) found by plane_exchange_test.Case.symmetries the Weyl element u is followed explicitly (orbit of (h, s) block by block), so that x -> x g u is a linear map
of the gauge charges. Checks: it keeps the gauge roots and the list of charges of the massless fields. A term of W can only be forbidden if the map sends its fields, as multiplets of the
FULL gauge group, to themselves in some order; otherwise it only relates coefficients of different terms.
Run, in agents/opus-5.5-high: python scripts/FILE LABELS.pkl TERMS.pkl CHAR...
"""

import pickle
import sys
from collections import Counter

import numpy as np
import plane_exchange_test as pt
from e62f_set_rules import Content, guard, memory

LIFT = None


class Lifts:
    """Weyl elements of the 22-dimensional lattice that commute with nu and act as the reflection in a projected root."""

    def __init__(self, lat):
        self.lat, self.memo, z = lat, {}, []
        for i, k in enumerate(lat.kinds):
            r = np.zeros((len(pt.al.roots(k)), 22))
            r[:, lat.off[i] : lat.off[i + 1]] = pt.al.roots(k)
            z.append(r)
        self.r = np.concatenate(z)
        self.even = self.r + self.r @ lat.nu

    def of(self, v):
        """v: a multiple of a projected root."""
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


def follow(b, h, s, basis):
    """Fold (h, s) and carry the basis; returns (h, s, basis)."""
    h, s, m = h.copy(), s.copy(), basis.copy()
    while True:
        t = h @ b.co.T
        lo, hi = np.flatnonzero(t < 0), np.flatnonzero(t > pt.U)
        if not len(lo) and not len(hi):
            return h, s, m
        j, k = (lo[0], 0) if len(lo) else (hi[0], pt.U)
        h = h - b.half((t[j] - k) * b.v[j])
        s = s - b.half((s @ b.co[j]) * b.v[j])
        m = m @ LIFT.of(b.v[j].astype(float))


def state(b, s):
    return pt.reduce_mod(pt.whole(3 * s / pt.U @ (3 * b.pin))[None], b.Q)[0].tobytes()


def match(b, one, two):
    """Map that takes the folded pair `one` to the folded pair `two` by reflections of the stabiliser of h."""
    h, s, m = one
    assert np.array_equal(h, two[0])
    t = h @ b.co.T
    wall, goal = np.flatnonzero((t == 0) | (t == pt.U)), state(b, two[1])
    todo, seen = [(s, m)], {state(b, s)}
    while todo:
        s, m = todo.pop(0)
        if state(b, s) == goal:
            return m
        for j in wall:
            x = s - b.half((s @ b.co[j]) * b.v[j])
            if (k := state(b, x)) not in seen:
                seen.add(k)
                todo.append((x, m @ LIFT.of(b.v[j].astype(float))))
    raise AssertionError("not found")


def best_weyl(f, roots, gram, q):
    """f followed by the Weyl element of the gauge group that leaves most of the charges q in place: (matrix, number)."""
    ref = [LIFT.of(r) for r in roots]
    seen, todo = {}, [np.eye(22)]
    while todo:
        w = todo.pop()
        k = np.round(roots @ w * 432).astype(int).tobytes()
        if k not in seen:
            seen[k] = w
            todo += [w @ r for r in ref]
    n = [(int((np.abs(q @ f @ w - q).max(1) < 1e-6).sum()), k) for k, w in seen.items()]
    top = max(n)
    return f @ seen[top[1]], top[0], len(seen)


def main(labels, terms, *chars):
    """TERMS: path with CHAR in it, of the term lists of the characters CHARS (only for the count of terms); the maps go to TERMS with tCHAR replaced by halfturn.
    Without CHARS, TERMS is the output file itself."""
    global LIFT  # noqa: PLW0603
    from allorders_labels import model

    guard()
    c = Content(labels, int(chars[0]) if chars else 0)
    d = model(c.d["key"])
    case = pt.Case(pt.load_cases()[str(d["case"])])
    LIFT = Lifts(case.lat)
    k = pt.U // 432
    h, s = np.array(d["432 h"]) * k, np.array(d["432 s"]) * k
    roots = np.array([r for r in c.d["roots"]], float) / c.d["U"]
    gram = c.d["gram"]
    pos = roots[roots @ gram @ np.random.default_rng(2).normal(size=22) > 0]
    q = c.q / c.d["U"]

    def dominant(x):
        x = x.copy()
        while True:
            t = pos @ gram @ x
            j = np.flatnonzero(t < -1e-6)
            if not len(j):
                return tuple(np.round(x * 432).astype(int).tolist())
            x = x - 2 * t[j[0]] / (pos[j[0]] @ gram @ pos[j[0]]) * pos[j[0]]

    cls = [dominant(x) for x in q]
    size = {}  # number of weights of the full multiplet (all of them minuscule or the adjoint-free singlets): Weyl orbit

    def orbit(x):
        if x not in size:
            seen, todo = {x}, [np.array(x) / 432]
            while todo:
                y = todo.pop()
                for r in pos:
                    z = y - 2 * (r @ gram @ y) / (r @ gram @ r) * r
                    if (n := tuple(np.round(z * 432).astype(int).tolist())) not in seen:
                        seen.add(n)
                        todo.append(z)
            size[x] = len(seen)
        return size[x]

    col = {(0, 0): 1, (1, 0): 3, (0, 1): 3, (2, 0): 6, (0, 2): 6, (1, 1): 8}
    dim = [col[tuple(t[:2])] * (t[2] + 1) for m in c.d["mult"] for t in m["types"]]
    many = lambda cl: {k: round(v, 6) for k, v in sum((Counter({(x, int(g)): n / orbit(x)}) for x, g, n in zip(cl, c.g[:, 0], dim, strict=True)), Counter()).items()}  # noqa: E731
    allc = many(cls)
    maps = []
    for kind, p, sg, a, e in case.symmetries(d["432 h"], d["432 s"]):
        g = pt.matrix(case.lat, p, sg)
        tot = np.zeros((22, 22))
        for b in case.blocks:
            z = np.zeros(22, bool)
            z[[i for o in b.orb for i in range(case.lat.off[o], case.lat.off[o + 1])]] = True
            basis = np.diag(z.astype(float))
            one = follow(b, case.part(b, h @ g + case.hg[a]), case.part(b, s @ g + case.sg[e]), basis)
            two = follow(b, case.part(b, h), case.part(b, s), basis)
            m = match(b, one, two)
            tot += m[np.ix_(range(22), range(22))] @ np.linalg.pinv(two[2])
        f = g @ tot
        im = roots @ f
        keeps = all(np.abs(roots - x).max(1).min() < 1e-6 for x in im)
        new = [dominant(x) for x in q @ f]
        im = {x: y for x, y in zip(cls, new, strict=True)}
        same = {(im[x], g): v for (x, g), v in allc.items()} == allc
        print(kind, "roots kept", keeps, "| charges of all fields kept", same, "| Y to +-Y:", np.round((c.d["y"] @ f - c.d["y"]) @ gram @ (c.d["y"] @ f - c.d["y"]), 3), np.round((c.d["y"] @ f + c.d["y"]) @ gram @ (c.d["y"] @ f + c.d["y"]), 3),
              "| fields that keep their gauge multiplet", sum(x == y for x, y in zip(new, cls, strict=True)), "of", len(cls), flush=True)  # fmt: skip
        f, fixed, order = best_weyl(f, roots, gram, q)
        keep = np.abs(q @ f - q).max(1) < 1e-6
        print("   glue", a, e, "Weyl group", order, "| best representative leaves", fixed, "fields in place; neutral ones that move:", [c.name[i] for i in range(len(q)) if not keep[i] and c.type[i] == "1"],
              "| f^2 = 1:", np.abs(q @ f @ f - q).max() < 1e-6, "roots moved", int((np.abs(roots @ f - roots).max(1) > 1e-6).sum()))  # fmt: skip
        maps.append({"kind": kind, "glue": (a, e, case.hg[a].tolist(), case.sg[e].tolist()), "f": f, "in place": keep})
        for ch in chars:
            cc = Content(labels, int(ch))
            with open(terms.replace("CHAR", ch), "rb") as fo:
                w = pickle.load(fo)["W"]
            n = Counter()
            for r in w:
                for t in r:
                    ids = [cc.v[i] for i in t]
                    n["to itself" if Counter(new[i] for i in ids) == Counter(cls[i] for i in ids) else "to another term"] += 1
            print("   character", ch, "terms of W to degree 8:", dict(n), f"{memory():.0f} MB", flush=True)
    with open(terms.replace("tCHAR", "halfturn") if chars else terms, "wb") as fo:
        pickle.dump(maps, fo)


if __name__ == "__main__":
    main(*sys.argv[1:])
