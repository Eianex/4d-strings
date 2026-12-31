"""One operation of order three that exchanges three E6 and turns the three planes by a third.

Task build-swap3.  String E6^3[111] + A2 + A2 | A2^3 (22 left, 6 right).
g: left the cycle of the three E6 with a shift u of the still directions, right turn (1, 1, 1)/3.
h: optional pure shift d = (s0, s0, s0; s2; s3) of order three (a line: it turns nothing).
h only changes the lattice, so every string here is ONE exchange on a lattice L'.
Still sublattice I' (rank 10), dual D; twisted sector: vectors of D + u with norm 2/3, each
det(1 - g) / |I'* / I'| = 3^9 / 3^7 = 3^2 -> 3 times.
Run: python build_swap3.py list OUT.json (one minute)
"""

import itertools
import json
import sys
from collections import Counter

import four_planes_cycle_scan as scan
import four_planes_scan as sc
import numpy as np
from four_planes_engine import A2, E6, INV2, INV6, short

GRAM = np.zeros((10, 10))  # metric of (k; y2; y3), k = common value in the three E6
GRAM[:6, :6], GRAM[6:8, 6:8], GRAM[8:, 8:] = 3 * E6, A2, A2
I0 = np.zeros((10, 10))
I0[:6, :6], I0[6:, 6:] = INV6, np.eye(4)
W6 = [np.zeros(6), INV6[0], -INV6[0]]


def whole(x):
    return np.abs(x - np.round(x)) < 1e-6


def less(r, piv, n):
    return [a - n * b for a, b in zip(r, piv, strict=True)]


def basis(gens):
    """Basis of the lattice spanned by the rows (all in Z^10 / 18), by integer row reduction."""
    m = [[round(float(x) * 18) for x in r] for r in gens]
    assert np.abs(np.array(gens) * 18 - np.array(m)).max() < 1e-6
    out = []
    for col in range(10):
        while True:
            some = [r for r in m if r[col]]
            if len(some) <= 1:
                break
            piv = min(some, key=lambda r: abs(r[col]))
            m = [r if r is piv else less(r, piv, r[col] // piv[col]) for r in m]
        if some:
            out.append(some[0])
            m = [r for r in m if r is not some[0]]
    return np.array(out) / 18


def still(d):
    """Basis of I' = {k d + v : v in I0, v.d = -k d^2 / 2 mod 1}."""
    dd = d @ GRAM @ d / 2
    f = np.round((I0 @ GRAM @ d) * 3).astype(int) % 3
    gens = [3 * r for r in I0]
    piv = np.nonzero(f)[0]
    if len(piv):
        p = piv[0]
        gens += [r - (f[i] * f[p] % 3) * I0[p] for i, r in enumerate(I0)]
        n = round(-dd * 3) * f[p] % 3
        gens.append(d + n * I0[p])
    else:
        gens += list(I0)
        if whole(dd):
            gens.append(d)
    return basis(gens)


def dual(b):
    return np.linalg.inv(GRAM @ b.T)


def lattice_vectors(b, shift, top):
    """Vectors of (lattice with basis b) + shift up to the given norm."""
    g = b @ GRAM @ b.T
    return short(g, np.linalg.solve(b.T, shift), top) @ b


def norm10(y):
    return np.einsum("ij,jk,ik->i", y, GRAM, y)


def untwisted(d):
    """[(charge, True if fixed by the cycle; an orbit gives the three phases)]."""
    dd = d @ GRAM @ d / 2
    s0, s2, s3 = d[:6], d[6:8], d[8:]
    out = []
    for k in (0,) if not d.any() else (0, 1, -1):
        tail2 = short(A2, k * s2, 2)
        tail3 = short(A2, k * s3, 2)
        n2, n3 = (np.einsum("ij,jk,ik->i", t, A2, t) for t in (tail2, tail3))
        for c in range(3):
            x = short(E6, W6[c] + k * s0, 2)
            nx = np.einsum("ij,jk,ik->i", x, E6, x)
            for i, j in itertools.product(range(len(x)), repeat=2):
                if nx[i] + nx[j] > 2 + 1e-6:
                    continue
                for m in np.nonzero(nx[i] + nx[j] + nx < 2 + 1e-6)[0]:
                    if (i, j, m) != min((i, j, m), (j, m, i), (m, i, j)):
                        continue
                    base = nx[i] + nx[j] + nx[m]
                    for a in np.nonzero(base + n2 < 2 + 1e-6)[0]:
                        for b in np.nonzero(abs(base + n2[a] + n3 - 2) < 1e-6)[0]:
                            q = np.concatenate([(x[i] + x[j] + x[m]) / 3, tail2[a], tail3[b]])
                            if not whole((q - k * d) @ GRAM @ d + k * dd):
                                continue
                            out.append((q, i == j == m))
    return out


class Model:
    def __init__(self, d, u, some=None):
        self.d, self.u = d, u
        b = still(d)
        self.det = round(np.linalg.det(b @ GRAM @ b.T))
        self.copies = round((3**9 / self.det) ** 0.5)
        some = [
            (q, round(3 * (q @ GRAM @ u)) % 3 if fixed else None)
            for q, fixed in (untwisted(d) if some is None else some)
        ]
        self.roots = [q for q, p in some if p in (0, None)]
        # neutral states: 22 - 12 = 10 forces, and 6 of each phase from the three E6
        self.turned = [q for q, p in some if p in (1, None)]
        v = lattice_vectors(dual(b), u, 2 / 3)
        n = norm10(v)
        self.twisted = v[abs(n - 2 / 3) < 1e-6]
        self.zero = 6 * int((n < 1e-6).sum())  # neutral, one oscillator

    def matter(self):
        """Counter of charges of the left-handed fields."""
        out = Counter()
        for q in self.turned:
            out[tuple(np.round(q, 5) + 0.0)] += 3
        for q in self.twisted:
            out[tuple(np.round(q, 5) + 0.0)] += self.copies
        return out

    def anomaly(self, seed=0):
        """Largest relative failure of tr q^3 = (q.q) tr q / 8 (metric level included)."""
        rng, worst = np.random.default_rng(seed), 0
        m = self.matter()
        k, n = np.array(list(m)), np.array(list(m.values()))
        for _ in range(4):
            z = rng.normal(size=10)
            q = k @ GRAM @ z
            t1, t3 = n @ q, n @ q**3
            worst = max(worst, abs(t3 - t1 * (z @ GRAM @ z) / 4) / (n @ abs(q) ** 3))
        return worst


def shifts():
    """Lines d that keep colour and weak force, up to the Weyl group of the two A2."""
    s0s = [
        x
        for n in itertools.product(range(3), repeat=6)
        if whole(np.array([(x := np.array(n) @ INV6 / 3) @ E6 @ r for r in scan.SM_ROOTS])).all()
    ]
    free = [np.zeros(2), INV2[0], -INV2[0], np.array([1.0, 0]) / 3]
    for a, b, c in itertools.product(s0s, free, free):
        d = np.concatenate([a, b, c])
        if whole(1.5 * d @ GRAM @ d):
            yield d


def turns(d):
    """Shifts u in I'/3 modulo I'* that are level matched (27 classes before the match)."""
    b = still(d)
    inv = np.linalg.inv(dual(b))
    seen, todo = {}, [np.zeros(10)]
    while todo:
        u = todo.pop()
        key = tuple(np.round((u @ inv) % 1 * 9).astype(int) % 9)
        if key in seen:
            continue
        seen[key] = u
        todo += [u + r / 3 for r in b]
    first = {k: norm10(lattice_vectors(dual(b), u, 2))[0] for k, u in seen.items()}
    return [u for k, u in seen.items() if whole(1.5 * (first[k] - 2 / 3))]


def hypercharges():
    """The three Y with the usual 27: T8 of the left SU(3) plus a weight of the right one."""
    r1, r2 = np.eye(6)[1], -np.array([1, 2, 2, 3, 2, 1.0])
    first = (2 * r1 + r2) / 3
    out = [sc.T + w for w in (first, first - r1, first - r1 - r2)]
    assert all(abs(6 * y @ E6 @ y - 5) < 1e-9 for y in out)
    return out


def reading(matter, y):
    """Net content by (colour, weak, 6Y)."""
    net = Counter()
    for q, n in matter.items():
        net[q] += n
        net[tuple(-x + 0.0 for x in q)] -= n
    k = np.array(list(net))
    fake = np.zeros((len(k), 12))
    fake[:, :6] = 3 * k[:, :6]
    fake[:, 6:] = (3 * k[:, :6] @ E6 @ (y - sc.T))[:, None] * INV6[0]
    got = sc.content(fake, list(net.values()), np.eye(6)[0])
    return {a: b for a, b in got.items() if b > 0}


SM = {
    (1, 0, 2, 1.0): "Q",
    (0, 1, 1, -4.0): "u",
    (0, 1, 1, 2.0): "d",
    (0, 0, 2, -3.0): "L",
    (0, 0, 1, 6.0): "e",
}


def algebra(roots):
    """Simple factors of the visible E6 part and number of hidden roots."""
    vis = [q for q in roots if np.abs(q[:6]).max() > 1e-6]
    return len(vis), len(roots) - len(vis)


def main():
    ys, kinds, count = hypercharges(), {}, Counter()
    for d in shifts():
        some = untwisted(d)
        for u in turns(d):
            m = Model(d, u, some)
            mat = m.matter()
            count["strings"] += 1
            count[f"copies {m.copies}"] += 1
            if mat and m.anomaly() > 1e-3:
                count["anomaly"] += 1
            for i, y in enumerate(ys):
                r = reading(mat, y) if mat else {}
                clean = {SM.get(a, a): b for a, b in r.items()}
                fam = {clean.get(x, 0) for x in "QudLe"} if set(clean) <= set("QudLe") else {None}
                tag = f"families {fam.pop()}" if len(fam) == 1 and None not in fam else "other"
                qnet = clean.get("Q", 0) - clean.get((0, 1, 2, -1.0), 0)
                key = (algebra(m.roots), tag, qnet, str(sorted(clean.items(), key=str)))
                kinds.setdefault(key, [0, i, d.tolist(), u.tolist()])[0] += 1
    print(dict(count))
    for k, v in sorted(kinds.items(), key=str):
        print(k, v[0])
    if len(sys.argv) > 2:
        rows = [
            {
                "roots (E6 part, hidden)": k[0],
                "reading": k[1],
                "net Q": k[2],
                "content": k[3],
                "times": v[0],
                "Y": v[1],
                "line": np.round(v[2], 6).tolist(),
                "u": np.round(v[3], 6).tolist(),
            }
            for k, v in sorted(kinds.items(), key=str)
        ]
        with open(sys.argv[2], "w") as f:
            f.write('{"count": ' + json.dumps(dict(count)) + ', "kinds": [\n')
            f.write(",\n".join(map(json.dumps, rows)) + "\n]}\n")


if __name__ == "__main__":
    main()
