# ruff: noqa: E501
r"""Task a2cubed-37, part 1: symmetry, D = 0, group left, masses, Yukawas, mu and proton operators of a stored set of vevs. Own code (a2cubed_37_model.py).
Run: python FILE FIELDS.json "SET NAME" [K for masses = 6] [K for mu = 8] [SEED]     (sets: data/a2cubed_37_sets.json)
"""

import itertools
import json
import sys
import time
from collections import Counter
from fractions import Fraction as Fr

import numpy as np
from a2cubed_37_model import D, DATA, OPS, Model, Terms, memory

X = {"Q": 0, "Qb": 0, "u": 1, "ub": 2, "d": 2, "db": 1, "L": 2, "H": 2, "e": 0, "eb": 0}  # B + L - 2Y mod 3 of the light fields; H = H_u


def snf(m):
    """(d, U, V) with U m V = diag(d), exact."""
    a = [[int(x) for x in r] for r in m]
    nr, nc = len(a), len(a[0])
    V = [[int(i == j) for j in range(nc)] for i in range(nc)]
    t = 0
    while t < min(nr, nc):
        piv = min(((abs(a[i][j]), i, j) for i in range(t, nr) for j in range(t, nc) if a[i][j]), default=None)
        if piv is None:
            break
        _, i, j = piv
        a[t], a[i] = a[i], a[t]
        for r in (*a, *V):
            r[t], r[j] = r[j], r[t]
        p = a[t][t]
        for i in range(t + 1, nr):
            k = a[i][t] // p
            if k:
                a[i] = [x - k * y for x, y in zip(a[i], a[t], strict=True)]
        for j in range(t + 1, nc):
            k = a[t][j] // p
            if k:
                for r in (*a, *V):
                    r[j] -= k * r[t]
        if any(a[i][t] for i in range(t + 1, nr)) or any(a[t][j] for j in range(t + 1, nc)):
            continue
        bad = next(((i, j) for i in range(t + 1, nr) for j in range(t + 1, nc) if a[i][j] % p), None)
        if bad:
            a[t] = [x + y for x, y in zip(a[t], a[bad[0]], strict=True)]
            continue
        t += 1
    return [abs(a[i][i]) if i < nr and i < nc else 0 for i in range(nc)], V


def hnf(rows):
    m, out, c = [[int(x) for x in r] for r in rows if any(r)], [], 0
    while m:
        while True:
            z = [r for r in m if r[c]]
            if len(z) < 2:
                break
            p = min(z, key=lambda r: abs(r[c]))
            for r in z:
                if r is not p:
                    k = r[c] // p[c]
                    r[:] = [x - k * y for x, y in zip(r, p, strict=True)]
        if z:
            out.append(z[0])
            m = [r for r in m if r is not z[0]]
        m = [r for r in m if any(r)]
        c += 1
    return out


def coordinates(basis, v):
    """Integer coordinates of v in an echelon basis."""
    v, out = [int(x) for x in v], []
    for b in basis:
        c = next(j for j, x in enumerate(b) if x)
        assert v[c] % b[c] == 0
        k = v[c] // b[c]
        v = [x - k * y for x, y in zip(v, b, strict=True)]
        out.append(k)
    assert not any(v)
    return out


class Symmetry:
    """All phases of the fields that leave W invariant (R symmetries included) and the vevs fixed, from the whole label lattice:
    charge perpendicular to colour and weak, sectors, H-momentum, right momentum (x1 + x2 in planes 1, 2; both in plane 3)."""

    def __init__(self, m, vevs):
        lab = lambda k: [*m.p[k], *m.g[k], *(m.r[k, 1:] - D // 2), m.pr[k, 0] + m.pr[k, 1], m.pr[k, 2] + m.pr[k, 3], *m.pr[k, 4:]]  # noqa: E731
        self.L = [lab(k) for k in range(len(m.q))]
        n = 22 + 3 + 3 + 4
        ident = []
        for i, md in enumerate((2, 3, 3)):
            z = [0] * n
            z[22 + i] = md
            ident.append(z)
        for i in range(3):
            for x in m.planes[i]:
                z = [0] * n
                z[25 + i] = D
                if i < 2:
                    z[28 + i] = int(x.sum())
                else:
                    z[30:] = [int(v) for v in x]
                ident.append(z)
        w = [0] * n
        w[25:28] = [-D] * 3
        A = hnf([*self.L, *ident, w])
        B = [coordinates(A, v) for v in [*ident, *(self.L[k] for k in vevs)]]
        d, V = snf(B)
        self.d = [x for x in d if x != 1]  # 0 = a U(1)
        keep = [j for j, x in enumerate(d) if x != 1]
        cls = lambda v: tuple(sum(c * V[i][j] for i, c in enumerate(coordinates(A, v))) % d[j] if d[j] else sum(c * V[i][j] for i, c in enumerate(coordinates(A, v))) for j in keep)  # noqa: E731
        self.cls, self.w = [cls(v) for v in self.L], cls(w)


def find_vevs(m, data):
    out = []
    for v in data:
        q, g = 2 * np.array(v["charge"]), (v["sector"][0] % 2, v["sector"][0] % 3, v["sector"][1])
        c = [k for k in range(len(m.q)) if m.name[k] == "1" and (m.q[k] == q).all() and tuple(m.g[k]) == g and [int(x) * 6 // D for x in m.r[k]] == v["rF"] and k not in out]
        assert c, ("vev not in my spectrum", v)
        out.append(c[0])
    return out


def dflat(m, vevs, v2):
    q = m.q[vevs].astype(object)
    s = sum((x * y for x, y in zip(v2, q, strict=True)), np.zeros(22, dtype=object)) + np.array(m.d["Tr q"], dtype=object)
    roots = {tuple(r) for r in m.d["roots"]}
    same = [(i, j) for i, j in itertools.combinations(range(len(vevs)), 2) if m.comp[vevs[i]][0] == m.comp[vevs[j]][0]]
    joined = [(i, j) for i, j in itertools.combinations(range(len(vevs)), 2) if tuple(int(x) for x in q[i] - q[j]) in roots]
    rk = np.linalg.matrix_rank(q.astype(float) / D)
    left = []
    for r in m.d["roots"]:
        r = np.array(r)
        ok = True
        for k in vevs:  # E_r v = 0 for every vev: r.q = 0 and q +- r is not a weight of the same multiplet
            i = m.comp[k][0]
            have = {tuple(c["q"]) for c in m.f[i]["comps"]}
            if int(m.ip(m.q[k], r)) or tuple((m.q[k] + r).tolist()) in have or tuple((m.q[k] - r).tolist()) in have:
                ok = False
        if ok:
            left.append(r)
    sm = sum(any((r == t * x).all() for x in (m.a, m.b, m.a + m.b, m.w) for t in (1, -1)) for r in left)
    t = np.array(m.d["Tr q"], dtype=object)
    fi = Fr(int((s - t) @ m.gl.astype(object) @ t), int(t @ m.gl.astype(object) @ t)) if not isinstance((s - t) @ m.gl.astype(object) @ t, Fr) else (s - t) @ m.gl.astype(object) @ t / int(t @ m.gl.astype(object) @ t)
    return {"sum |v|^2 q + Tr q = 0 exactly": not any(s), "(sum |v|^2 q).Tr q / |Tr q|^2": str(fi), "smallest |v|^2": str(min(v2)), "vevs in one multiplet": same, "vevs joined by a root": joined,
            "Cartan left": m.d["rank"] - int(rk), "roots left": len(left), "of colour and weak": sm}


class Study:
    def __init__(self, m, vevs, cls, op, seed=1):
        self.m, self.vevs, self.cls, self.opw = m, vevs, cls, op
        rng = self.rng = np.random.default_rng(seed)
        self.v = dict(zip(vevs, rng.uniform(0.6, 1.4, len(vevs)) * np.exp(2j * np.pi * rng.random(len(vevs))), strict=True))
        self.t = Terms(m, vevs)

    def tensor(self, o, kmax):
        """[tensor of order k], least orders."""
        m, legs = self.m, OPS[o]
        rows = [m.by[n] for n, _ in legs]
        wt = [w for _, w in legs]
        out = [np.zeros([len(r) for r in rows], complex) for _ in range(kmax + 1)]
        least = np.full([len(r) for r in rows], 99)
        for t in np.ndindex(*least.shape):
            ids = [rows[a][i] for a, i in enumerate(t)]
            if self.opw(ids) or (o == "W3 W3" and t[0] > t[1]) or (o == "L L e" and t[0] >= t[1]):
                continue
            for k in range(max(0, 3 - len(ids)), kmax + 1):
                for z in self.t.find(ids, k, wt):
                    c = np.exp(self.rng.uniform(-0.7, 0.7)) * np.exp(2j * np.pi * self.rng.random())
                    out[k][t] += c * np.prod([self.v[x] for x in z])
                    least[t] = min(least[t], k)
        return out, least, rows


def rank(x, size, tol=1e-9):
    return int((np.linalg.svd(x, compute_uv=False) > tol * max(size, 1e-300)).sum()) if x.size else 0


def main(path, name, kmax=6, kmu=8, seed=1):
    t0 = time.time()
    kmax, kmu = int(kmax), int(kmu)
    m = Model(path)
    data = json.loads((DATA / "a2cubed_37_sets.json").read_text(encoding="utf8"))["sets"][name]
    vevs, v2 = find_vevs(m, data), [Fr(v["|v|^2"]) for v in data]
    print("==", name, len(vevs), "vevs, all found in my spectrum as singlets of the Standard Model")
    print("D = 0 and group:", dflat(m, vevs, v2))
    s = Symmetry(m, vevs)
    print("group left by the vevs in the label lattice (0 = U(1), n = Z_n):", s.d, "class of W", s.w)
    # characters with cube 1 (or the torsion order): t/n * a + free * c / n
    tor = [j for j, x in enumerate(s.d) if x]
    free = [j for j, x in enumerate(s.d) if not x]
    hits = []
    if len(tor) == 1:
        n = s.d[tor[0]]
        for a, c in itertools.product(range(1, n), range(3 * n)):
            val = [Fr(x[tor[0]] * a, n) + Fr(x[free[0]] * c, 3 * n) for x in s.cls]
            hits.append((a, c, val))
    chi = None
    for a, c, val in hits:
        ok = all(any((v - Fr(X[f], 3)).denominator == 1 for v, nm in zip(val, m.name, strict=True) if nm == f) for f in ("Q", "u", "d", "L", "H", "e"))
        if all((3 * v).denominator == 1 for v in val) and ok:
            z = [int(3 * v) % 3 for v in val]
            net = {f: [sum(1 for x, nm in zip(z, m.name, strict=True) if nm == f and x == j) - sum(1 for x, nm in zip(z, m.name, strict=True) if nm == g and x == -j % 3) for j in range(3)] for f, g in (("Q", "Qb"), ("u", "ub"), ("d", "db"), ("L", "H"), ("e", "eb"))}
            good = all(net[f][X[f]] >= 3 for f in net)
            if good:
                chi = z
                print("  character", (a, c), "net numbers by charge 0, 1, 2:", net, "| singlets", [sum(1 for x, nm in zip(z, m.name, strict=True) if nm == "1" and x == j) for j in range(3)], "| H", [sum(1 for x, nm in zip(z, m.name, strict=True) if nm == "H" and x == j) for j in range(3)],
                      "W", (Fr(s.w[tor[0]] * a, s.d[tor[0]]) + Fr(s.w[free[0]] * c, 3 * s.d[tor[0]])))
    assert chi is not None, "no Z3 of B + L - 2Y"
    assert all(chi[k] == 0 for k in vevs)
    print("  invariant neutral components:", sum(1 for x, nm in zip(chi, m.name, strict=True) if nm == "1" and x == 0), "of", len(m.by["1"]))
    st = Study(m, vevs, chi, lambda ids: sum(chi[k] for k in ids) % 3, int(seed))
    # ------------------------------------------------ masses
    light, res = {}, {}
    for o in ("Qb Q", "ub u", "db d", "eb e", "W3 W3", "H L"):
        if not all(m.by.get(n) for n, _ in OPS[o]):
            light[o] = [], [(chi[k], x) for k, x in zip(m.by[OPS[o][1][0]], np.eye(len(m.by[OPS[o][1][0]])), strict=True)]
            continue
        ten, least, rows = st.tensor(o, kmax)
        if o == "W3 W3":
            ten = [x + x.T for x in ten]
        size = sum(np.linalg.norm(x) for x in ten)
        res[o] = [rank(sum(ten[: k + 1]), size) for k in range(kmax + 1)]
        tot = sum(ten)
        A, B = np.array([chi[k] for k in rows[0]]), np.array([chi[k] for k in rows[1]])
        la, lb = [], []
        for c in range(3):
            i, j = np.flatnonzero(A == c), np.flatnonzero(B == -c % 3)
            u, sv, vh = np.linalg.svd(tot[np.ix_(i, j)]) if len(i) and len(j) else (np.eye(len(i)), np.zeros(0), np.eye(len(j)))
            r = int((sv > 1e-9 * size).sum())
            za, zb = np.zeros((len(A), len(i) - r), complex), np.zeros((len(B), len(j) - r), complex)
            za[i], zb[j] = u[:, r:].conj(), vh[r:].conj().T
            la += [(c, x) for x in za.T]
            lb += [(-c % 3, x) for x in zb.T]
        light[o] = la, lb
        print(f"  {o}: {len(A)} x {len(B)}, rank by order 0..{kmax}", res[o], "| massless left:", dict(Counter(c for c, _ in la)), "right:", dict(Counter(c for c, _ in lb)), f"[{memory()} MB]", flush=True)
        if o == "H L":
            hrows, lrows, hl = rows[0], rows[1], least
    # ------------------------------------------------ Yukawas
    lq, lu, ld, le = (light[o][1] for o in ("Qb Q", "ub u", "db d", "eb e"))
    hu = [x for c, x in light["H L"][0]]
    down = [x for c, x in light["H L"][1] if c == 1]
    lep = [x for c, x in light["H L"][1] if c == 2]
    other = [x for c, x in light["H L"][1] if c == 0]
    print("  light doublets: H_u", len(hu), "H_d (charge 1)", len(down), "leptons (charge 2)", len(lep), "charge 0", len(other), "| Q u d e", len(lq), len(lu), len(ld), len(le))
    yu, lu3, r3 = st.tensor("Q u H", kmax)
    cubic = [(r3[0][i], r3[1][j], r3[2][k]) for i, j, k in np.argwhere(yu[0] != 0)]
    print("  cubic Q u H:", cubic, "copies of the same field are listed one by one")
    hv = hu[0]
    print("  weight of the cubic H_u in the massless one:", {k: round(float(abs(hv[r3[2].index(k)]) ** 2), 6) for k in {c[2] for c in cubic}}, "composition", {hrows[i]: round(float(abs(x) ** 2), 4) for i, x in enumerate(hv) if abs(x) > 1e-6})
    mat = lambda v: np.array([x for _, x in v])  # noqa: E731
    yd, _, _ = st.tensor("Q d L", kmax)
    yl, _, _ = st.tensor("L L e", kmax)
    yl = [x - x.transpose(1, 0, 2) for x in yl]
    if len(down) == 1 and len(lep) == 3:
        hd = down[0]
        for n, ts in (("up", [np.einsum("ijk,ai,bj,k->ab", x, mat(lq), mat(lu), hv) for x in yu]), ("down", [np.einsum("ijk,ai,bj,k->ab", x, mat(lq), mat(ld), hd) for x in yd]),
                      ("lepton", [np.einsum("ijk,ai,j,bk->ab", x, np.array(lep), hd, mat(le)) for x in yl])):
            size = sum(np.linalg.norm(x) for x in {"up": yu, "down": yd, "lepton": yl}[n])
            rk = [rank(sum(ts[: k + 1]), size) for k in range(kmax + 1)]
            print(f"  Yukawa {n}: rank by order", rk, "orders of the units", [next(k for k, x in enumerate(rk) if x > i) for i in range(rk[-1])], "singular values", np.linalg.svd(sum(ts), compute_uv=False).round(4).tolist())
    # ------------------------------------------------ mu
    h0 = [i for i, x in enumerate(hv) if abs(x) > 1e-6]
    print("  mu: H_u components", [hrows[i] for i in h0], "their least mass orders up to", kmax, {lrows[j]: int(hl[i, j]) for i in h0 for j in range(len(lrows)) if hl[i, j] < 99})
    big = Terms(m, vevs, (kmu + 1) // 2)
    for k in range(kmax + 1, kmu + 1):
        hit = {}
        for i in h0:
            for j, b in enumerate(lrows):
                if (chi[hrows[i]] + chi[b]) % 3 == 0:
                    z = big.find([hrows[i], b], k, [w for _, w in OPS["H L"]])
                    if z:
                        hit[b] = len(z)
        print(f"  mu terms of the massless H_u with {k} vevs (partner: number)", hit, f"[{memory()} MB, {time.time() - t0:.0f} s]", flush=True)
    # ------------------------------------------------ proton
    ops = {"udd": "udd", "QdL": "QdL", "LLe": "LLe", "LH": "LH", "QQQL": "QQQL", "uude": "uude", "LLHH": "LLHH", "mu": "HD"}
    val = {**X, "D": 1}
    print("  charge of the operators of light fields (0 = allowed):", {n: sum(val[c] for c in w) % 3 for n, w in ops.items()}, "; triplet exchange keeps the charge, because W and every vev are neutral")
    need = {"db with Q Q": 0, "db with u e": -(X["u"] + X["e"]) % 3, "d with Q L": -(X["Q"] + X["L"]) % 3, "d with u d": -(X["u"] + X["d"]) % 3}
    print("  triplets by charge: d", dict(Counter(chi[k] for k in m.by["d"])), "db", dict(Counter(chi[k] for k in m.by["db"])), "; charge a triplet needs to couple to light fields:", need,
          "; a mass joins opposite charges, so QQQL needs", (need["db with Q Q"] + need["d with Q L"]) % 3, "and uude", (need["db with u e"] + need["d with u d"]) % 3, "to be 0")
    print(f"  {time.time() - t0:.0f} s, peak {memory()} MB")


if __name__ == "__main__":
    main(*sys.argv[1:])
