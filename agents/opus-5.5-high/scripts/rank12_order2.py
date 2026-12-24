r"""Extra order-2 shifts on the rank 12 and 10 lattices of quotient-three (task rank12-order2).

Run: python FILE check E4B|E4A N   exact engine against the count, N shifts per lattice
     python FILE one OUT.jsonl [again]  every order-2 shift of the eleven lattices, all h
     python FILE e3a-compare OUT.jsonl    its lattices of rank 12 and 10 against the eleven
     python FILE closure ONE.jsonl OUT.jsonl  neighbours of the new lattices, until none is new
     python FILE e3a OUT.jsonl A B [SIZE]  blocks A..B of the order-3 shifts of the frame E3A
"""

import itertools
import json
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
import quotient_three_rank12 as q3
import sympy as sy
from quotient_three_flux import ONE, kernel, maximal, norm, reduce
from verify_610_hamiltonian import short

from strings4d.leech import _int_row_reduce

EPS = 1e-6


def hnf(rows):
    h, _, r = _int_row_reduce(np.asarray(rows).astype(object).tolist())
    return np.array([[int(x) for x in y] for y in h[:r]], dtype=np.int64)


def double(c, g):
    """Basis (rows, units 1/2) of Gamma' = {p.s integer} + Z s, s = c/2 (c c = 0 mod 4)."""
    w = c @ g % 2
    p = int(np.flatnonzero(w)[0])
    v = np.zeros(28, int)
    v[p] = (c @ g @ c // 4) % 2                                # s + v: even norm
    s = c + 2 * v
    assert (s @ g @ s) % 8 == 0
    rows = 2 * ONE
    rows[:, p] -= 2 * w * (np.arange(28) != p)
    rows[p, p] = 4
    b = hnf(np.vstack([rows, s]))
    assert len(b) == 28 and abs(abs(np.linalg.det(b / 2.)) - 1) < EPS
    return b


class Neighbour(q3.Lattice):
    """Order-2 quotient of the lattice par by the shift c.i/2, c in coordinates of I."""

    def __init__(self, par, c):
        self.angles, self.t1, self.t2 = par.angles, par.t1, par.t2
        g, act = par.g, par.a
        maj = np.array((par.gl + par.gr).tolist(), float)
        maj *= np.sign(maj[0, 0])
        b = reduce(double(np.asarray(c) @ par.i, g), maj)
        co0 = np.array(par.gr.tolist(), float)
        right = np.round(18 * co0).astype(int)
        assert np.abs(right - 18 * co0).max() < 1e-5
        left = reduce(kernel(b @ right) @ b, g)
        x = np.round(short((left @ g @ left.T) / 4., np.zeros(len(left)), 2.0)) @ left / 2
        x = x[np.abs(norm(x, g) - 2) < EPS]
        mean = sum(np.linalg.matrix_power(act, i) for i in range(6)) / 6
        hidden = x[np.abs(x @ mean).max(1) < EPS]
        self.hidden = len(hidden)
        th = maximal(act, hidden, g)
        a = b @ th @ np.linalg.inv(b)
        self.a, self.g = np.round(a).astype(int), np.round((b @ g @ b.T) / 4.).astype(int)
        assert np.abs(a - self.a).max() < EPS and (self.a @ self.g @ self.a.T == self.g).all()
        self.setup(sy.Matrix(b.tolist()) / 2, par.gl, par.gr, np.round(x @ np.linalg.inv(b / 2.)))

    def setup(self, co, gl, gr, x):
        self.order = next(n for n in range(1, 99)
                          if (np.linalg.matrix_power(self.a, n) == ONE).all())
        self.odd = []                                          # lifts with order doubling
        for k in (1, 3):
            f = kernel(np.linalg.matrix_power(self.a, 2 * k % 6) - ONE) if k == 1 else ONE
            if (np.diag(f @ np.linalg.matrix_power(self.a, k) @ self.g @ f.T) % 2).any():
                self.odd.append(k)
        self.gl, self.gr = co * gl * co.T, co * gr * co.T
        self.x = x.astype(int)
        self.i = reduce(kernel(self.a - ONE), self.g)
        self.gi = self.i @ self.g @ self.i.T
        self.gin = np.linalg.inv(self.gi.astype(float))
        self.det = round(np.linalg.det(self.gi))
        self.fixed = int((self.x @ self.a == self.x).all(1).sum())
        ev = np.linalg.eigvals(self.a.astype(float))
        self.full = round(np.prod([abs(1 - t) for t in ev if abs(1 - t) > EPS]))
        if len(self.i) not in (10, 12):
            return
        f = np.round(short(self.gi.astype(float), np.zeros(len(self.i)), 4.0)).astype(int)
        self.f4 = f[norm(f, self.gi) == 4]
        self.cosets = {d: self.dual(d) for d in (1, 2, 3)}
        self.d1 = self.tr = round(np.sqrt(self.full / self.det))
        assert self.d1**2 * self.det == self.full and self.d1 % 2     # else tr is its 3-part
        f2 = kernel(self.a @ self.a - ONE)
        self.d2 = round(np.sqrt(243 / np.linalg.det((f2 @ self.g @ f2.T).astype(float))))
        self.d3 = fixed3(self)

    def count(self, h6):
        """As in Lattice; theta turns the D_3 fixed points of theta^3 with trace = D_3 mod 3 = +-1,
        and the signs of Lattice.count hold for D_3 = 2 (trace -1)."""
        out = super().count(h6)
        if self.d3 % 3 == 1:
            out[3] = Counter({q: -n for q, n in out.get(3, {}).items()})
        return out

    def key(self):
        return (len(self.i), self.det, self.full, len(self.x), self.fixed, *self.odd)


def fixed3(lat):
    m = np.linalg.matrix_power(lat.a, 3)
    f = kernel(m - ONE)
    ev = np.linalg.eigvals(m.astype(float))
    full = round(np.prod([abs(1 - t) for t in ev if abs(1 - t) > EPS]))
    out = round(np.sqrt(full / np.linalg.det((f @ lat.g @ f.T).astype(float))))
    assert out % 3
    return out


def light_s(self):
    """LatVec.S of the exact engine in blocks: same formula, bounded memory."""
    lat, dd = self.lat, self.D
    ph0 = np.exp(2j * np.pi * np.mod((self.MU * self.NU).sum(1), dd * dd) / (dd * dd))
    w0 = self.C * ph0 / np.sqrt(lat.det)
    nnu = -(self.MU @ lat.G)
    nnu_c = np.mod(nnu, dd)
    kfl, groups, out = (nnu - nnu_c) // dd, {}, ([], [], [])
    for j in range(len(self.C)):
        groups.setdefault((self.NU[j].tobytes(), nnu_c[j].tobytes()), []).append(j)
    for js in groups.values():
        num = (self.NU[js[0]][None] + dd * lat.reps) @ lat.adj
        assert not np.mod(num, lat.det).any()
        y, k = num // lat.det, kfl[js].T
        out[0].append(y)
        out[1].append(np.repeat(nnu_c[js[0]][None], len(y), axis=0))
        out[2].append(np.concatenate([np.exp(2j * np.pi * np.mod(y[a:a + 256] @ k, dd) / dd)
                                      @ w0[js] for a in range(0, len(y), 256)]))
    return q3.fa.LatVec(lat, dd, np.vstack(out[0]), np.vstack(out[1]),
                        np.concatenate(out[2])).canon()


q3.fa.LatVec.S = light_s
full_expand = q3.fa.Orbifold.expand


def light_expand(self, a, *args, **kw):
    """Orbifold.expand that keeps the partition functions and vectors of one sector only."""
    if self.__dict__.get("_now") != a:
        self._z.clear()
        self.__dict__.get("_vec_cache", {}).clear()
        self._now = a
    return full_expand(self, a, *args, **kw)


q3.fa.Orbifold.expand = light_expand


def shifts2(lat):
    """One c per orbit of I / 2 I with c c = 0 mod 4, under the Weyl group at h = 0."""
    g = lat.gi.astype(int)
    n = len(g)
    c = np.array(list(itertools.product((0, 1), repeat=n)), dtype=np.int64)
    w = 2 ** np.arange(n)[::-1]
    good = norm(c, g) % 4 == 0
    good[0] = False
    rt, nn = q3.roots_at(lat, np.zeros(n, int))
    perms = []
    for a in q3.simple_roots(rt, nn, g):
        m = np.eye(n) - 2 * np.outer(g @ a, a) / (a @ g @ a)
        assert np.abs(m - np.round(m)).max() < EPS
        perms.append((c @ np.round(m).astype(int) % 2) @ w)
    lab = np.arange(len(c))
    while True:
        old = lab.copy()
        for q in perms:
            lab = np.minimum(lab, lab[q])
        if (lab == old).all():
            break
    reps = np.flatnonzero(good & (lab == np.arange(len(c))))
    return [c[r].tolist() for r in reps], int(good.sum())



class Shifts:
    """Orbits of h in I/6 modulo I*, the Weyl group at h = 0 and -1, level matched: 3-parts along a
    tree, 2-parts under Schreier elements of the stabiliser. Never merges two different orbits; a
    missing Schreier element only gives a repeated representative. Memory: 3^k words of 4 bytes."""

    def __init__(self, lat):
        self.g = g = lat.gi.astype(int)
        n = len(g)
        self.y3, _, p3 = q3.echelon(g, 3)
        self.y2, _, p2 = q3.echelon(g, 2)
        rt, nn = q3.roots_at(lat, np.zeros(n, int))
        gens = [-np.eye(n)] + [np.eye(n) - 2 * np.outer(g @ a, a) / (a @ g @ a)
                               for a in q3.simple_roots(rt, nn, g)]
        assert max(np.abs(m - np.round(m)).max() for m in gens) < EPS
        self.m3, self.m2 = ([(y @ np.round(m).astype(int) @ g % p)[:, piv] for m in gens]
                            for y, p, piv in ((self.y3, 3, p3), (self.y2, 2, p2)))
        k3, k2 = len(p3), len(p2)
        self.w3 = 3 ** np.arange(k3)
        lab, par = np.full(3**k3, -1, np.int32), np.full(3**k3, -1, np.int8)
        reps, p = [], 0

        def vec(i):
            return (i[:, None] // self.w3) % 3
        while p < len(lab):
            if lab[p] >= 0:
                p += 1
                continue
            reps.append(p)
            lab[p], front = p, np.array([p])
            while len(front):
                new, e = [], vec(front)
                for k, m in enumerate(self.m3):
                    j = np.unique(e @ m % 3 @ self.w3)
                    j = j[lab[j] < 0]
                    lab[j], par[j] = p, k
                    new.append(j)
                front = np.concatenate(new)
        inv3 = [np.linalg.matrix_power(m, 1) for m in self.m3]     # reflections: own inverse
        for m in self.m3:
            assert (m @ m % 3 == np.eye(k3, dtype=int)).all()
        codes = np.array(list(itertools.product((0, 1), repeat=k2)))
        w2, rng = 2 ** np.arange(k2)[::-1], np.random.default_rng(5)
        self.out, self.total, sizes = [], 0, np.bincount(lab, minlength=len(lab))
        v2 = codes @ self.y2
        n2 = norm(3 * v2, g)
        for r in reps:
            u3 = vec(np.array([r]))[0]
            h3 = u3 @ self.y3
            good = (norm(4 * h3[None], g)[0] + n2 + 24 * (v2 @ g @ h3)) % 12 == 8
            self.total += int(good.sum()) * int(sizes[r])
            if not good.any():
                continue
            stab = set()
            for _ in range(600):
                x, a = u3, np.eye(k2, dtype=int)
                for j in rng.integers(0, len(gens), 25):
                    x, a = x @ self.m3[j] % 3, a @ self.m2[j] % 2
                while (q := par[x @ self.w3]) >= 0:
                    x, a = x @ inv3[q] % 3, a @ self.m2[q] % 2
                assert (x == u3).all()
                stab.add(a.astype(np.int8).tobytes())
            la = np.arange(len(codes))
            perms = [(codes @ np.frombuffer(a, np.int8).reshape(k2, k2) % 2) @ w2 for a in stab]
            while True:
                old = la.copy()
                for q in perms:
                    assert (good[q] == good).all()
                    la = np.minimum(la, la[q])
                if (la == old).all():
                    break
            for c in np.flatnonzero(good & (la == np.arange(len(la)))):
                self.out.append(((4 * h3 + 3 * v2[c]) % 6).tolist())


def fingerprint(lat):
    """Invariants of (Gamma, theta): sizes, root system with levels at h = 0, short vectors of I
    and of I* (norms up to 6 and 4/3)."""
    if len(lat.i) > 12:
        return repr(lat.key())
    rt, nn = q3.roots_at(lat, np.zeros(len(lat.i), int))
    ip = np.abs(rt @ lat.gi @ rt.T) > EPS
    left, comps = set(range(len(rt))), []
    while left:
        front = comp = {left.pop()}
        while front:
            front = {int(j) for i in front for j in np.flatnonzero(ip[i])} & left
            left -= front
            comp = comp | front
        c = sorted(comp)
        rk = np.linalg.matrix_rank(rt[c], tol=1e-5)
        comps.append((int(rk), len(c), *sorted(Counter(nn[c].tolist()).items())))
    s = Counter(np.round(norm(np.round(short(lat.gi.astype(float), np.zeros(len(lat.i)), 6.0)),
                              lat.gi)).astype(int).tolist())
    d = Counter(np.round(norm(np.round(short(lat.gin, np.zeros(len(lat.i)), 4 / 3 + 1e-6)),
                              lat.gin), 4).tolist())
    return repr((lat.key(), sorted(comps), sorted(s.items()), sorted(d.items())))



def readings(lat, h6, left):
    """[(net Q, u, d, L, e; other net multiplets; roots in the span; same for U + theta^2)] of the
    frames with F dominant, without repetition. Second method for q3.readings."""
    gi = lat.gi
    rt, n = q3.roots_at(lat, h6)
    one = rt[n == 1]
    f = lat.f4[np.abs((y := lat.f4 @ gi @ np.array(h6) / 6) - np.round(y)) < EPS]
    sim = q3.simple_roots(rt, n, gi)
    if len(sim) and len(f):
        f = f[(f @ gi @ sim.T > -EPS).all(1)]
    if not len(one) or not len(f):
        return Counter()
    tot, par = (Counter() for _ in range(2))
    for k, c in left.items():
        tot.update(c)
        if k % 2 == 0:
            par.update(c)
    tot, par = q3.net(tot), q3.net(par)
    ch = [c for c in tot if abs(tot[c]) > EPS or abs(par.get(c, 0)) > EPS]
    q = np.array(ch).reshape(-1, len(gi)) / 72 @ lat.gin
    kt, kp = (np.array([c.get(x, 0) for x in ch]) / 2 for c in (tot, par))
    oo, ip = np.round(one @ gi @ one.T, 4), np.round(f @ gi @ one.T, 4)
    lab1, qf = np.round(2 * q @ gi @ one.T).astype(int), 6 * q @ gi @ f.T
    out, cache = Counter(), {}
    ij = [(i, j) for i, j in np.argwhere(oo == -.5).tolist()]
    for s in range(len(f)):
        up, zero = ip[s] == 1, ip[s] == 0
        for i, j in ij:
            if not (up[i] and zero[j]):
                continue
            for w in np.flatnonzero(up & (oo[i] == 0) & (oo[j] == 0)):
                lab = lab1[:, [i, j, w]]
                y = np.round(qf[:, s] - 4 * lab[:, 0] - 2 * lab[:, 1] - 3 * lab[:, 2], 3)
                ck = hash((lab.tobytes(), y.tobytes()))
                if ck not in cache:
                    d = q3.zi.content(lab, y, kt)
                    v = [round(d.get(a, 0) - d.get((a[1], a[0], a[2], -a[3]), 0)) for a in q3.FAM]
                    ex = sum(a not in q3.FAM and (a[1], a[0], a[2], -a[3]) not in q3.FAM
                             for a in d)
                    span = np.stack([one[i], one[j], one[w], f[s]]) @ gi
                    pr = np.linalg.pinv(span @ lat.gin @ span.T)
                    r = int((np.abs(norm(rt @ span.T, pr) - norm(rt, gi)) < 1e-5).sum())
                    sg = -1 if v[0] < 0 or v[0] == 0 and v[4] < 0 else 1
                    p = ()
                    if not ex:
                        d = q3.zi.content(lab, y, kp)                 # p: twice the net number
                        p = tuple(round(2 * sg * (d.get(a, 0) - d.get(
                            (a[1], a[0], a[2], -a[3]), 0))) for a in q3.FAM)
                    cache[ck] = (*(sg * a for a in v), ex, r, p)
                out[cache[ck]] += 1
    return out


def check(lat, h6):
    """Exact engine against the count, by sector and charge."""
    row = q3.exact(lat, h6)
    assert row["engine minus count, by sector"] == [0.0] * 4, row
    return row


if __name__ == "__main__" and sys.argv[1] == "check":
    # one lattice of each fingerprint among the neighbours, N shifts with the engine
    seen, rng = set(), np.random.default_rng(4)
    for kind, dig in q3.TYPES.items():
        if kind[0] != sys.argv[2]:
            continue
        par = q3.Lattice(kind[0], dig)
        for c in shifts2(par)[0]:
            lat = Neighbour(par, c)
            if len(lat.i) > 12 or (fp := fingerprint(lat)) in seen:
                continue
            seen.add(fp)
            t0 = time.time()
            hs = Shifts(lat).out
            for i in rng.permutation(len(hs))[:int(sys.argv[3])]:
                r = q3.exact(lat, hs[i])
                a = Counter({k[:7]: 0 for k in readings(lat, hs[i], lat.count(hs[i]))})
                same = set(a) == set(q3.readings(lat, hs[i], lat.count(hs[i]))[1])
                print(lat.key(), "D", lat.d1, lat.d2, lat.d3, "orbits", len(hs), "h", i, r["N"],
                      r["tachyons"], r["Green-Schwarz"], r["engine minus count, by sector"], same,
                      round(time.time() - t0, 1), "s", flush=True)


def survey(lat):
    """All the order-6 shifts of a lattice: number of classes of h with each family number."""
    sh = Shifts(lat)
    stat, rule, hits, spread, ex = Counter(), Counter(), [], set(), {}
    for h6 in sh.out:
        read = readings(lat, h6, lat.count(h6))
        stat["with a reading"] += bool(read)
        stat["with a reading outside SU(5)"] += any(r[6] == 8 for r in read)
        spread |= {r[0] for r in read if r[6] == 8}
        for free in (True, False):
            full = {r[0] for r in read if (r[6] == 8) == free and not r[5]
                    and len(set(r[:5])) == 1}
            for n in full:
                stat["outside" if free else "inside", n] += 1
                ex.setdefault((free, n), h6)
        if any(r[6] == 8 and not r[5] and set(r[:5]) == {3} for r in read):
            hits.append(h6)
        if any(r[6] == 8 and r[5] and set(r[:5]) == {3} for r in read):
            stat["3 families and net exotics, outside"] += 1
        for r, n in read.items():                              # N, k, 2 (d - Q) of U + theta^2
            if r[6] == 8 and not r[5]:
                rule[r[0], r[2] - r[0], r[7][2] - r[7][0]] += n
    return {"rank": len(lat.i), "det": lat.det, "roots, fixed": [len(lat.x), lat.fixed],
            "D": [lat.d1, lat.d2, lat.d3], "level-matched shifts": sh.total, "classes": len(sh.out),
            **{k: v for k, v in stat.items() if isinstance(k, str)},
            **{w: sorted([k[1], v] for k, v in stat.items() if k[0] == w)
               for w in ("outside", "inside")},
            "net Q outside": sorted(spread), "hits": hits,
            "examples": [[*k, h] for k, h in sorted(ex.items())],
            "N, k, 2 k_P3, readings": sorted([*k, v] for k, v in rule.items())}


def level_two(lat):
    """Is there any possible gauge boson of level 2 (norm 1 projection of a root) for some h?"""
    pr = lat.x @ lat.g @ lat.i.T @ lat.gin
    return bool((np.abs(norm(pr, lat.gi) - 1) < 1e-4).any())


def one_step(path, again=False):
    """Every order-2 shift of the eleven lattices, one per orbit. First pass: lattices with a
    fingerprint seen before are only listed; `again` reads them too (no identification at all)."""
    path = Path(path)
    done = {json.dumps(r["id"]) for r in map(json.loads, path.read_text().splitlines())
            if not (again and "repeated" in r)} if path.exists() else set()
    seen = {r.get("fingerprint") for r in map(json.loads, path.read_text().splitlines())
            } if path.exists() else set()
    for kind, dig in q3.TYPES.items():
        par = q3.Lattice(kind[0], dig)
        reps, total = shifts2(par)
        for n, c in enumerate(reps):
            name = [*kind, n, len(reps), total]
            if json.dumps(name) in done:
                continue
            t0, lat = time.time(), Neighbour(par, c)
            row = {"id": name, "c": c, "odd": lat.odd, "order": lat.order}
            if len(lat.i) > 12:
                assert not level_two(lat)
                row |= {"rank": len(lat.i), "det": lat.det, "level 2 possible": False}
            else:
                row["fingerprint"] = fp = fingerprint(lat)
                if again or fp not in seen:
                    row |= survey(lat)
                else:
                    row["repeated"] = True
                seen.add(fp)
            row["seconds"] = round(time.time() - t0, 1)
            with path.open("a", encoding="utf8", newline="\n") as fh:
                fh.write(json.dumps(row) + "\n")
            print(name, {k: row.get(k) for k in ("rank", "classes", "outside", "inside", "hits",
                                                 "seconds")}, flush=True)


if __name__ == "__main__" and sys.argv[1] == "one":
    one_step(sys.argv[2], sys.argv[3:] == ["again"])


def e3a(path, start, stop, size=729):
    """Order-3 shifts of the 6A frame E3A that move the fixed points of theta: types of lattices.
    Block n = one class of H1[3] up to sign, with all the 3^6 gauge parts or `size` random ones."""
    from quotient_three import rank3
    from quotient_three_flux import null3, quotient
    m = q3.vf.six_a_model("E3A")
    act, g = np.array(m.action_in_basis(1).tolist(), int), np.array(m.gram.tolist(), int)
    right = np.round(18 * np.array(m.coords.tolist(), float)[:, 24:]).astype(int)
    fix, extra = kernel(act - ONE), []
    free = fix % 3
    for v in null3(act - ONE):
        if rank3(np.vstack([free, *extra, v])) > len(free) + len(extra):
            extra.append(v)
    cls = [x for x in itertools.product(range(3), repeat=len(extra))
           if next((y for y in x if y), 2) == 1]
    mean = sum(np.linalg.matrix_power(act, i) for i in range(6)) / 6
    print("rank I", len(fix), "3-rank", len(extra), "blocks", len(cls), flush=True)
    for n in range(start, min(stop, len(cls))):
        t0, stat, ex = time.time(), Counter(), {}
        c0 = sum(x * b for x, b in zip(cls[n], extra, strict=True))
        ys = np.array(list(itertools.product(range(3), repeat=len(fix))))
        for y in ys[np.random.default_rng(n).permutation(len(ys))[:size]]:
            c = (c0 + y @ free) % 3
            if (c @ g @ c) % 3:
                continue
            b = quotient(c, g)
            left = reduce(kernel(b @ right) @ b, g)
            x = short((left @ g @ left.T) / 9., np.zeros(len(left)), 2.0) @ left / 3
            x = x[np.abs(norm(x, g) - 2) < EPS]
            th = maximal(act, x[np.abs(x @ mean).max(1) < EPS], g)
            inv = kernel(b @ (th - ONE)) @ b / 3
            ev = np.linalg.eigvals(th)
            pr = x @ g @ inv.T @ np.linalg.inv(inv @ g @ inv.T) @ inv
            nn = Counter(np.round(norm(pr, g), 3).tolist())
            ang = Counter(np.abs(np.round(np.angle(ev) * 6 / 2 / np.pi)).astype(int).tolist())
            key = repr((len(inv), round(np.linalg.det(inv @ g @ inv.T)),
                        round(np.prod([abs(1 - t) for t in ev if abs(1 - t) > EPS])),
                        [ang[k] for k in (0, 1, 2, 3)], len(x), sorted(nn.items())))
            stat[key] += 1
            ex.setdefault(key, "".join(map(str, c.tolist())))
        row = {"block": n, "class": cls[n], "types": [[k, v, ex[k]] for k, v in stat.items()],
               "seconds": round(time.time() - t0, 1)}
        with Path(path).open("a", encoding="utf8", newline="\n") as fh:
            fh.write(json.dumps(row) + "\n")
        print(n, dict(stat), row["seconds"], flush=True)


if __name__ == "__main__" and sys.argv[1] == "e3a":
    e3a(sys.argv[2], *map(int, sys.argv[3:]))


def closure(src, path):
    """Order-2 neighbours of the neighbours, by fingerprint; new lattices are read and followed."""
    path, seen, queue = Path(path), {}, []
    for r in map(json.loads, Path(src).read_text().splitlines()):
        if "fingerprint" in r and r["fingerprint"] not in seen:
            seen[r["fingerprint"]] = 1
            queue.append((tuple(r["id"][:4]), [r["c"]]))
    while queue:
        kind, chain = queue.pop(0)
        lat = q3.Lattice(kind[0], q3.TYPES[kind])
        for c in chain:
            lat = Neighbour(lat, c)
        new, high, reps = 0, 0, shifts2(lat)[0]
        for c in reps:
            nb = Neighbour(lat, c)
            assert not nb.odd
            if len(nb.i) > 12:
                assert not level_two(nb)
                high += 1
                continue
            if (fp := fingerprint(nb)) in seen:
                continue
            seen[fp] = 1
            new += 1
            queue.append((kind, [*chain, c]))
            row = {"id": [*kind, "chain"], "chain": [*chain, c], "fingerprint": fp, **survey(nb)}
            with path.open("a", encoding="utf8", newline="\n") as fh:
                fh.write(json.dumps(row) + "\n")
            print("new", nb.key(), row["outside"], "hits", row["hits"], flush=True)
        print(kind, len(chain), "neighbours", len(reps), "rank 18:", high, "new", new, "queue",
              len(queue), flush=True)
    print("closed:", len(seen), "lattices")


if __name__ == "__main__" and sys.argv[1] == "closure":
    closure(sys.argv[2], sys.argv[3])


if __name__ == "__main__" and sys.argv[1] == "e3a-compare":
    # the lattices of rank 12 and 10 of an e3a file against the eleven, by fingerprint
    q3.FRAMES["E3A"] = q3.FRAMES["E4A"]                       # same left angles after `maximal`

    def mark(frame, c):
        lat = q3.Lattice(frame, c)
        lat.odd, lat.fixed = [], int((lat.x @ lat.a == lat.x).all(1).sum())
        lat.full = q3.FRAMES[frame][0]
        lat.key = lambda: Neighbour.key(lat)
        return fingerprint(lat)
    old = {mark(k[0], c): k for k, c in q3.TYPES.items()}
    todo = {(eval(k)[0], eval(k)[4], c) for r in map(json.loads, open(sys.argv[2]))
            for k, _, c in r["types"] if eval(k)[0] in (10, 12)}
    print(len(todo), Counter(str(old.get(mark("E3A", c)))
                             for *_, c in sorted(todo)))
