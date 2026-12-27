# ruff: noqa: E501
r"""Left automorphisms of order 6 in the family of glued A2 / E6 / E8 lattices (task d4-left-order6).

Family (as in origin_551d.py family): m compact right A2 planes, D = 10 - 2m, left lattice L even of
rank 26 - D, blocks E8, E6, A2 ('8', '6', '2') glued by a ternary code without new roots, with
L*/L = Z3^m and the form of A2^m.  Aut(L) = W x| H: W the Weyl group of the blocks, H the signed
permutations of equal blocks that keep the code (sign -1 = minus the identity on the block).

An element g is described by cycles of blocks: (kind, c, sign, class) = a cycle of c equal blocks whose
c-th power on one block is u = sign * (an element of W(kind) of the given class).  Its characteristic
polynomial on the cycle is chi_u(x^c).  Eigenvalues are stored as N[t], t = 0..5: the multiplicity of
exp(2 pi i t / 6).  The shape 1^m1 2^m2 3^m3 6^m6 on the 24 left directions includes D - 2 extra
eigenvalues 1 (the transverse spacetime directions).

  classes            conjugacy classes of W(A2), W(E6) (full enumeration) and W(E8) (sampling, certified
                     by the count of separated classes)
  shapes OUT         step A, no code: every distribution of the blocks in cycles, all shapes, for each
                     lattice type of the family; step B: which signed permutations keep some code
  sixa OUT           every realisation of 1^2 2^2 3^2 6^2: codes, fixed and coinvariant lattice, charges
  compact SRC OUT    small version of the output of sixa (the one stored in data/)
  match SRC OUT      left vacua of the realised shapes (SRC = output of shapes)
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE classes | shapes OUT [N] | sixa OUT
Exact integer / rational arithmetic throughout (floats only inside al.short, whose output is rechecked).
"""

import itertools
import json
import pickle
import sys
from collections import Counter
from fractions import Fraction as Fr
from math import gcd
from pathlib import Path

import a2cubed_lattices as al
import numpy as np
import origin_551d as og

DATA = Path(__file__).resolve().parent.parent / "data"
TMP = Path("/tmp/d4-left-order6")
RANK = {"8": 8, "6": 6, "2": 2}
NAME = {"8": "E8", "6": "E6", "2": "A2"}
SIXA = (8, 2, 4, 4, 4, 2)  # N[t] of 1^2 2^2 3^2 6^2 on the 24 directions


# ---------------------------------------------------------------------- classes of the blocks
def reflection(kind, c):
    """Matrix (row convention x -> x @ R) of the reflection in the root with coordinates c."""
    g = al.cartan(kind)
    return np.eye(len(g), dtype=np.int64) - np.outer(g @ c, c)


def order(u):
    p, k = u, 1
    e = np.eye(len(u), dtype=np.int64)
    while not np.array_equal(p, e):
        p, k = p @ u, k + 1
        assert k < 200
    return k


def charpoly(u):
    """Integer coefficients of det(x - u), by Faddeev-LeVerrier in exact arithmetic."""
    n = len(u)
    a = [[Fr(int(x)) for x in r] for r in u]
    m = [[Fr(int(i == j)) for j in range(n)] for i in range(n)]
    co = [Fr(1)]
    for k in range(1, n + 1):
        am = [[sum(a[i][t] * m[t][j] for t in range(n)) for j in range(n)] for i in range(n)]
        c = -sum(am[i][i] for i in range(n)) / k
        co.append(c)
        m = [[am[i][j] + (c if i == j else 0) for j in range(n)] for i in range(n)]
    assert all(x.denominator == 1 for x in co)
    return tuple(int(x) for x in co)


CYC = {1: (1, -1), 2: (1, 1), 3: (1, 1, 1), 6: (1, -1, 1)}


def cyclo_exps(poly):
    """(e1, e2, e3, e6) if the polynomial is a product of Phi_1, Phi_2, Phi_3, Phi_6; else None."""
    p, out = list(poly), []
    for d in (1, 2, 3, 6):
        q, e = CYC[d], 0
        while len(p) >= len(q):
            quo, rem = np.polydiv(np.array(p, float), np.array(q, float))
            if np.abs(rem).max() > 1e-9:
                break
            p, e = [int(round(x)) for x in quo], e + 1
        out.append(e)
    return tuple(out) if p == [1] else None


def fine(kind, u):
    """Class function that separates the classes: characteristic polynomial and the histograms of
    r . u^j r over the roots r, j = 1, 2, 3."""
    r = np.round(al.roots(kind)).astype(np.int64)
    g = al.cartan(kind)
    key, p = [charpoly(u)], np.eye(len(u), dtype=np.int64)
    for _ in range(3):
        p = p @ u
        ip = np.einsum("ni,ij,nj->n", r @ p, g, r)
        key.append(tuple(sorted(Counter(ip.tolist()).items())))
    return tuple(key)


def weyl_classes(kind):
    """{fine key: representative} for W(kind).  A2, E6: the whole group.  E8: products of reflections
    in two sets of mutually orthogonal roots (Carter) and random words, until 112 keys appear."""
    cache = TMP / f"classes{kind}.pkl"
    if cache.exists():
        return pickle.loads(cache.read_bytes())
    n = RANK[kind]
    simple = [reflection(kind, np.eye(n, dtype=np.int64)[i]) for i in range(n)]
    found = {}
    if kind in "26":
        e = np.eye(n, dtype=np.int64)
        seen, todo = {e.tobytes()}, [e]
        while todo:
            x = todo.pop()
            found.setdefault(fine(kind, x), x)
            for s in simple:
                y = x @ s
                if y.tobytes() not in seen:
                    seen.add(y.tobytes())
                    todo.append(y)
        assert len(seen) == {"2": 6, "6": 51840}[kind]
    else:
        rng = np.random.default_rng(8)
        r = np.round(al.roots(kind)).astype(np.int64)
        g = al.cartan(kind)
        gr = r @ g @ r.T

        def orth_set(size):
            pool, out = np.arange(len(r)), []
            while len(out) < size and len(pool):
                i = int(pool[rng.integers(len(pool))])
                out.append(i)
                pool = pool[gr[i, pool] == 0]
            return out

        tries = 0
        while len(found) < 112:
            tries += 1
            assert tries < 400000, len(found)
            x = np.eye(n, dtype=np.int64)
            if tries % 3:
                for i in orth_set(rng.integers(0, 9)) + orth_set(rng.integers(0, 9)):
                    x = x @ reflection(kind, r[i])
            else:
                for i in rng.integers(0, n, rng.integers(1, 60)):
                    x = x @ simple[i]
            found.setdefault(fine(kind, x), x)
        print("W(E8): 112 separated classes after", tries, "samples", flush=True)
    TMP.mkdir(exist_ok=True)
    cache.write_bytes(pickle.dumps(found))
    return found


def nvec(exps, sign=1):
    e1, e2, e3, e6 = exps
    if sign == -1:
        e1, e2, e3, e6 = e2, e1, e6, e3
    return (e1, e6, e3, e2, e3, e6)


def order_of(n):
    o = 1
    for t in range(1, 6):
        if n[t]:
            o = o * (6 // gcd(6, t)) // gcd(o, 6 // gcd(6, t))
    return o


def lift(n, c):
    """Eigenvalue multiplicities of the cycle of length c whose c-th power has multiplicities n."""
    return tuple(sum(n[th] for th in range(6) if (c * t - th) % 6 == 0) for t in range(6))


_OPT = {}


def options(kind):
    """Cycles available for one kind: (c, sign, class index, N of the cycle); and the representatives."""
    if kind in _OPT:
        return _OPT[kind]
    reps, opts = [], []
    for key, u in sorted(weyl_classes(kind).items(), key=lambda kv: kv[0]):
        ex = cyclo_exps(key[0])
        if ex is None:
            continue
        reps.append(u)
        for sign in (1, -1) if kind != "8" else (1,):
            n = nvec(ex, sign)
            for c in (1, 2, 3, 6):
                if 6 % (c * order_of(n)) == 0:
                    opts.append((c, sign, len(reps) - 1, lift(n, c)))
    _OPT[kind] = (opts, reps)
    return _OPT[kind]


def shape(n, extra=0):
    """(m1, m2, m3, m6) of the multiplicities N, with `extra` more eigenvalues 1."""
    e1, e6, e3, e2 = n[0] + extra, n[1], n[2], n[3]
    assert n[4] == e3 and n[5] == e6
    return (e1 - e2 - e3 + e6, e2 - e6, e3 - e6, e6)


def shape_name(s):
    return " ".join(f"{d}^{m}" for d, m in zip((1, 2, 3, 6), s, strict=True) if m) or "1^0"


# ---------------------------------------------------------------------- step A: no code
def kind_table(kind, nb, target=None):
    """{(N, htype): number of class assignments} over the ways to put nb blocks in cycles.
    htype = sorted tuple of (kind, c, sign).  With target, the assignments themselves are listed."""
    opts, _ = options(kind)
    out, full = Counter(), []

    def go(i, left, n, ht, asg):
        if left == 0:
            out[(n, tuple(sorted(ht)))] += 1
            if target is not None:
                full.append((n, tuple(asg)))
            return
        for j in range(i, len(opts)):
            c, sign, cl, nn = opts[j]
            if c <= left:
                go(
                    j,
                    left - c,
                    tuple(a + b for a, b in zip(n, nn, strict=True)),
                    [*ht, (kind, c, sign)],
                    [*asg, (kind, c, sign, cl)],
                )

    go(0, nb, (0,) * 6, [], [])
    return (out, full) if target is not None else out


def lattice_types():
    """(D, kinds, m) for the lattice types of the family that have a code (origin_551d_family.json)."""
    rows = json.loads((DATA / "origin_551d_family.json").read_text())["rows"]
    return [(r["D"], r["blocks"], r["m"]) for r in rows if r["codes"]]


def step_a(kinds):
    """{N on L: {htype: assignments}} for one lattice type."""
    tabs = [kind_table(k, kinds.count(k)) for k in "862" if k in kinds]
    acc = {((0,) * 6, ()): 1}
    for t in tabs:
        new = Counter()
        for (n1, h1), c1 in acc.items():
            for (n2, h2), c2 in t.items():
                new[(tuple(a + b for a, b in zip(n1, n2, strict=True)), h1 + h2)] += c1 * c2
        acc = new
    res = {}
    for (n, h), c in acc.items():
        res.setdefault(n, {})[h] = c
    return res


# ---------------------------------------------------------------------- step B: invariant codes
def signed_perm(kinds, htype):
    """One signed permutation (pi, s) of the glue coordinates (E6 and A2 blocks) of the given type."""
    coords = [k for k in kinds if k != "8"]
    pi, s, used = list(range(len(coords))), [1] * len(coords), 0
    start = {"6": 0, "2": coords.count("6")}
    nxt = dict(start)
    for kind, c, sign in htype:
        if kind == "8":
            continue
        idx = list(range(nxt[kind], nxt[kind] + c))
        nxt[kind] += c
        used += c
        for a, b in zip(idx, idx[1:] + idx[:1], strict=True):
            pi[a] = b
        s[idx[-1]] = sign
    assert used == len(coords)
    return pi, s


def act(words, pi, s):
    im = np.zeros_like(words)
    im[..., pi] = words * np.array(s) % 3
    return im


def allowed(words, k6):
    t = al.norms3(words, k6)
    return (t == 0) | ((t % 3 == 0) & (t > 3))


def invariant_codes(kinds, m, htype, cap=20000, want=1, tries=200):
    """Cached on disk (a result with at least `want` codes or an exhaustive one is reused)."""
    TMP.mkdir(exist_ok=True)
    f = TMP / "codes.pkl"
    cache = pickle.loads(f.read_bytes()) if f.exists() else {}
    key = (kinds, m, tuple(htype))
    if key in cache and (len(cache[key][0]) >= want or cache[key][1] == "exhaustive"):
        return cache[key][0][:want], cache[key][1]
    res = _invariant_codes(kinds, m, htype, cap, want, tries)
    cache = pickle.loads(f.read_bytes()) if f.exists() else {}
    cache[key] = res
    f.write_bytes(pickle.dumps(cache))
    return res


def _invariant_codes(kinds, m, htype, cap, want, tries, most=30000):
    """Self-orthogonal codes without roots, invariant under the signed permutation, with the quotient of
    A2^m.  Returns (codes, how): 'exhaustive' (all codes, or none exists), 'stopped at the number
    wanted', or 'capped' (search cut: an empty list is then no proof).  Codes are sums of cyclic
    modules; with more than `most` candidate generators a seeded sample of them is used."""
    k6, k2 = kinds.count("6"), kinds.count("2")
    n = k6 + k2
    if (n - m) % 2 or n < m:
        return [], "exhaustive"
    dim = (n - m) // 2
    if dim == 0:
        c = np.zeros((0, n), int)
        return ([c] if og.quotient_ok(c, k6, k2, m) else []), "exhaustive"
    pi, s = signed_perm(kinds, htype)
    words = np.array(list(itertools.product((0, 1, 2), repeat=n)), dtype=np.int8)
    first = words[np.arange(len(words)), (words > 0).argmax(1)]
    words = words[(first == 1) & allowed(words, k6) & words.any(1)]
    ok, im = np.ones(len(words), bool), words
    for _ in range(5):  # prefilter: v + h^j v and v - h^j v must be allowed
        im = act(im, pi, s)
        ok &= allowed(im, k6) & allowed((words + im) % 3, k6) & allowed((words - im) % 3, k6)
    words = words[ok]
    sampled = len(words) > most
    if sampled:
        words = words[np.random.default_rng(5).choice(len(words), most, replace=False)]
    mods, keys = [], set()
    for v in words:
        orb, x = [v.astype(int)], v.astype(int)
        for _ in range(5):
            x = act(x, pi, s)
            orb.append(x)
        sp = np.unique(al.span3(orb), axis=0)
        if len(sp) > 3**dim or not allowed(sp, k6).all():
            continue
        key = sp.tobytes()
        if key not in keys:
            keys.add(key)
            mods.append(sp)
    mods.sort(key=len)
    out, seen, steps = [], set(), [0]

    def add(a, b):
        return np.unique((a[:, None, :] + b[None, :, :]).reshape(-1, n) % 3, axis=0)

    def finish(code):
        key = code.tobytes()
        if key in seen:
            return
        seen.add(key)
        gens = []
        for w in code:  # a basis
            if len(np.unique(al.span3([*gens, w]), axis=0)) == 3 ** (len(gens) + 1):
                gens.append(w)
        g = np.array(gens, int)
        if og.quotient_ok(g, k6, k2, m):
            out.append(g)

    class Done(Exception):
        pass

    def go(code, i):
        if len(code) == 3**dim:
            finish(code)
            if len(out) >= want:
                raise Done
            return
        for j in range(i, len(mods)):
            steps[0] += 1
            if steps[0] > cap:
                raise OverflowError
            new = add(code, mods[j])
            if len(new) == len(code) or len(new) > 3**dim or not allowed(new, k6).all():
                continue
            go(new, j + 1)

    how = "capped" if sampled else "exhaustive"
    try:
        go(np.zeros((1, n), int), 0)
    except Done:
        how = "stopped at the number wanted"
    except OverflowError:
        how = "capped"
        rng = np.random.default_rng(3)
        for _ in range(tries):
            code = np.zeros((1, n), int)
            for j in rng.permutation(len(mods))[:150]:
                new = add(code, mods[j])
                if len(new) > len(code) and len(new) <= 3**dim and allowed(new, k6).all():
                    code = new
                if len(code) == 3**dim:
                    break
            if len(code) == 3**dim:
                finish(code)
                if len(out) >= want:
                    break
    return out, how


# ---------------------------------------------------------------------- explicit lattices
def det_fr(a):
    a = [[Fr(x) for x in r] for r in a]
    n, d = len(a), Fr(1)
    for c in range(n):
        p = next((i for i in range(c, n) if a[i][c]), None)
        if p is None:
            return Fr(0)
        if p != c:
            a[c], a[p], d = a[p], a[c], -d
        d *= a[c][c]
        for i in range(c + 1, n):
            f = a[i][c] / a[c][c]
            if f:
                a[i] = [x - f * y for x, y in zip(a[i], a[c], strict=True)]
    return d


class Model:
    """L (kinds, code) with g given by cycles (kind, c, sign, class).  Vectors: 3 x simple-root
    coordinates (integers); inner products: 9 x the value."""

    def __init__(self, kinds, code, asg):
        self.kinds = kinds
        self.off = np.cumsum([0] + [RANK[k] for k in kinds])
        self.rank = int(self.off[-1])
        self.gram = np.zeros((self.rank, self.rank), np.int64)
        for i, k in enumerate(kinds):
            sl = slice(self.off[i], self.off[i + 1])
            self.gram[sl, sl] = al.cartan(k)
        self.g = np.zeros((self.rank, self.rank), np.int64)
        nxt = {k: kinds.index(k) for k in set(kinds)}
        self.cycles = []
        for kind, c, sign, cl in sorted(asg, key=lambda x: x[:3]):  # the order of signed_perm
            idx = list(range(nxt[kind], nxt[kind] + c))
            nxt[kind] += c
            u = sign * options(kind)[1][cl]
            for a, b in zip(idx, idx[1:] + idx[:1], strict=True):
                blk = u if a == idx[-1] else np.eye(RANK[kind], dtype=np.int64)
                self.g[self.off[a] : self.off[a + 1], self.off[b] : self.off[b + 1]] = blk
            self.cycles.append((kind, c, sign, cl, idx))
        ncol = sum(k != "8" for k in kinds)
        self.code = np.array(code, int).reshape(-1, ncol) if ncol else np.zeros((0, 0), int)
        glue = []
        cols = [i for i, k in enumerate(kinds) if k != "8"]
        for w in self.code:
            v = np.zeros(self.rank)
            for i, x in zip(cols, w, strict=True):
                v[self.off[i] : self.off[i + 1]] = int(x) * al.GEN[kinds[i]]
            glue.append(np.round(3 * v).astype(np.int64))
        self.basis = al.lattice_basis(np.vstack([3 * np.eye(self.rank, dtype=np.int64), *glue]))
        assert len(self.basis) == self.rank
        binv = np.linalg.inv(self.basis.astype(float))
        img = self.basis @ self.g @ binv
        assert np.abs(img - np.round(img)).max() < 1e-7, "g does not keep the lattice"
        p, self.proj6 = (
            np.eye(self.rank, dtype=np.int64),
            np.zeros((self.rank, self.rank), np.int64),
        )
        for _ in range(6):
            self.proj6 += p
            p = p @ self.g
        assert np.array_equal(p, np.eye(self.rank, dtype=np.int64)), "g^6 is not 1"
        ker = al.kernel(self.basis @ (self.g - np.eye(self.rank, dtype=np.int64)))
        self.fixed = ker.reshape(-1, self.rank) @ self.basis
        if len(self.fixed):
            self.coinv = al.kernel(self.basis @ self.gram @ self.fixed.T) @ self.basis
        else:
            self.coinv = self.basis

    def ip(self, x, y):
        return x @ self.gram @ np.asarray(y).T

    def gram_of(self, b):
        return [[Fr(int(x), 9) for x in r] for r in self.ip(b, b)] if len(b) else []

    def block_roots(self):
        out, org = [], []
        for ci, (kind, _c, _s, _cl, idx) in enumerate(self.cycles):
            r = 3 * np.round(al.roots(kind)).astype(np.int64)
            for i in idx:
                z = np.zeros((len(r), self.rank), np.int64)
                z[:, self.off[i] : self.off[i + 1]] = r
                out.append(z)
                org += [ci] * len(r)
        return np.vstack(out), np.array(org)

    def word(self, v):
        """Glue word of a lattice vector (3 x coordinates)."""
        out = []
        for i, k in enumerate(self.kinds):
            if k == "8":
                continue
            x = v[self.off[i] : self.off[i + 1]]
            cl = next(
                c for c in range(3) if not ((x - np.round(3 * c * al.GEN[k]).astype(int)) % 3).any()
            )
            out.append(cl)
        return tuple(out)

    def report(self, frames=True):
        r, org = self.block_roots()
        p = r @ self.proj6  # 6 x 3 x the projection
        nrm = np.einsum("ni,ij,nj->n", p, self.gram, p)  # 36 x 9 x the norm
        levels = Counter()
        proj = {}
        for k in (1, 2, 3, 6):
            sel = nrm == 36 * 9 * 2 // k
            if sel.any():
                u, first = np.unique(p[sel], axis=0, return_index=True)
                proj[k] = (u, org[sel][first])
                levels[k] = len(u)
        fx = self.gram_of(self.fixed)
        cg = self.gram_of(self.coinv)
        res = {
            "fixed lattice: rank": len(self.fixed),
            "fixed lattice: det": str(det_fr(fx)) if fx else "1",
            "fixed lattice: roots of L in it": int((nrm == 36 * 9 * 2).sum()),
            "coinvariant lattice: rank": len(self.coinv),
            "coinvariant lattice: det": str(det_fr(cg)) if cg else "1",
            "coinvariant lattice: roots": int((nrm == 0).sum()),
            "projected roots by level (number)": {str(k): v for k, v in sorted(levels.items())},
            "other projected norms": sorted(
                {
                    str(Fr(int(x), 324))
                    for x in nrm.tolist()
                    if x and (648 % x or 648 // x not in (1, 2, 3, 6))
                }
            ),
        }
        if frames:
            res["frames"] = {str(k): self.frames(k, proj) for k in proj}
            f2 = res["frames"].get("2")
            res["charge structure of 551d-origin survives"] = bool(
                f2
                and f2[
                    "outside SU(5), glue word not zero, colour and weak from two exchanged pairs"
                ]
            )
        return res

    def frames(self, k, proj):
        """Frames with colour and weak at the same level k and F^2 = 2k.  Stored vectors p are
        18 x the projected root, so inner products are 324 x the value; F is 3 x F."""
        p, org = proj[k]
        gp = self.ip(p, p)
        out = {
            "F with a frame": 0,
            "outside SU(5)": 0,
            "outside SU(5), glue word not zero": 0,
            "outside SU(5), glue word not zero, colour and weak from two exchanged pairs": 0,
        }
        pairs = np.argwhere(gp == -324 // k)
        if not len(pairs) or len(self.fixed) < 4:
            return out
        fg = np.array([[float(x) for x in r] for r in self.gram_of(self.fixed)])
        try:
            co = al.short(fg, [np.zeros(len(fg))], 2 * k + 1e-6)[0]
        except AssertionError:
            out["note"] = "too many vectors of norm 2k in the fixed lattice: not enumerated"
            return out
        f = np.round(co).astype(np.int64) @ self.fixed
        f = f[np.einsum("ni,ij,nj->n", f, self.gram, f) == 9 * 2 * k]
        if not len(f):
            return out
        fp = self.ip(f, p)  # 54 x F . p
        inside = {tuple(x) for x in (k * p).tolist()}  # 18 x k x projected root
        seen = set()
        for a, b in pairs:
            ws = np.nonzero((gp[a] == 0) & (gp[b] == 0))[0]
            for fi in np.nonzero((fp[:, a] == 54) & (fp[:, b] == 0))[0]:
                for w in ws[fp[fi, ws] == 54]:
                    key = int(fi)
                    exch = (
                        self.cycles[org[a]][1] == 2
                        and self.cycles[org[w]][1] == 2
                        and org[a] == org[b]
                        and org[a] != org[w]
                    )
                    if (key, exch) in seen:
                        continue
                    seen.add((key, exch))
                    ins = tuple((6 * f[fi]).tolist()) in inside
                    wd = self.word(f[fi])
                    if (key, None) not in seen:
                        seen.add((key, None))
                        out["F with a frame"] += 1
                        out["outside SU(5)"] += not ins
                        out["outside SU(5), glue word not zero"] += (not ins) and any(wd)
                    if exch and not ins and any(wd):
                        out[
                            "outside SU(5), glue word not zero, colour and weak from two exchanged pairs"
                        ] += 1
                        out.setdefault(
                            "example",
                            {
                                "word of F": wd,
                                "cycle of colour": int(org[a]),
                                "cycle of weak": int(org[w]),
                            },
                        )
        return out


# ---------------------------------------------------------------------- commands
def cmd_classes():
    for kind in "268":
        cl = weyl_classes(kind)
        opts, reps = options(kind)
        polys = {k[0] for k in cl}
        print(
            f"W({NAME[kind]}): {len(cl)} classes separated, {len(polys)} characteristic polynomials,"
            f" {len(reps)} classes of order dividing 6, {len(opts)} cycles available"
        )


def cmd_shapes(out, max_n=8):
    res = []
    for d, kinds, m in lattice_types():
        tab = step_a(kinds)
        hts = sorted({h for v in tab.values() for h in v})
        exist = {}
        f = TMP / "codes.pkl"
        cache = pickle.loads(f.read_bytes()) if f.exists() else {}
        for h in hts:
            if sum(k != "8" for k in kinds) > int(max_n) and not (
                (kinds, m, h) in cache or (kinds, m, tuple(sorted(h))) in cache
            ):
                exist[h] = (False, "not searched")  # long codes: only the types searched by sixa
                continue
            hs = tuple(sorted(h))  # the key used by sixa
            hit = cache.get((kinds, m, h)) or cache.get((kinds, m, hs))
            if hit:  # as searched before, capped searches included
                exist[h] = (bool(hit[0]), hit[1])
                continue
            codes, how = invariant_codes(kinds, m, h)
            exist[h] = (bool(codes), how)
        row = {"D": d, "blocks": kinds, "rank": 26 - d}
        for label, flt in (
            ("no code (step A)", lambda h: True),
            ("with a code (step B)", lambda h, exist=exist: exist[h][0]),
        ):
            shapes = {}
            for n, hs in tab.items():
                if order_of(n) == 6 and any(flt(h) for h in hs):
                    shapes[shape(n, d - 2)] = n
            row[label] = {
                "shapes of order 6": len(shapes),
                "cycle shapes (all m_d >= 0)": sorted(shape_name(s) for s in shapes if min(s) >= 0),
                "(F) no fixed vector in L": sorted(
                    shape_name(s) for s, n in shapes.items() if n[0] == 0
                ),
                "(M) m1 = D - 2": sorted(shape_name(s) for s in shapes if s[0] == d - 2),
                "(M) and cycle shape": sorted(
                    shape_name(s) for s in shapes if s[0] == d - 2 and min(s) >= 0
                ),
                "6A": (2, 2, 2, 2) in shapes,
                "all shapes": sorted(shape_name(s) for s in shapes),
                "multiplicities N[t] on the 24": {
                    shape_name(s): [n[0] + d - 2, *n[1:]] for s, n in shapes.items()
                },
            }
        row["signed permutations (types)"] = len(hts)
        row["of them keeping some code"] = sum(v[0] for v in exist.values())
        row["of them not found with the search capped"] = sum(
            (not v[0]) and v[1] == "capped" for v in exist.values()
        )
        row["of them not searched"] = sum(v[1] == "not searched" for v in exist.values())
        row["types"] = [
            {"type": [list(x) for x in h], "code": exist[h][0], "search": exist[h][1]} for h in hts
        ]
        res.append(row)
        print(
            d,
            kinds,
            "| types",
            len(hts),
            "with code",
            row["of them keeping some code"],
            "capped",
            row["of them not found with the search capped"],
            "not searched",
            row["of them not searched"],
            "| shapes A/B",
            row["no code (step A)"]["shapes of order 6"],
            row["with a code (step B)"]["shapes of order 6"],
            "| 6A",
            row["no code (step A)"]["6A"],
            row["with a code (step B)"]["6A"],
            "| F",
            len(row["with a code (step B)"]["(F) no fixed vector in L"]),
            "| M+cycle",
            row["with a code (step B)"]["(M) and cycle shape"],
            flush=True,
        )
    Path(out).write_text(json.dumps(res, indent=1) + "\n", encoding="utf8")


def sixa_assignments(kinds, d):
    """Every distribution of the blocks in cycles whose shape on the 24 directions is 6A."""
    target = tuple(a - b for a, b in zip(SIXA, (d - 2, 0, 0, 0, 0, 0), strict=True))
    tabs = [kind_table(k, kinds.count(k), target)[1] for k in "862" if k in kinds]
    out = []
    for combo in itertools.product(*tabs):
        n = tuple(sum(c[0][t] for c in combo) for t in range(6))
        if n == target:
            out.append(tuple(x for c in combo for x in c[1]))
    return out


def cmd_sixa(out, per=4):
    res = []
    for d, kinds, m in lattice_types():
        asgs = sixa_assignments(kinds, d)
        by_h = {}
        for a in asgs:
            by_h.setdefault(tuple(sorted((k, c, s) for k, c, s, _ in a)), []).append(a)
        row = {
            "D": d,
            "blocks": kinds,
            "distributions with the 6A polynomial (no code)": len(asgs),
            "signed permutations they need": len(by_h),
            "realisations": [],
        }
        for h, lst in sorted(by_h.items()):
            codes, how = invariant_codes(kinds, m, h, cap=40000, want=per)
            ent = {
                "type": [list(x) for x in h],
                "pure permutation of blocks": all(s == 1 for _, _, s in h),
                "codes found": len(codes),
                "search": how,
                "distributions": len(lst),
                "models": [],
            }
            for code in codes:
                for a in lst:
                    mod = Model(kinds, code, a)
                    rep = mod.report()
                    rep["code"] = code.tolist()
                    rep["cycles (kind, length, sign, class)"] = [list(x) for x in a]
                    rep["g is the block permutation itself"] = all(
                        np.array_equal(sg * options(k)[1][cl], np.eye(RANK[k], dtype=np.int64))
                        for k, _c, sg, cl in a
                    )
                    ent["models"].append(rep)
            row["realisations"].append(ent)
        nm = sum(len(e["models"]) for e in row["realisations"])
        surv = sum(
            mo["charge structure of 551d-origin survives"]
            for e in row["realisations"]
            for mo in e["models"]
        )
        row["models built"], row["models where the charge structure survives"] = nm, surv
        res.append(row)
        print(
            d,
            kinds,
            "| distributions",
            len(asgs),
            "| types",
            len(by_h),
            "with code",
            sum(bool(e["codes found"]) for e in row["realisations"]),
            "| models",
            nm,
            "| survive",
            surv,
            flush=True,
        )
        Path(out).write_text(json.dumps(res, indent=1) + "\n", encoding="utf8")


def left_energy(n24, j):
    """Vacuum energy of the 24 left bosons in the sector twisted by g^j."""
    return -1 + sum(Fr(n24[t]) * Fr(j * t % 6, 6) * (1 - Fr(j * t % 6, 6)) for t in range(6)) / 4


def matches(n24, m):
    """(left, strict, loose).  left: n_j E_L(g^j) is an integer for j = 1, 2, 3 (n_j the order of g^j);
    this is the condition seen from the right Ramond sector, whose vacuum energy is 0 for any
    rotation, so it does not depend on the right twist or on D.  strict: right rotations
    (k_1..k_m)/6 with sum k even (the rotation has order 6 on the spinors); loose: all of them (the
    odd ones come with (-1)^F)."""
    left = all(((6 // gcd(6, j)) * left_energy(n24, j)).denominator == 1 for j in (1, 2, 3))
    ks = list(itertools.combinations_with_replacement(range(4), m))
    return left, [k for k in ks if sum(k) % 2 == 0], ks


def cmd_match(src, out):
    rows = json.loads(Path(src).read_text())
    res = []
    for r in rows:
        d, m = r["D"], (10 - r["D"]) // 2
        tab = r["with a code (step B)"]["multiplicities N[t] on the 24"]
        left = {k: matches(v, m)[0] for k, v in tab.items()}
        _, strict, loose = matches((24, 0, 0, 0, 0, 0), m)
        row = {
            "D": d,
            "blocks": r["blocks"],
            "shapes of order 6 with a code": len(tab),
            "left vacua level matched in g, g^2, g^3": sum(left.values()),
            "of them cycle shapes": sorted(k for k, v in left.items() if v and "-" not in k),
            "twisted vacuum -1/6 (P1) and level matched": sorted(
                k for k, v in tab.items() if left[k] and left_energy(v, 1) == Fr(-1, 6)
            ),
            "6A present": "1^2 2^2 3^2 6^2" in tab,
            "right rotations with even sum (number, with the trivial one)": len(strict),
            "right rotations in all": len(loose),
        }
        res.append(row)
        print(row, flush=True)
    Path(out).write_text(json.dumps(res, indent=1) + "\n", encoding="utf8")


def cmd_compact(src, out):
    """Small version of the output of sixa: counts for each lattice type and, for each signed
    permutation, the distinct readings of its models (one example each)."""
    res = []
    for r in json.loads(Path(src).read_text()):
        models = [(e, mo) for e in r["realisations"] for mo in e["models"]]
        row = {k: v for k, v in r.items() if k != "realisations"}
        row["signed permutations with a code"] = sum(
            bool(e["codes found"]) for e in r["realisations"]
        )
        row["none found, search capped"] = sum(
            (not e["codes found"]) and e["search"] == "capped" for e in r["realisations"]
        )
        row["models where g is the block permutation itself"] = sum(
            mo["g is the block permutation itself"] for _, mo in models
        )
        row["models whose coinvariant lattice has no roots"] = sum(
            mo["coinvariant lattice: roots"] == 0 for _, mo in models
        )
        for k in ("1", "2", "3", "6"):
            fr = [mo["frames"].get(k, {}) for _, mo in models]
            row[f"level {k}: models with a frame / outside SU(5) / with a glue word"] = [
                sum(bool(f.get("F with a frame")) for f in fr),
                sum(bool(f.get("outside SU(5)")) for f in fr),
                sum(bool(f.get("outside SU(5), glue word not zero")) for f in fr),
            ]
        row["types"] = []
        for e in r["realisations"]:
            seen = {}
            for mo in e["models"]:
                key = json.dumps(
                    [mo[k] for k in mo if k.startswith(("fixed", "coinv", "proj", "g is"))]
                    + [bool(f.get("outside SU(5)")) for f in mo["frames"].values()]
                )
                seen.setdefault(key, mo)
            ent = {k: v for k, v in e.items() if k != "models"}
            ent["distinct readings"] = len(seen)
            pure = [mo for mo in seen.values() if mo["g is the block permutation itself"]]
            ent["examples"] = pure or list(seen.values())[:1]
            row["types"].append(ent)
        res.append(row)
    Path(out).write_text(json.dumps(res, indent=1) + "\n", encoding="utf8")


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "classes":
        cmd_classes()
    elif cmd == "shapes":
        cmd_shapes(*sys.argv[2:4])
    elif cmd == "sixa":
        cmd_sixa(sys.argv[2])
    elif cmd == "compact":
        cmd_compact(sys.argv[2], sys.argv[3])
    elif cmd == "match":
        cmd_match(sys.argv[2], sys.argv[3])
