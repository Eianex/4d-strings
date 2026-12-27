# ruff: noqa: E501
"""Own selection rules and term lists for one content (task e62f-set). Input: e62f_set_labels.py. No other program of the repository is imported.

A term is allowed if   S  sectors add up to (0 mod 6, 0 mod 3);   G  charges orthogonal to colour and weak add up to zero;
R  sum r_B = -(6, 6, 6) - 6 m, m_i >= 0;   P  the invariant right momenta are cancelled by m_i roots (n1, n2, n3 copies of a1, a2, -a1-a2, n1 + n2 + n3 = m_i):
plane 3 fixes n1, n2, n3, planes 1 and 2 only x1 + x2;   N  no field in an odd theta sector: the parts reversed by the involution cancel up to one sign per field.
T  (with AMP.pkl RULE.json of e62f_set_halfphase.py) matrix entries only: no term that the half turn W -> -W maps to itself with the wrong phase.
Supports are bit masks over the list `v` of neutral fields that the Z3 leaves invariant.
"""

import ctypes
import itertools
import json
import math
import os
import pickle
import sys
import threading
import time
from fractions import Fraction

import numpy as np
import sm_exchange as sx

# Standard Model types (colour labels, weak label, 6 Y); any other type is named by its four numbers
NAME = {(0, 1, 1, 1): "Q", (1, 0, 1, -1): "Qb", (1, 0, 0, -4): "u", (0, 1, 0, 4): "ub", (1, 0, 0, 2): "d", (0, 1, 0, -2): "db", (0, 0, 1, -3): "L", (0, 0, 1, 3): "H", (0, 0, 0, 6): "e", (0, 0, 0, -6): "eb", (0, 0, 0, 0): "1"}


def tname(t):
    return NAME.get(tuple(t)) or "T{},{},{},{}".format(*t)


def bar(n):
    """Name of the conjugate type."""
    t = next((k for k, v in NAME.items() if v == n), None) or tuple(int(x) for x in n[1:].split(","))
    return tname((t[1], t[0], t[2], -t[3]))


def memory():
    """Private bytes of this process in MB."""
    if not hasattr(ctypes, "windll"):
        import resource
        return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024

    class C(ctypes.Structure):
        _fields_ = [("cb", ctypes.c_ulong), ("pf", ctypes.c_ulong), *((x, ctypes.c_size_t) for x in "abcdefgh")]
    c = C()
    c.cb = ctypes.sizeof(c)
    k = ctypes.WinDLL("kernel32")
    k.GetCurrentProcess.restype = ctypes.c_void_p
    ctypes.WinDLL("psapi").GetProcessMemoryInfo(ctypes.c_void_p(k.GetCurrentProcess()), ctypes.byref(c), c.cb)
    return c.g / 2**20  # private bytes (PagefileUsage)


def guard(top=None):
    top = top or int(os.environ.get("E62F_MB", "195"))
    def look():
        while True:
            if memory() > top:
                print("STOP: memory above", top, "MB", flush=True)
                os._exit(3)
            time.sleep(0.2)
    threading.Thread(target=look, daemon=True).start()


class Content:
    def __init__(self, path, char):
        with open(path, "rb") as h:
            d = pickle.load(h)
        self.d, self.char = d, d["chars"][char]
        self.comp = [(i, h) for i, m in enumerate(d["mult"]) for h in range(len(m["high"]))]
        self.at = {c: j for j, c in enumerate(self.comp)}
        self.name = [f"{i}.{h}" for i, h in self.comp]
        self.type = [tname(t) for m in d["mult"] for t in m["types"]]
        self.phase, self.mod = self.char["field"], int(self.char.get("order", 3))  # order of the discrete symmetry
        g, sm = np.rint(d["gram"]).astype(np.int64), np.array(d["sm"], dtype=np.int64)
        q = self.q = np.array([m["high"][h] for m in d["mult"] for h in range(len(m["high"]))], dtype=np.int64)
        # part orthogonal to colour and weak isospin, times 6: subtract the projection with the inverse Cartan matrix
        l1, l2, l3 = (2 * (q @ g @ s) // int(s @ g @ s) for s in sm)
        self.p = 6 * q - 2 * np.outer(2 * l1 + l2, sm[0]) - 2 * np.outer(l1 + 2 * l2, sm[1]) - 3 * np.outer(l3, sm[2])
        assert not (self.p @ g @ sm.T).any()
        # broken vectors with Standard Model charge (each eats a chiral multiplet): the same projection of the roots, one per multiplet
        self.eaten = []
        for r in np.array(d["roots"], dtype=np.int64):
            lr = [int(2 * (r @ g @ s) // int(s @ g @ s)) for s in sm]
            p6 = 6 * r - 2 * (2 * lr[0] + lr[1]) * sm[0] - 2 * (lr[0] + 2 * lr[1]) * sm[1] - 3 * lr[2] * sm[2]
            if min(lr) >= 0 and p6.any() and (any(lr) or abs(float(r @ d["gram"] @ np.array(d["y"], float))) > 1e-6):
                self.eaten.append(p6)
        lab = lambda k: np.array([d["mult"][i][k] for i, _ in self.comp], dtype=np.int64)  # noqa: E731
        self.g, self.r, self.pr = lab("g"), lab("rB"), lab("PR")
        self.odd = [d["mult"][i]["odd"][h] for i, h in self.comp]
        # the odd labels depend on the component of a Standard Model multiplet: {weight: labels} for every weight q - (roots of colour and weak) that the engine lists
        steps = [i * sm[0] + j * sm[1] + k * sm[2] for i in range(3) for j in range(3) for k in range(3)]
        self.legs = []
        for j, (i, _) in enumerate(self.comp):
            every = d["mult"][i].get("odd of every weight")
            self.legs.append(None if every is None or self.type[j] == "1" else {w: every[w] for z in steps if (w := tuple((q[j] - z).tolist())) in every})
        self.v = [j for j in range(len(self.comp)) if self.type[j] == "1" and self.phase[j] == 0]
        self.of = {c: k for k, c in enumerate(self.v)}
        self.mult = np.array([self.comp[j][0] for j in self.v])
        self.key = np.random.default_rng(11).integers(-(2**62), 2**62, 22, dtype=np.int64)
        with np.errstate(over="ignore"):
            self.h = self.p @ self.key
        self.skip, self.no, self.slot, self.large, self.group, self.rows = 0, 0, {}, {}, {}, {}
        self.tab, self.rise, self.inv, self.yes = {}, {}, {}, {}
        s = np.concatenate([np.zeros((0, 22)), *(f["simple"] for f in d["factors"])]).astype(np.int64)
        self.hidden = np.rint(2 * (q @ g @ s.T) / np.einsum("ni,ij,nj->n", s, g, s)).astype(np.int64)  # Dynkin labels        # D = 0: sum |v|^2 q = -trace (12 q would be needed for whole numbers; done in the certificate)
        self.dq, self.dt = self.q[self.v].astype(float) / d["U"], -np.array(d["trace"], float) / d["U"]

    # ------------------------------------------------------------ rules of one term
    def allowed(self, f):
        """f: positions of the fields, with repetitions."""
        f = list(f)
        if self.g[f, 0].sum() % 6 or self.g[f, 1].sum() % 3 or self.p[f].sum(0).any():
            return False
        m = -self.r[f].sum(0) - 6
        if (m < 0).any() or (m % 6).any():
            return False
        return self.right(m // 6, self.pr[f].sum(0)) and self.sign(f, m // 6)

    def right(self, m, x):
        ur = self.d["UR"]
        if (x[4:] % ur).any():
            return False
        a, b = -int(x[4]) // ur, -int(x[5]) // ur  # (n1 - n3, n2 - n3)
        n3 = int(m[2]) - a - b
        if n3 % 3 or n3 < 0 or a + n3 // 3 < 0 or b + n3 // 3 < 0:
            return False
        for i in (0, 1):
            s = int(x[2 * i] + x[2 * i + 1])  # n1 + n2 - 2 n3 = m - 3 n3
            if s % ur or (int(m[i]) - s // ur) % 3 or not 0 <= (int(m[i]) - s // ur) // 3 <= m[i]:
                return False
        return True

    def sign(self, f, m):
        if any(self.g[i, 0] % 2 for i in f):
            return True
        ch = [i for i in f if self.legs[i] is not None]
        if not ch:
            return self.cancel([self.odd[i] for i in f], m)
        # charged fields: every choice of components whose charges add up to zero with the rest (the highest weights alone are wrong when the involution moves the roots
        # of colour or weak isospin: found in 0D0A9B9832EE and 0EF54B38C4FD, not in E62FC0CF2572)
        rest = [i for i in f if self.legs[i] is None]
        goal = -self.q[rest].sum(0) if rest else np.zeros(22, np.int64)
        for ws in itertools.product(*(self.legs[i] for i in ch)):
            if (np.sum(ws, 0) == goal).all() and self.cancel([*(self.odd[i] for i in rest), *(self.legs[i][w] for i, w in zip(ch, ws, strict=True))], m):
                return True
        return False

    def cancel(self, odd, m):
        """ODD: for each field the list of its possible odd labels. Is there a choice of labels and signs whose sum vanishes outside the right planes 1 and 2 and can be
        cancelled there by the m roots? The fields are split in two halves and the two sets of sums are matched (the plain set of all sums does not fit in memory when
        many fields have several labels)."""
        # (x1 - x2) / 2 of m roots: with n1 - n2 = t, t runs over -m..m; n1, n2 >= 0, n1 + n2 <= m
        half = self.d["UR"] // 2
        odd = sorted((o for o in odd if any(map(any, o))), key=len)

        def sums(part):
            pos = {(0,) * 28}
            for opts in part:
                pos = {tuple(a + s * b for a, b in zip(p, o, strict=True)) for o in opts for p in pos for s in (1, -1)}
            return pos

        one, two = sums(odd[::2]), {}
        for p in sums(odd[1::2]):
            two.setdefault((*p[:22], *p[26:]), set()).add(p[22:26])
        for p in one:
            for q in two.get(tuple(-x for x in (*p[:22], *p[26:])), ()):
                z = [x + y for x, y in zip(p[22:26], q, strict=True)]
                if all(z[2 * k] == -z[2 * k + 1] and z[2 * k] % half == 0 and abs(z[2 * k] // half) <= m[k] for k in (0, 1)):
                    return True
        return False

    # ------------------------------------------------------------ all terms fields x vevs
    def table(self, k):
        """(sorted hash, rows of k vevs in increasing order, all label sums) for k <= 4."""
        if k not in self.tab:
            n = len(self.v)
            t = np.fromiter(itertools.chain.from_iterable(itertools.combinations_with_replacement(range(n), k)), np.int8).reshape(-1, k) if k else np.zeros((1, 0), np.int8)
            h = np.zeros(len(t), np.int64)
            with np.errstate(over="ignore"):
                for c in range(k):
                    h += self.h[self.v][t[:, c]]
            o = np.argsort(h, kind="stable")
            self.tab[k] = h[o], t[o]
        return self.tab[k]

    def terms(self, f, k):
        """All products of k vevs that go with the fields f (positions): rows of indices into v."""
        f = list(f)
        with np.errstate(over="ignore"):
            goal = -self.h[f].sum() if f else np.int64(0)
        a = min(4, k)
        h, t = self.table(a)
        found = []
        if k <= 4:
            lo, hi = np.searchsorted(h, goal), np.searchsorted(h, goal, "right")
            found = [t[lo:hi]]
        else:
            hb, tb = self.table(k - 4)
            for s in range(0, len(hb), 1 << 17):
                with np.errstate(over="ignore"):
                    z = goal - hb[s : s + (1 << 17)]
                lo, hi = np.searchsorted(h, z), np.searchsorted(h, z, "right")
                n = hi - lo
                i = np.repeat(np.arange(len(z)), n)
                if not len(i):
                    continue
                j = np.arange(len(i)) - np.repeat(np.cumsum(n) - n, n) + np.repeat(lo, n)
                x, y = tb[s + i], t[j]
                ok = x[:, -1] <= y[:, 0]
                found.append(np.c_[x[ok], y[ok]])
        rows = np.concatenate(found) if found else np.zeros((0, k), np.int8)
        if not len(rows):
            return rows
        v = np.array(self.v)
        s = lambda a: a[f].sum(0) + a[v][rows].sum(1) if k else a[f].sum(0)[None]  # noqa: E731
        g, r = s(self.g), s(self.r)
        m = -r - 6
        ok = (g[:, 0] % 6 == 0) & (g[:, 1] % 3 == 0) & (m >= 0).all(1) & (m % 6 == 0).all(1)
        out = [row for row in rows[ok] if self.allowed([*f, *v[row]]) and self.exists([*f, *v[row]])]
        return np.array(out, np.int8).reshape(len(out), k)

    # ------------------------------------------------------------ hidden invariant tensors
    def raising(self, i):
        """Raising matrices of all simple hidden roots on multiplet i: x_a -> sum_b E[a, b] x_b."""
        if i not in self.rise:
            fac, lab = self.d["factors"], self.d["mult"][i]["hid"]
            e = [f["irreps"][x][1] for f, x in zip(fac, lab, strict=True)]
            dims, out = [len(f["irreps"][x][0]) for f, x in zip(fac, lab, strict=True)], []
            for k, ms in enumerate(e):
                for m in ms:
                    z = np.eye(1)
                    for j, n in enumerate(dims):
                        z = np.kron(z, m if j == k else np.eye(n))
                    out.append(z)
            self.rise[i] = out
        return self.rise[i]

    def tensor(self, f):
        """Hidden invariants of the multiplets of the term f: (component monomials, basis of invariant coefficient vectors)."""
        ids = tuple(sorted(self.comp[j][0] for j in f))
        if ids in self.inv:
            return self.inv[ids]
        big = [i for i in ids if len(self.d["mult"][i]["high"]) > 1]
        one = [(i, 0) for i in ids if len(self.d["mult"][i]["high"]) == 1]
        base = sum((self.hidden[self.at[c]] for c in one), np.zeros(self.hidden.shape[1], np.int64))
        part = {(): base}
        for i in big:  # component monomials as sorted tuples, with their weight
            part = {tuple(sorted((*m, (i, h)))): w + self.hidden[self.at[i, h]] for m, w in part.items() for h in range(len(self.d["mult"][i]["high"]))}
        mono = sorted(m for m, w in part.items() if not w.any())
        if not big:
            out = ([()], np.ones((1, 1)))
        elif not mono:
            out = ([], np.zeros((0, 0)))
        else:
            n = len(self.raising(big[0]))
            rows = {}
            for c, m in enumerate(mono):
                for a in set(m):
                    k, rest = m.count(a), list(m)
                    rest.remove(a)
                    for r in range(n):
                        for b, z in enumerate(self.raising(a[0])[r][a[1]]):
                            if z:
                                key = r, tuple(sorted((*rest, (a[0], b))))
                                rows.setdefault(key, {})
                                rows[key][c] = rows[key].get(c, 0) + k * z
            a = np.zeros((len(mono), len(mono)))  # (matrix)^T (matrix)
            for z in rows.values():
                c, y = np.array(list(z)), np.array(list(z.values()))
                a[np.ix_(c, c)] += np.outer(y, y)
            s, vec = np.linalg.eigh(a)
            assert not ((s > 1e-9) & (s < 1e-5)).any()
            out = mono, vec[:, s < 1e-9].T
        if len(self.inv) > 3000:
            self.inv.clear()
        self.inv[ids] = out
        return out

    def slots(self, k, labs):
        """Invariants of factor k in the ordered product of irreps LABS: {component tuple: row}, basis (columns)."""
        key = k, labs
        if key not in self.slot:
            irr = [self.d["factors"][k]["irreps"][x] for x in labs]
            part = {(): 0 * np.array(irr[0][0][0][0])}
            for w, _ in irr:
                part = {(*m, a): v + np.array(w[a][0]) for m, v in part.items() for a in range(len(w))}
            mono = {m: i for i, m in enumerate(m for m, v in part.items() if not np.any(np.abs(v) > 1e-9))}
            del part
            a = np.zeros((len(mono), len(mono)))
            for r in range(len(irr[0][1])):
                rows = {}
                for m, c in mono.items():
                    for j, (_, e) in enumerate(irr):
                        for b in np.flatnonzero(e[r][m[j]]):
                            rows.setdefault((*m[:j], int(b), *m[j + 1 :]), []).append((c, e[r][m[j], b]))
                for z in rows.values():
                    c = np.array([x[0] for x in z])
                    np.add.at(a, np.ix_(c, c), np.outer(y := np.array([x[1] for x in z]), y))
            s, v = np.linalg.eigh(a) if len(a) else (np.zeros(0), a)
            assert not ((s > 1e-9) & (s < 1e-5)).any()
            if sum(len(z[0]) for z in self.slot.values()) > 15000:
                self.slot.clear()
            self.slot[key] = mono, exact(v[:, s < 1e-9], a)
        return self.slot[key]

    def row(self, k, labs, m):
        """Coefficients of the component monomial m (one component per leg) in a fixed list of invariants of factor k in the ordered product LABS; None if it has none.

        With doublets of SU(2), or triplets and antitriplets of SU(3), only: the classical spanning set, products of the elementary invariants (two doublets; a triplet with an
        antitriplet; three triplets; three antitriplets) over every way of grouping the legs. Each elementary one comes from `slots`, so the conventions are those of the
        irreps. Nothing is stored that grows with the number of legs squared (the kernel of `slots` did not fit in memory for ten legs). Other irreps: `slots`."""
        rank = len(self.d["factors"][k]["simple"])
        legs = [i for i, x in enumerate(labs) if any(x)]
        if rank > 2 or any(sorted(labs[i]) != [0] * (rank - 1) + [1] for i in legs) or len(legs) < 4:
            mono, b = self.slots(k, labs)
            return b[mono[m]] if m in mono else None
        key = k, tuple(labs[i] for i in legs)
        if key not in self.group:
            self.group[key] = list(groupings([labs[i] for i in legs], rank))
        st = self.group[key]
        if not st:
            return None
        memo = k, key[1], tuple(m[i] for i in legs)
        if memo not in self.rows:
            if len(self.rows) > 200000:
                self.rows.clear()
            out = np.ones(len(st))
            for n, groups in enumerate(st):
                for g in groups:
                    mono, b = self.slots(k, tuple(labs[legs[i]] for i in g))
                    x = mono.get(tuple(m[legs[i]] for i in g))
                    if x is None:
                        out[n] = 0
                        break
                    out[n] *= b[x, 0] / 12  # `exact` gives twelve times the reduced invariant
            self.rows[memo] = out
        return self.rows[memo]

    def product(self, f):
        """exists() for large products."""
        t = self.vector(f)
        return t is not None and bool(np.abs(t).max(initial=0) > 1e-9)

    def moved(self, f):
        """Two legs of F with the same colour and weak labels: their exchange also acts on the Standard Model part (sm_exchange.py)."""
        return sx.matters([self.smlab(j) for j in f if self.type[j] != "1"])

    def smlab(self, j):
        i, h = self.comp[j]
        return tuple(int(x) for x in self.d["mult"][i]["types"][h][:3])

    def exchanged(self, f):
        """`vector` when the colour and weak indices move with the hidden ones: sum over the orders of equal multiplets of (hidden part) x sm_exchange.rho, over the hidden invariants
        times the Standard Model invariants of the legs in the order of F. None if it vanishes by weight or the legs have no Standard Model invariant."""
        f, d = [int(j) for j in f], self.d["mult"]
        leg = [k for k, j in enumerate(f) if sx.charged(self.smlab(j))]
        slot = sorted((k for k, j in enumerate(f) if k in leg or len(d[self.comp[j][0]]["high"]) > 1), key=lambda k: (self.comp[f[k]], k))
        lab, fac, same = tuple(self.smlab(f[k]) for k in leg), self.d["factors"], 1
        ind = {k: tuple(int(y) for y in np.unravel_index(self.comp[f[k]][1], [len(z["irreps"][x][0]) for z, x in zip(fac, d[self.comp[f[k]][0]]["hid"], strict=True)])) for k in slot}
        runs = []
        for _, g in itertools.groupby(slot, key=lambda k: self.comp[f[k]][0]):
            g = list(g)
            if g[0] in leg:
                runs.append(list(itertools.permutations(g)))
                for _, e in itertools.groupby(g, key=lambda k: f[k]):
                    same *= math.factorial(len(list(e)))
            else:  # neutral copies: the distinct orders
                runs.append([tuple(next(k for k in g if ind[k] == x) for x in z) for z in arrange([ind[k] for k in g])])
        tot = 0
        for perm in itertools.product(*runs):
            o, t = [k for r in perm for k in r], np.ones(1)
            sm = sx.rho(lab, tuple(leg.index(k) for k in o if k in leg))
            if not sm.size:
                return None
            hid = [k for k in o if len(d[self.comp[f[k]][0]]["high"]) > 1]
            for q in range(len(fac)) if hid else ():
                r = self.row(q, tuple(d[self.comp[f[k]][0]]["hid"][q] for k in hid), tuple(ind[k][q] for k in hid))
                if r is None:
                    return None
                t = np.outer(t, r).ravel()
            tot = tot + np.outer(t, sm).ravel()
        return tot / same

    def vector(self, f, whole=False):
        """Coefficient of the component monomial f in a fixed (perhaps redundant) list of hidden invariants of its multiplets: invariants factor by factor, summed over exchanges of
        equal multiplets (with their colour and weak indices, `exchanged`). None if it vanishes by weight."""
        if self.moved(f):
            tot = self.exchanged(f)
            return (tot, 1) if whole and tot is not None else tot
        big = sorted(self.comp[j] for j in f if len(self.d["mult"][self.comp[j][0]]["high"]) > 1)
        if not big:
            return (np.ones(1), 1) if whole else np.ones(1)
        fac = self.d["factors"]
        lab = [self.d["mult"][i]["hid"] for i, _ in big]
        ind = [tuple(int(y) for y in np.unravel_index(h, [len(fac[k]["irreps"][x][0]) for k, x in enumerate(z)])) for (_, h), z in zip(big, lab, strict=True)]
        runs = [list(g) for _, g in itertools.groupby(range(len(big)), key=lambda j: big[j][0])]
        tot = 0
        for perm in itertools.product(*(arrange([ind[j] for j in r]) for r in runs)):
            o, t = [j for r in perm for j in r], np.ones(1)
            for k in range(len(fac)):
                r = self.row(k, tuple(z[k] for z in lab), tuple(int(j[k]) for j in o))
                if r is None:
                    return None
                t = np.outer(t, r).ravel()
            tot = tot + t
        return (tot, 1) if whole else tot

    def exists(self, f):
        """Does some hidden invariant contain this component monomial?"""
        ch = [self.comp[j][0] for j in f if self.type[j] != "1" and sx.charged(self.smlab(j))]
        if not sx.OLD and len(set(ch)) < len(ch):  # copies of one charged multiplet: the colour and weak indices move with the hidden ones
            key = "exchange", tuple(sorted(self.comp[j] for j in f if self.type[j] != "1" or len(self.d["mult"][self.comp[j][0]]["high"]) > 1))
            if key not in self.large:
                self.large[key] = self.product(f)
            return self.large[key]
        big = tuple(sorted(self.comp[j] for j in f if len(self.d["mult"][self.comp[j][0]]["high"]) > 1))
        if not big:
            return True
        ids = tuple(sorted(i for i, _ in big))
        if np.prod([float(len(self.d["mult"][i]["high"])) for i in ids]) > int(os.environ.get("ALLORDERS_DENSE", "3000")):
            self.skip += 1
            if big not in self.large:
                self.large[big] = self.product(f)
                self.no += not self.large[big]
            return self.large[big]
        if ids not in self.yes:
            mono, b = self.tensor([self.at[c] for c in big])
            self.inv.clear()
            self.yes[ids] = {m for m, x in zip(mono, np.abs(b).max(0, initial=0), strict=True) if x > 1e-9}
            if sum(map(len, self.yes.values())) > 100000:
                self.yes = {ids: self.yes[ids]}
        return big in self.yes[ids]

    def masks(self, rows):
        out = np.zeros(len(rows), np.uint64)
        for c in range(rows.shape[1]):
            out |= np.uint64(1) << rows[:, c].astype(np.uint64)
        return out


def share(c, f):
    """Which legs sit in one multiplet, and in which component: part of the label of an entry, because the exchange decides what is allowed."""
    m = [c.comp[i][0] for i in f]
    return () if sx.OLD else tuple((k, c.comp[i]) for k, i in enumerate(f) if m.count(m[k]) > 1)


def groupings(labs, rank):
    """Every way of splitting the legs in elementary invariants: pairs of doublets (rank 1); triplet with antitriplet, three triplets, three antitriplets (rank 2)."""
    if not labs:
        yield ()
        return
    rest = range(1, len(labs))
    for j in rest:
        if rank == 1 or labs[j] != labs[0]:
            left = [i for i in rest if i != j]
            for g in groupings([labs[i] for i in left], rank):
                yield ((0, j), *(tuple(left[i] for i in x) for x in g))
    if rank == 2:
        same = [i for i in rest if labs[i] == labs[0]]
        for a, b in itertools.combinations(same, 2):
            left = [i for i in rest if i not in (a, b)]
            for g in groupings([labs[i] for i in left], rank):
                yield ((0, a, b), *(tuple(left[i] for i in x) for x in g))


def arrange(z):
    """The distinct orders of a list with repetitions."""
    if len(z) < 2:
        yield tuple(z)
        return
    for i, x in enumerate(z):
        if x not in z[:i]:
            for r in arrange(z[:i] + z[i + 1 :]):
                yield (x, *r)


def exact(v, a):
    """The same space of invariants with whole numbers: reduced echelon form, rounded and checked in A v = 0."""
    v, row = v.T.copy(), 0
    for c in range(v.shape[1]):
        if row == len(v):
            break
        k = row + int(np.abs(v[row:, c]).argmax())
        if abs(v[k, c]) < 1e-7:
            continue
        v[[row, k]] = v[[k, row]]
        v[row] /= v[row, c]
        o = np.arange(len(v)) != row
        v[o] -= np.outer(v[o, c], v[row])
        row += 1
    w = np.rint(12 * v)
    assert row == len(v) and np.abs(12 * v - w).max(initial=0) < 1e-6 and not (np.rint(a) @ w.T).any()
    return w.T


def minimal(m):
    """Distinct masks that contain no other one."""
    m = np.unique(m)
    m = m[np.argsort(np.bitwise_count(m), kind="stable")]
    keep = []
    while len(m):
        keep.append(m[0])
        m = m[(m & m[0]) != m[0]]
    return np.array(keep, np.uint64)


class Half:
    """The half turn W -> -W: it forbids a term that it maps to itself with a phase other than that of W."""

    def __init__(self, c, amp, rule):
        with open(amp, "rb") as h:
            d = pickle.load(h)
        with open(rule, encoding="utf8") as h:
            r = json.load(h)
        self.q = np.array([f[1] for f in d["f"]], dtype=np.int64)
        lab = lambda i: (d["f"][i][0], tuple(int(x) for x in d["f"][i][5]))  # noqa: E731
        at = {(*lab(i), tuple(self.q[i].tolist())): i for i in range(len(self.q))}
        self.st = [r["states"][n][0] for n in c.name]
        sm = np.array(c.d["sm"], dtype=np.int64)
        steps = [i * sm[0] + j * sm[1] + k * sm[2] for i in range(3) for j in range(3) for k in range(2)]
        self.legs = [[i for z in steps if (i := at.get((*lab(s), tuple((self.q[s] - z).tolist())))) is not None] for s in self.st]
        vs = [self.st[j] for j in c.v]
        back = {x: i for i, x in enumerate(vs)}
        self.v, self.acts = vs, []
        for a in {(tuple(a["image"]), tuple(a["phase"]), a["W"]) for a in r["actions"]}:
            ph = [Fraction(x) for x in a[1]]
            den = np.lcm.reduce([x.denominator for x in ph] + [Fraction(a[2]).denominator])
            self.acts.append((a[0], [int(x * den) for x in ph], int(Fraction(a[2]) * den), int(den), np.array([back.get(a[0][x], -1) for x in vs]), np.array([int(ph[x] * den) for x in vs])))

    def sign(self, f, row):
        """For each action: phase of the fields f if they are mapped to themselves, else None. ROW: the vevs of one term."""
        goal = -self.q[[self.v[i] for i in row]].sum(0) if len(row) else 0 * self.q[0]
        s = next(s for s in itertools.product(*(self.legs[j] for j in f)) if (self.q[list(s)].sum(0) == goal).all())
        return tuple(sum(a[1][x] for x in s) % a[3] if sorted(a[0][x] for x in s) == sorted(s) else None for a in self.acts)

    def keep(self, sig, rows):
        ok = np.ones(len(rows), bool)
        for x, (_, _, w, den, img, ph) in zip(sig, self.acts, strict=True):
            if x is not None:
                same = (np.sort(img[rows], 1) == np.sort(rows, 1)).all(1)
                ok &= ~(same & ((x + ph[rows].sum(1) - w) % den != 0))
        return rows[ok]


def pairs(st):
    """(rows, columns) of every mass block: (H, L), (Qb, Q), (ub, u), (db, d), (eb, e), then the other types with their conjugates (a real type with itself)."""
    out = [(a, b) for a, b in (("H", "L"), ("Qb", "Q"), ("ub", "u"), ("db", "d"), ("eb", "e")) if a in st and b in st]
    for t in sorted(st):
        if t.startswith("T") and bar(t) in st and t >= bar(t):
            out.append((bar(t), t))
    return out


def build(path, char, out, kmass=8, kyuk=8, deg=8, amp=None, rule=None):
    """Terms of W (rows) and minimal supports of every entry of the mass and Yukawa matrices."""
    guard()
    c = Content(path, char)
    half = Half(c, amp, rule) if amp else None
    t0 = time.time()
    st = {}
    for j, t in enumerate(c.type):
        if t != "1":
            st.setdefault(t, []).append(j)
    data = {"orders": [kmass, kyuk, deg], "char": char, "v": np.array(c.v), "st": st}
    w = [c.terms((), k) for k in range(2, deg + 1)]
    data["W"] = w
    print("char", char, "fields", len(c.v), "W terms by degree", [len(x) for x in w], f"{time.time() - t0:.0f} s {memory():.0f} MB", flush=True)
    todo, ph, mod = {}, c.char["phases"], c.mod
    for a, b in pairs(st):  # every pair of conjugate types whose phases allow a mass term
        for x, y in itertools.product(st[a], st[b]):
            if (c.phase[x] + c.phase[y]) % mod == 0:
                todo[x, y] = kmass
    top = [f for f in itertools.product(st.get("Q", []), st.get("u", []), st.get("H", [])) if [c.phase[i] for i in f] == [ph["Q"], ph["u"], ph["Hu"]]]
    if not any(len(c.terms(f, 0)) for f in top) and os.environ.get("ALLORDERS_NOTOP") != "1":  # no cubic top with the light phases: nothing else is computed (ALLORDERS_NOTOP=1: go on, task wide2-chosen)
        print("char", char, "fields", len(c.v), "no cubic top with the light phases", flush=True)
        with open(out, "wb") as h:
            pickle.dump({"orders": [kmass, kyuk, deg], "char": char, "v": np.array(c.v), "st": st, "W": [], "no cubic top": True}, h)
        return
    for a, b, h, k in (("Q", "u", "H", "Hu"), ("Q", "d", "L", "Hd"), ("L", "e", "L", "Hd")):  # Yukawas of the light phases only
        for x, y, z in itertools.product(st.get(a, []), st.get(b, []), st.get(h, [])):
            if c.phase[x] == ph[a] and c.phase[y] == ph[b] and c.phase[z] == ph[k]:
                todo[x, y, z] = kyuk
    ent, bylab, first, done, cut = {}, {}, {}, {}, 0
    for f, top in todo.items():
        if sum(c.phase[i] for i in f) % mod:
            continue
        lab = (*c.p[list(f)].sum(0), *(c.g[list(f)].sum(0) % (6, 3)), *c.r[list(f)].sum(0), *c.pr[list(f)].sum(0), all(c.g[i, 0] % 2 == 0 for i in f), top, tuple(sorted(c.d["mult"][c.comp[i][0]]["hid"] for i in f if any(map(any, c.d["mult"][c.comp[i][0]]["hid"])))), () if any(c.g[i, 0] % 2 for i in f) else f, share(c, f))
        if lab not in bylab:
            bylab[lab] = [c.terms(f, k) for k in range(top + 1)]
        rows = bylab[lab]
        sig = half.sign(f, next(r for r in rows if len(r))[0]) if half and any(map(len, rows)) else ()
        if any(x is not None for x in sig):
            n = sum(map(len, rows))
            rows = [half.keep(sig, r) if len(r) else r for r in rows]
            cut += n - sum(map(len, rows))
        else:
            sig = ()
        if (lab, sig) not in done:
            ms = [c.masks(r) for r in rows if len(r)]
            done[lab, sig] = (minimal(np.concatenate(ms)) if ms else np.zeros(0, np.uint64)), next((k for k, r in enumerate(rows) if len(r)), None)
        ent[f], first[f] = done[lab, sig]
    data["entries"], data["first"] = ent, first
    data["half turn"], data["phase"], data["name"] = cut if half else None, c.phase, c.name
    print("  terms forbidden by the half turn", cut if half else None, "| large products", c.skip, "without invariant", c.no, "entries", len(ent), "not empty", sum(len(x) > 0 for x in ent.values()), "supports", sum(map(len, ent.values())), f"{time.time() - t0:.0f} s {memory():.0f} MB", flush=True)
    with open(out, "wb") as h:
        pickle.dump(data, h)


if __name__ == "__main__":
    build(sys.argv[1], int(sys.argv[2]), sys.argv[3], *map(int, sys.argv[4:7]), *sys.argv[7:])
