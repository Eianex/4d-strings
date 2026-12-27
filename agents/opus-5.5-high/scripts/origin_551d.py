r"""Where the hypercharge 5/3 at level 2 of 551D40AD725A comes from (task 551d-origin).

Exact lattice arithmetic: every vector is stored as 6 x its simple-root coordinates (integers) and
every inner product as 36 x its value.  Nothing here recomputes a spectrum.

A left lattice is a sum of blocks E8, E6, A2 ('8', '6', '2') glued by a ternary code; nu is an
involution: swaps of equal blocks, possibly with the diagram automorphism (sign -1).  I is the
fixed lattice of nu.  A frame is (a, b, w, F): a, b, w projections of norm 1 of roots (level 2),
a.b = -1/2, w orthogonal to both, F in I with F^2 = 4, a.F = w.F = 1, b.F = 0.  Then
y = F - (4a + 2b)/3 - w and k_Y = 2 y^2 = 10/3.  "Inside SU(5)": F = r + nu r for a root r.

  frame KEY   the stored frame of one model of data/a2cubed_wide.json, block by block
              (KEY = a content key, or caseN for the first stored model of case N)
  census      the same reading for the 400 stored models
  resolve     the minimal weights of E6 seen from A2^3 inside E6
  family OUT  for m = 0..4 compact right planes (D = 10, 8, 6, 4, 2): lattices of the rule,
              involutions, frames outside SU(5) and their mechanism
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE frame KEY | census | resolve | family
"""

import itertools
import json
import sys
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import a2cubed_lattices as al
import numpy as np

DATA = Path(__file__).resolve().parent.parent / "data"
RANK = {"8": 8, "6": 6, "2": 2}
NAME = {"8": "E8", "6": "E6", "2": "A2"}


def pts(kind, bound):
    """(6 x coordinates, class) of the weight-lattice vectors of norm <= bound."""
    x, c = al.points(kind, al.grid(bound))
    x6 = np.round(6 * x).astype(np.int64)
    assert np.abs(6 * x - x6).max() < 1e-6
    g = al.cartan(kind)
    n = np.einsum("ni,ij,nj->n", x6, g, x6)
    ok = n <= 36 * bound
    return x6[ok], c[ok], n[ok]


class G:
    """Glued lattice with an involution; no condition on rank or discriminant."""

    def __init__(self, kinds, code, perm, sign):
        self.kinds, self.perm, self.sign = kinds, list(perm), list(sign)
        self.code = np.array(code, int).reshape(-1, len(kinds))
        self.off = np.cumsum([0] + [RANK[k] for k in kinds])
        self.rank = int(self.off[-1])
        self.gram = np.zeros((self.rank, self.rank), np.int64)
        self.nu = np.zeros((self.rank, self.rank), np.int64)
        for i, k in enumerate(kinds):
            s = slice(self.off[i], self.off[i + 1])
            self.gram[s, s] = al.cartan(k)
            fl = range(RANK[k]) if sign[i] == 1 else al.FLIP[k]
            for x, y in enumerate(fl):
                self.nu[self.off[i] + x, self.off[perm[i]] + y] = 1
        assert np.array_equal(self.nu @ self.nu, np.eye(self.rank, dtype=np.int64))
        self.words = al.span3(self.code) if len(self.code) else np.zeros((1, len(kinds)), int)
        self.wset = {tuple(w) for w in self.words.tolist()}
        self._two = None

    def ip(self, x, y):
        return x @ self.gram @ np.asarray(y).T  # 36 x the inner product

    def put(self, i, x6):
        z = np.zeros((len(x6), self.rank), np.int64)
        z[:, self.off[i] : self.off[i + 1]] = x6
        return z

    def image_word(self, w):
        im = [0] * len(w)
        for i, x in enumerate(w):
            im[self.perm[i]] = self.sign[i] * int(x) % 3
        return tuple(im)

    def level2(self):
        """Projections of norm 1 of block roots r with r.nu(r) = 0: rows (6 x vector), origin."""
        if self._two is None:
            self._two = self._level2()
        return self._two

    def _level2(self):
        out, org = [], []
        for i, k in enumerate(self.kinds):
            j = self.perm[i]
            if j < i or (j == i and self.sign[i] == 1):
                continue
            x, c, n = pts(k, 2.0)
            r = self.put(i, x[(c == 0) & (n == 72)])
            p = r + r @ self.nu  # 6 x (r + nu r) / 2 = (6 r + 6 nu r) / 2; r is stored as 6 r
            ok = np.einsum("ni,ij,nj->n", p, self.gram, p) == 4 * 36  # p = 2 x (6 P r)
            p = p[ok] // 2
            assert np.array_equal(2 * p, (r + r @ self.nu)[ok])
            p = np.unique(p, axis=0)
            out.append(p)
            org += [(i, j)] * len(p)
        if not out:
            return np.zeros((0, self.rank), np.int64), []
        return np.vstack(out), org

    def f_vectors(self, norm=4):
        """F in I (6 x coordinates) with F^2 = norm."""
        orbs = sorted({tuple(sorted({i, self.perm[i]})) for i in range(len(self.kinds))})
        res = []
        for w in self.words:
            if self.image_word(w) != tuple(int(x) for x in w):
                continue
            acc, nrm = np.zeros((1, self.rank), np.int64), np.zeros(1, np.int64)
            for orb in orbs:
                i, k = orb[0], self.kinds[orb[0]]
                if len(orb) == 2:
                    x, c, n = pts(k, norm / 2)
                    z = self.put(i, x[c == w[i]])
                    z = z + z @ self.nu
                else:
                    x, c, n = pts(k, norm)
                    z = self.put(i, x[c == w[i]])
                    z = z[(z @ self.nu == z).all(1)]
                n = np.einsum("ni,ij,nj->n", z, self.gram, z)
                a = np.repeat(np.arange(len(acc)), len(z))
                b = np.tile(np.arange(len(z)), len(acc))
                tot = nrm[a] + n[b]
                ok = tot <= 36 * norm
                acc, nrm = acc[a[ok]] + z[b[ok]], tot[ok]
                assert len(acc) < 3e6, "too many"
            res.append(acc[nrm == 36 * norm])
        return np.unique(np.vstack(res), axis=0)

    def frames(self, norm=4):
        """Counts of F with a frame outside and inside SU(5), and one frame for each F outside."""
        two, org = self.level2()
        if not len(two):
            return {"level-2 roots": 0, "F outside": 0, "F inside": 0}, []
        fs = self.f_vectors(norm)
        keys = {tuple(x) for x in (2 * two).tolist()}
        ip = self.ip(two, two)
        inside, hits = 0, []
        for f in fs:
            t = self.ip(two, f)
            one, zero = np.flatnonzero(t == 36), np.flatnonzero(t == 0)
            hit = None
            for i in one:
                bs, ws = zero[ip[i, zero] == -18], one[ip[i, one] == 0]
                if len(bs) and len(ws):
                    j, k = np.nonzero(ip[np.ix_(bs, ws)] == 0)
                    if len(j):
                        hit = (two[i], two[bs[j[0]]], two[ws[k[0]]], f)
                        break
            if hit is None:
                continue
            if tuple(f.tolist()) in keys:
                inside += 1
            else:
                hits.append(hit)
        cnt = {"level-2 roots": len(two), "F": len(fs), "F outside": len(hits), "F inside": inside}
        return cnt, hits

    # ------------------------------------------------------------------ reading a frame
    def cls(self, i, x6):
        """Glue class of the part of a vector in block i (or None if it is not a weight)."""
        k = self.kinds[i]
        v = np.array(x6[self.off[i] : self.off[i + 1]], np.int64)
        for c in range(1 if k == "8" else 3):
            d = v - np.round(6 * c * al.GEN[k]).astype(np.int64)
            if not (d % 6).any():
                return c
        return None

    def norm(self, x6, blocks=None):
        m = np.zeros(self.rank, np.int64)
        for i in range(len(self.kinds)) if blocks is None else blocks:
            m[self.off[i] : self.off[i + 1]] = 1
        v = np.array(x6, np.int64) * m
        return Fr(int(v @ self.gram @ v), 36)

    def origin(self, p6):
        """Blocks (i, j) and kind of nu on them for a projected root p = (r + nu r) / 2."""
        two, org = self.level2()
        k = next((n for n, x in enumerate(two) if np.array_equal(x, p6)), None)
        if k is None:
            return None
        i, j = org[k]
        return {
            "blocks": [i, j],
            "kind": NAME[self.kinds[i]],
            "nu": "swap" if i != j else "diagram automorphism of one block",
            "with flip": self.sign[i] == -1,
        }

    def read(self, a, b, w, f):
        """The five points of the criterion for a frame given as 6 x coordinates."""
        a, b, w, f = (np.array(x, np.int64) for x in (a, b, w, f))
        y3 = 3 * f - (4 * a + 2 * b) - 3 * w  # 3 y, still 6 x coordinates: 18 y
        n = len(self.kinds)
        orbs = sorted({tuple(sorted({i, self.perm[i]})) for i in range(n)})
        word = [self.cls(i, f) for i in range(n)]
        parts = []
        for orb in orbs:
            fn = self.norm(f, orb)
            yn = self.norm(y3, orb) / 9
            if fn == 0 and yn == 0:
                continue
            i = orb[0]
            mini = {"2": Fr(2, 3), "6": Fr(4, 3), "8": Fr(2)}[self.kinds[i]]
            parts.append(
                {
                    "blocks": list(orb),
                    "kind": NAME[self.kinds[i]],
                    "nu": "swap" if len(orb) == 2 else ("flip" if self.sign[i] < 0 else "fixed"),
                    "class of F": [word[i] for i in orb],
                    "F^2": str(fn),
                    "F is a minimal weight in each block": all(
                        self.norm(f, [i]) == mini and word[i] for i in orb
                    ),
                    "y^2": str(yn),
                }
            )
        oa, ob, ow = self.origin(a), self.origin(b), self.origin(w)
        in_l = None not in word and tuple(word) in self.wset
        fixed = bool((f @ self.nu == f).all())
        col = set(oa["blocks"]) if oa else set()
        weak = set(ow["blocks"]) if ow else set()
        ysplit = {"colour": Fr(0), "weak": Fr(0), "rest": Fr(0)}
        for p in parts:  # a pair that carries colour and weak together counts as the weak pair
            s = set(p["blocks"])
            key = "weak" if s & weak else ("colour" if s & col else "rest")
            ysplit[key] += Fr(p["y^2"])
        # X bosons: block roots with colour, weak charge and hypercharge +-5/6 (r.y, y = y3 / 3)
        x_roots = both = 0
        for i, k in enumerate(self.kinds):
            x, c, nn = pts(k, 2.0)
            r = self.put(i, x[(c == 0) & (nn == 72)])
            ca = (self.ip(r, a) != 0) | (self.ip(r, b) != 0)
            cw = ca & (self.ip(r, w) != 0)
            both += int(cw.sum())
            x_roots += int((cw & (np.abs(self.ip(r, y3)) == 90)).sum())  # 36 x 3 x 5/6
        swap = [o is not None and o["nu"] == "swap" for o in (oa, ob, ow)]
        p2 = all(
            p["F is a minimal weight in each block"]
            for p in parts
            if p["nu"] == "swap" and Fr(p["F^2"])
        ) and any(p["nu"] == "swap" and Fr(p["F^2"]) for p in parts)
        rest = [p for p in parts if p["nu"] != "swap" and Fr(p["F^2"])]
        p3 = bool(rest) and all(
            p["F is a minimal weight in each block"] and p["nu"] == "fixed" for p in rest
        )
        p4 = (ysplit["colour"], ysplit["weak"], ysplit["rest"]) == (0, Fr(1, 3), Fr(4, 3))
        return {
            "norms a, b, w, F": [str(self.norm(x)) for x in (a, b, w, f)],
            "a.b, a.F, b.F, w.F, a.w, b.w": [
                str(Fr(int(self.ip(x, z)), 36))
                for x, z in ((a, b), (a, f), (b, f), (w, f), (a, w), (b, w))
            ],
            "origin of a, b, w": [oa, ob, ow],
            "smallest 3/2 x norm of a non-zero glue word (3 would be a root)": int(
                min(
                    (
                        2 * sum(1 for x, k in zip(wd, self.kinds, strict=True) if x and k == "6")
                        + sum(1 for x, k in zip(wd, self.kinds, strict=True) if x and k == "2")
                        for wd in self.words
                        if any(wd)
                    ),
                    default=0,
                )
            ),
            "word of F": word,
            "F in L": in_l,
            "F fixed by nu": fixed,
            "weight of the word of F": sum(1 for x in word if x),
            "F by orbit of blocks": parts,
            "y^2 (colour pair, weak pair, rest)": [str(v) for v in ysplit.values()],
            "y^2": str(self.norm(y3) / 9),
            "k_Y / k_2": str(self.norm(y3) / 9),  # k_Y = 2 y^2, k_2 = 2
            "F = r + nu r for a root r": tuple(f.tolist())
            in {tuple(x) for x in (2 * self.level2()[0]).tolist()},
            "block roots with colour and weak charge": both,
            "of them with hypercharge 5/6 (X bosons)": x_roots,
            "points 1-5": [all(swap), p2, p3, p4, in_l and fixed and x_roots == 0],
            "three E6 blocks with a word of weight 3": [p["kind"] for p in parts if Fr(p["F^2"])]
            == ["E6", "E6"]
            and sum(1 for x in word if x) == 3,
        }


def stored(key=None):
    d = json.loads((DATA / "a2cubed_wide.json").read_text(encoding="utf8"))
    lats = {k: G(v["blocks"], v["code"], v["perm"], v["sign"]) for k, v in d["cases"].items()}
    for m in d["models"]:
        if key is None or m["key"] == key or (key.startswith("case") and m["case"] == key[4:]):
            fr = [np.array(x, np.int64) for x in m["432 frame a, b, w, F"]]
            assert all(not (x % 72).any() for x in fr)
            yield m, lats[m["case"]], [x // 72 for x in fr]


def frame(key):
    for m, lat, fr in stored(key):
        res = {
            "key": m["key"],
            "rank in the stored order": m["rank"],
            "case": m["case"],
            "blocks": [NAME[k] for k in lat.kinds],
            "code": lat.code.tolist(),
            "perm": lat.perm,
            "sign": lat.sign,
            "gauge group [roots/level/short roots]": m["gauge group [roots/level/short roots]"],
            **lat.read(*fr),
        }
        print(json.dumps(res, indent=1))
        return res
    raise KeyError(key)


def census():
    tab, per_case = Counter(), {}
    for m, lat, fr in stored():
        r = lat.read(*fr)
        sig = (
            tuple(r["points 1-5"]),
            r["weight of the word of F"],
            tuple(sorted((p["kind"], p["nu"], p["F^2"]) for p in r["F by orbit of blocks"])),
            tuple(o["nu"] + " " + o["kind"] if o else "?" for o in r["origin of a, b, w"][::2]),
        )
        tab[sig] += 1
        per_case.setdefault(m["case"], Counter())[tuple(r["points 1-5"])] += 1
        assert r["k_Y / k_2"] == "5/3", m["key"]
    rows = [
        {
            "points 1-5": list(k[0]),
            "weight of the word of F": k[1],
            "F by orbit (kind, nu, F^2)": [list(x) for x in k[2]],
            "origin of colour, weak": list(k[3]),
            "models": v,
        }
        for k, v in sorted(tab.items(), key=lambda t: -t[1])
    ]
    res = {
        "models": sum(tab.values()),
        "all five points": sum(v for k, v in tab.items() if all(k[0])),
        "points 1-3": sum(v for k, v in tab.items() if all(k[0][:3])),
        "by case (points 1-5: models)": {
            c: {str(list(k)): v for k, v in t.items()} for c, t in sorted(per_case.items())
        },
        "patterns": rows,
    }
    print(json.dumps(res, indent=1))
    return res


def resolve():
    """Minimal weights of E6 (norm 4/3) projected on the three planes of A2^3 inside E6
    (simple roots 1, 3 / 5, 6 / 2 and minus the highest root): norms of the three projections."""
    g = al.cartan("6")
    x, c, n = pts("6", 2.0)
    roots = x[(c == 0) & (n == 72)]
    high = roots[np.argmax(roots.sum(1))]
    e = 6 * np.eye(6, dtype=np.int64)
    planes = [(e[0], e[2]), (e[4], e[5]), (e[1], -high)]
    for (u, v), (u2, v2) in itertools.combinations(planes, 2):
        assert not any(int(p @ g @ q) for p in (u, v) for q in (u2, v2))
    assert all(int(u @ g @ v) == -36 for u, v in planes)
    tab = Counter()
    for wt in x[(c != 0) & (n == 48)]:
        norms = []
        for u, v in planes:  # projection on the plane with Gram [[2, -1], [-1, 2]]
            p, q = Fr(int(wt @ g @ u), 36), Fr(int(wt @ g @ v), 36)
            norms.append(Fr(2, 3) * (p * p + p * q + q * q))
        assert sum(norms) == Fr(4, 3)
        tab[tuple(str(t) for t in norms)] += 1
    res = {"minimal weights": int(((c != 0) & (n == 48)).sum()), "norms on the three planes": {}}
    for k, v in sorted(tab.items()):
        res["norms on the three planes"][" ".join(k)] = v
    print(json.dumps(res, indent=1))
    return res


# ---------------------------------------------------------------------- the family in D
def quotient_ok(code, k6, k2, m):
    """C_perp / C has dimension m and the form of A2^m (sum of squares over F3)."""
    n = k6 + k2
    if n == 0:
        return m == 0
    code = np.array(code, int).reshape(-1, n)
    form = np.array([-1] * k6 + [1] * k2)
    perp, _ = al.null3(code * form, n) if len(code) else (np.eye(n, dtype=int), None)
    if len(perp) - len(code) != m:
        return False
    if m == 0:
        return True
    gens, reps = [list(x) for x in code], []
    for v in perp:  # complete the code to a basis of its orthogonal
        if len({tuple(x) for x in al.span3(gens + [list(v)]).tolist()}) == 3 ** (len(gens) + 1):
            gens.append(list(v))
            reps.append(v)
    assert len(reps) == m
    g = (np.array(reps) * form) @ np.array(reps).T % 3
    return round(np.linalg.det(g)) % 3 == 1


def all_codes(k6, k2, dim, cap=200000):
    """Every self-orthogonal code without roots, as sets of words (exhaustive; None if over cap)."""
    n = k6 + k2
    if dim == 0:
        return [np.zeros((0, n), int)]
    words = np.array(list(itertools.product((0, 1, 2), repeat=n)), dtype=np.int16)
    first = words[np.arange(len(words)), (words > 0).argmax(1)]
    t = al.norms3(words, k6)
    words = words[(first == 1) & (t % 3 == 0) & (t > 3)]
    form = np.array([-1] * k6 + [1] * k2)
    seen, out, steps = set(), [], [0]

    def go(gens, pool):
        steps[0] += 1
        if steps[0] > cap:
            raise OverflowError
        if len(gens) == dim:
            key = frozenset(map(tuple, al.span3(gens).tolist()))
            if key not in seen:
                seen.add(key)
                out.append(np.array(gens, int))
            return
        for idx in range(len(pool)):
            g = pool[idx]
            s = al.span3(gens + [g])
            if len({tuple(x) for x in s.tolist()}) < 3 ** (len(gens) + 1):
                continue
            rest = pool[idx + 1 :]
            rest = rest[(rest * form) @ g % 3 == 0]
            ok = np.ones(len(rest), bool)
            for y in s:
                tt = al.norms3(rest + y, k6)
                ok &= (tt > 3) | (tt == 0)
            go(gens + [g], rest[ok])

    try:
        go([], words)
    except OverflowError:
        return None
    return out


def kind_of(r):
    """Name of the mechanism of a frame read by `read`."""
    org = [o["nu"] for o in r["origin of a, b, w"] if o]
    if all(x == "swap" for x in org):
        if r["three E6 blocks with a word of weight 3"]:
            return "exchange + glue, three E6 blocks (R5033 b)"
        if all(r["points 1-5"]):
            return "exchange + glue, fixed spectators"
        return "exchange + glue, other" if r["weight of the word of F"] else "exchange, no glue"
    if all(x != "swap" for x in org):
        return "folding, " + ("no glue" if not r["weight of the word of F"] else "with glue")
    return "mixed exchange and folding"


def family(out=None, per=24):
    """per: frames read for each involution (the first `per` vectors F outside SU(5))."""
    rng = np.random.default_rng(1)
    res = []
    for m in range(5):
        rank = 16 + 2 * m
        for m8, k6 in itertools.product(range(4), range(5)):
            k2 = (rank - 8 * m8 - 6 * k6) // 2
            if k2 < 0 or 8 * m8 + 6 * k6 + 2 * k2 != rank or (k6 + k2 - m) % 2 or k6 + k2 < m:
                continue
            dim = (k6 + k2 - m) // 2
            kinds = "8" * m8 + "6" * k6 + "2" * k2
            cs = all_codes(k6, k2, dim) if 3 ** (k6 + k2) <= 3**8 else None
            how = "exhaustive"
            if cs is None:
                cs, how = al.codes(k6, k2, dim, rng), "seeded sample of codes"
            cs = [c for c in cs if quotient_ok(c, k6, k2, m)]
            row = {
                "m": m,
                "D": 10 - 2 * m,
                "left rank": rank,
                "blocks": kinds,
                "codes": len(cs),
                "codes looked at": min(len(cs), 40),
                "enumeration": how,
                "involutions": 0,
                "involutions with a frame outside SU(5)": 0,
                "involutions with a frame only inside SU(5)": 0,
                "mechanisms (involutions that have one)": Counter(),
            }
            examples, seen = {}, set()
            for c in cs[:40]:
                code = np.hstack([np.zeros((len(c), m8), int), c])
                for pi, s in al.involutions(kinds, code):
                    if pi == list(range(len(kinds))) and all(x == 1 for x in s):
                        continue
                    lat = G(kinds, code, pi, s)
                    fx = sum(1 for w in lat.words if lat.image_word(w) == tuple(map(int, w)))
                    flags = zip(kinds, (p != i for i, p in enumerate(pi)), s, strict=True)
                    key = (*sorted(flags), fx)
                    if key in seen:
                        continue
                    seen.add(key)
                    cnt, hits = lat.frames()
                    row["involutions"] += 1
                    if hits:
                        row["involutions with a frame outside SU(5)"] += 1
                        found = set()
                        for h in hits[:: max(1, len(hits) // int(per))]:
                            r = lat.read(*h)
                            assert r["k_Y / k_2"] == "5/3"
                            name = kind_of(r)
                            found.add(name)
                            examples.setdefault(
                                name,
                                {
                                    "code": code.tolist(),
                                    "perm": pi,
                                    "sign": s,
                                    "counts": cnt,
                                    "points 1-5": r["points 1-5"],
                                    "F by orbit of blocks": r["F by orbit of blocks"],
                                    "origin of a, b, w": r["origin of a, b, w"],
                                    "X bosons": r["of them with hypercharge 5/6 (X bosons)"],
                                },
                            )
                        row["mechanisms (involutions that have one)"].update(found)
                    elif cnt["F inside"]:
                        row["involutions with a frame only inside SU(5)"] += 1
            row["mechanisms (involutions that have one)"] = dict(
                row["mechanisms (involutions that have one)"]
            )
            row["examples"] = examples
            res.append(row)
            print({k: v for k, v in row.items() if k != "examples"}, flush=True)
    summary = {}
    for r in res:
        s = summary.setdefault(
            str(r["D"]),
            {"lattice types with codes": [], "with a frame outside SU(5)": [], "mechanisms": {}},
        )
        if r["codes"]:
            s["lattice types with codes"].append(r["blocks"])
        if r["involutions with a frame outside SU(5)"]:
            s["with a frame outside SU(5)"].append(r["blocks"])
        for k, v in r["mechanisms (involutions that have one)"].items():
            s["mechanisms"][k] = s["mechanisms"].get(k, 0) + v
    print(json.dumps(summary, indent=1))
    if out:
        Path(out).write_text(
            json.dumps({"summary": summary, "rows": res}, indent=1) + "\n", encoding="utf8"
        )
    return res


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "frame":
        frame(sys.argv[2])
    elif cmd == "census":
        census()
    elif cmd == "resolve":
        resolve()
    elif cmd == "family":
        family(*sys.argv[2:3])
