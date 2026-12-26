# ruff: noqa: E501
r"""Task a2cubed-37: fields, selection rules and term finder for a content of the 78, from the second engine only. Own code.

Engine: lr_check_engine.py (branch opus-5.5-high/local-lr-check @ 546701dc), on PYTHONPATH; not the engine of a2cubed-check, a2cubed-filters or wide-proton.
A field is one chiral multiplet of the whole gauge group; a component is one hidden weight with the highest colour and weak weight.
Units: charges are integers over D = 864 in the 22 simple-root coordinates.

Rules for n chiral fields (first two at -1/2, one at -1, n - 3 at picture 0):
  G  charges add up to zero;  S  theta sectors 0 mod 2 and mod 3, phi 0 mod 3;
  H  m_i = -sum_f (r_i - 1/2) - 1 is an integer >= 0 in every plane;  P  sum p_R + (m_i roots of plane i) = 0, only x1 + x2 in planes 1, 2 if a field is twisted
  by the involution;  N  if none is, the reversed parts close too, one sign per field.
Run: python FILE ROW ORDER TORSION OUT.json [PUBLISHED.json]     (builds, checks and stores the fields)
"""

import ctypes
import itertools
import json
import sys
import time
from collections import Counter, defaultdict
from ctypes import wintypes
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parents[1] / "data"
D = 864
CAP = 118
NAMES = {(0, 1, 1, 1): "Q", (1, 0, 1, -1): "Qb", (1, 0, 0, -4): "u", (0, 1, 0, 4): "ub", (1, 0, 0, 2): "d", (0, 1, 0, -2): "db", (0, 0, 1, -3): "L", (0, 0, 1, 3): "H",
         (0, 0, 0, 6): "e", (0, 0, 0, -6): "eb", (0, 0, 2, 0): "W3", (0, 0, 0, 0): "1", (1, 1, 0, 0): "octet", (2, 0, 0, -2): "six", (0, 2, 0, 2): "sixb"}


def memory(cap=CAP):
    """Peak working set in MB; stops the program above `cap`."""
    class C(ctypes.Structure):
        _fields_ = [("cb", wintypes.DWORD), ("f", wintypes.DWORD)] + [(x, ctypes.c_size_t) for x in "abcdefgh"]
    c = C()
    c.cb = ctypes.sizeof(c)
    k = ctypes.windll.kernel32
    k.GetCurrentProcess.restype = wintypes.HANDLE
    k.K32GetProcessMemoryInfo(wintypes.HANDLE(k.GetCurrentProcess()), ctypes.byref(c), c.cb)
    if c.a / 2**20 > cap:
        sys.exit(f"stopped: {c.a / 2**20:.0f} MB")
    return round(c.a / 2**20)


# ---------------------------------------------------------------- building
def build(row, order, torsion, out, published=None):
    import lr_check_engine as le

    d = json.loads((DATA / "a2cubed_definitions.json").read_text(encoding="utf8"))
    m = d["models"][int(row)]
    e = le.Engine(d["cases"][str(m["case"])], m["432 h"], m["432 s"], int(order), int(torsion)).spectrum()
    gl = e.gl.astype(np.int64)
    ip = lambda x, y: np.asarray(x, np.int64) @ gl @ np.asarray(y, np.int64).T  # noqa: E731
    a, b, w, F = (np.array(x, np.int64) * (D // 432) for x in m["432 frame a, b, w, F"])
    y3 = 3 * F - 4 * a - 2 * b - 3 * w
    vec = Counter(q for q, s in e.vec if s == 1)
    roots = [np.array(q) for q in vec if any(q)]
    gau, st = Counter(vec), []
    for c in e.chiral:
        if c["g"] == (0, 0, 0) and c["r"] == (-D // 2,) * 4 and gau[c["q"]]:
            gau[c["q"]] -= 1
        else:
            st.append(c)
    assert not any(gau.values())
    lab = lambda q, r: int(Fr(2 * int(ip(q, r)), int(ip(r, r))))  # noqa: E731
    y6 = lambda q: int(Fr(2 * int(ip(q, y3)), D * D))  # noqa: E731
    # name convention: three net Q = (3, 2)_{1/6} must be left-handed; otherwise colour, weak and Y are read as conjugates
    n = Counter((lab(np.array(s["q"]), a), lab(np.array(s["q"]), b), lab(np.array(s["q"]), w), y6(np.array(s["q"]))) for s in st)
    flip = n[0, 1, 1, 1] < n[1, 0, 1, -1]
    if flip:
        a, b, y3 = b, a, -y3
    # simple roots of the whole group: colour and weak fixed, the others positive for a generic vector
    rng = np.random.default_rng(11)
    gen = rng.integers(-(10**5), 10**5, 22)
    sm = [a, b, a + b, w]
    other = [r for r in roots if not any((r == s * x).all() for x in sm for s in (1, -1))]
    pos = [r for r in other if (y6(r), int(ip(r, gen))) > (0, 0)]
    have = {tuple(r) for r in pos}
    simple = [r for r in pos if not any(tuple(r - s) in have for s in pos)]
    assert all(int(ip(r, s)) == 0 for r, s in itertools.combinations(simple, 2)), "hidden group larger than SU(2)s"
    assert len(pos) == len(simple) and not any(int(ip(r, x)) for r in simple for x in (a, b, w))
    # multiplets: highest weights of states with equal sector, r, p_R and reversed right part
    grp = defaultdict(lambda: defaultdict(list))
    for s in st:
        o = None if s["odd"] is None else tuple(abs(x) for x in s["odd"][22:28])
        grp[s["g"], s["r"], s["pr"], o][s["q"]].append(s["odd"])
    fields = []
    rho = 10 * (a + b) + 7 * w + 5 * sum(simple, np.zeros(22, np.int64))
    for (g, r, pr, _), qs in sorted(grp.items(), key=str):
        cnt = Counter({q: len(v) for q, v in qs.items()})
        while cnt:
            q = max(cnt, key=lambda q: (int(ip(np.array(q), rho)), q))
            q0, k = np.array(q), cnt[q]
            l1, l2, t = lab(q0, a), lab(q0, b), lab(q0, w)
            spins = [lab(q0, s) for s in simple]
            assert min(l1, l2, t, *spins) >= 0
            hid = [(q0 - sum((j * s for j, s in zip(js, simple, strict=True)), np.zeros(22, np.int64)), js) for js in itertools.product(*(range(x + 1) for x in spins))]
            smw = Counter()
            for i, j in itertools.product(range(l2, l1 + l2 + 1), range(l2 + 1)):  # Gelfand-Tsetlin patterns
                for z in range(j, i + 1):
                    x, y, v = z, i + j - z, l1 + 2 * l2 - i - j
                    d1, d2 = l1 - (x - y), l2 - (y - v)
                    for u in range(t + 1):
                        smw[(2 * d1 + d2) // 3, (d1 + 2 * d2) // 3, u] += 1
            for h, _ in hid:
                for (x, y, z), c in smw.items():
                    p = tuple((h - x * a - y * b - z * w).tolist())
                    cnt[p] -= k * c
                    assert cnt[p] >= 0, "not a representation"
                    if not cnt[p]:
                        del cnt[p]
            comps = []
            for h, js in hid:
                odd = {}
                for (x, y, z) in smw:
                    p = tuple((h - x * a - y * b - z * w).tolist())
                    odd[f"{x},{y},{z}"] = sorted({o for o in qs[p] if o is not None})
                comps.append({"q": h.tolist(), "type": [l1, l2, t, y6(h)], "down": list(js), "odd": odd})
            for _ in range(k):
                fields.append({"g": g, "r": r, "pr": pr, "spins": spins, "comps": comps, "sm dim": sum(smw.values())})
    assert sum(f["sm dim"] * len(f["comps"]) for f in fields) == len(st)
    planes = []
    for i in range(3):
        z0 = []
        for x in [(1, 0), (0, 1), (-1, -1), (-1, 0), (0, -1), (1, 1)]:
            z = np.zeros(32, np.int64)
            z[22 + 2 * i : 24 + 2 * i], z[29 + i] = np.array(x) * D, D
            if not int(e.ip(z, e.UA)) % D**2 and not int(e.ip(z, e.UB)) % D**2:
                z0.append([v * D for v in x])
        assert len(z0) == 3 and not np.array(z0).sum(0).any()
        planes.append(z0)
    q = np.array([s["q"] for s in st], dtype=object)
    rec = {"row": int(row), "order, torsion": [int(order), int(torsion)], "gram": gl.tolist(), "a": a.tolist(), "b": b.tolist(), "w": w.tolist(), "3Y": y3.tolist(), "conjugated names": bool(flip),
           "roots": [r.tolist() for r in roots], "hidden simple roots": [s.tolist() for s in simple], "hidden levels": [str(Fr(2 * D * D, int(ip(s, s)))) for s in simple], "6Y of hidden roots": [y6(s) for s in simple],
           "rank": vec[(0,) * 22], "Tr q": q.sum(0).tolist(), "planes": planes, "states": len(st), "fields": fields}
    Path(out).write_text(json.dumps(rec, separators=(",", ":"), default=int) + "\n", encoding="utf8", newline="\n")
    # ---- checks
    types = Counter(tuple(c["type"]) for f in fields for c in f["comps"])
    print("content", row, "order, torsion", order, torsion, "rank", rec["rank"], "roots", len(roots), "hidden SU(2)s: level", rec["hidden levels"], "6Y of the root", rec["6Y of hidden roots"], "names conjugated", flip)
    print("  levels (colour, weak, Y)", Fr(2 * D * D, int(ip(a, a))), Fr(2 * D * D, int(ip(w, w))), Fr(2 * int(ip(y3, y3)), 9 * D * D), "states", len(st))
    print("  types", {NAMES.get(k, str(k)): v for k, v in sorted(types.items())})
    print("  hidden spins", Counter((tuple(f["spins"]), NAMES.get(tuple(f["comps"][0]["type"]), "?")) for f in fields if any(f["spins"])))
    bas = np.array(le.hnf(q.tolist()), dtype=object)
    go = gl.astype(object)
    x, mm, t = q @ go @ bas.T, bas @ go @ bas.T, bas @ go @ q.sum(0)
    bad = sum(12 * int((x[:, i] * x[:, j] * x[:, k]).sum()) != int(t[i] * mm[j, k] + t[j] * mm[i, k] + t[k] * mm[i, j]) * D * D for i, j, k in itertools.combinations_with_replacement(range(len(bas)), 3))
    qe = [(3 * lab(np.array(s["q"]), w) + y6(np.array(s["q"]))) % 6 for s in st if lab(np.array(s["q"]), a) == lab(np.array(s["q"]), b) == 0]
    print("  charge lattice of rank", len(bas), "; Cartan triples that violate Green-Schwarz:", bad, "; colour singlets of fractional charge", sum(map(bool, qe)), "; gravity", dict(Counter(e.grav.values())))
    if published:
        d = json.loads(Path(published).read_text(encoding="utf8"))
        f = [z for z in d["fields"]]
        his = Counter(((z["n"][0] % 2, z["n"][0] % 3, z["n"][1]), tuple(2 * v for v in z["charge"])) for z in f)
        mine = Counter((s["g"], s["q"]) for s in st)
        conj = Counter({(tuple(-u % v for u, v in zip(g, (2, 3, 3), strict=True)), tuple(-z for z in q)): n for (g, q), n in his.items()})
        diff = lambda u, v: sum(((u - v) + (v - u)).values())  # noqa: E731
        print("  published states", sum(his.values()), "differences (direct, conjugate, swapped phi)", diff(mine, his), diff(mine, conj))
    print("  peak MB", memory(), flush=True)


# ---------------------------------------------------------------- use
class Model:
    def __init__(self, path):
        d = self.d = json.loads(Path(path).read_text(encoding="utf8"))
        self.gl = np.array(d["gram"], np.int64)
        self.a, self.b, self.w, self.y3 = (np.array(d[k], np.int64) for k in ("a", "b", "w", "3Y"))
        self.hid = [np.array(s, np.int64) for s in d["hidden simple roots"]]
        self.f = d["fields"]
        self.comp = [(i, j) for i, f in enumerate(self.f) for j in range(len(f["comps"]))]
        self.at = {c: k for k, c in enumerate(self.comp)}
        C = [self.f[i]["comps"][j] for i, j in self.comp]
        self.q = np.array([c["q"] for c in C], np.int64)
        self.type = [tuple(c["type"]) for c in C]
        self.name = [NAMES.get(t, str(t)) for t in self.type]
        self.by = defaultdict(list)
        for k, n in enumerate(self.name):
            self.by[n].append(k)
        self.g = np.array([self.f[i]["g"] for i, _ in self.comp], np.int64)
        self.r = np.array([self.f[i]["r"] for i, _ in self.comp], np.int64)
        self.pr = np.array([self.f[i]["pr"] for i, _ in self.comp], np.int64)
        self.odd = [{tuple(int(x) for x in k.split(",")): [np.array(o) for o in v] for k, v in c["odd"].items()} for c in C]
        # six times the charge perpendicular to colour and weak: the same for every component of a Standard Model multiplet
        self.p = np.array([6 * q - 2 * (2 * t[0] + t[1]) * self.a - 2 * (t[0] + 2 * t[1]) * self.b - 3 * t[2] * self.w for q, t in zip(self.q, self.type, strict=True)])
        self.h = np.random.default_rng(5).integers(-(2**61), 2**61, 22)
        with np.errstate(over="ignore"):
            self.hp = self.p @ self.h
        self.planes = [np.array(x, np.int64) for x in d["planes"]]
        self.steps = {}

    def ip(self, x, y):
        return np.asarray(x) @ self.gl @ np.asarray(y).T

    def reach(self, i, m):
        if (i, m) not in self.steps:
            self.steps[i, m] = {tuple((np.array([x, y, m - x - y]) @ self.planes[i]).tolist()) for x in range(m + 1) for y in range(m + 1 - x)}
        return self.steps[i, m]

    def srp(self, ids):
        """Rules S, H, P; returns the numbers m_i or None. ids: component numbers."""
        g = self.g[ids].sum(0)
        if g[0] % 2 or g[1] % 3 or g[2] % 3:
            return None
        m = -(self.r[ids, 1:] - D // 2).sum(0) - D
        if (m % D).any() or m.min() < 0:
            return None
        m = [int(x) // D for x in m]
        x = -self.pr[ids].sum(0)
        for i in range(3):
            y = (int(x[2 * i]), int(x[2 * i + 1]))
            if i == 2:
                if y not in self.reach(2, m[2]):
                    return None
            elif not any(sum(z) == sum(y) for z in self.reach(i, m[i])):
                return None
        return m

    def allowed(self, ids, weights=None):
        """All rules. weights: for each field the colour and weak weight as (n_a, n_b, n_w) taken off the highest one (default: highest)."""
        ids = list(ids)
        m = self.srp(ids)
        if m is None:
            return False
        if self.g[ids, 0].any():
            return True
        x, goal = -self.pr[ids].sum(0), []
        for i in (0, 1):
            goal.append({s * (z[0] - z[1]) // 2 for z in self.reach(i, m[i]) if z[0] + z[1] == int(x[2 * i] + x[2 * i + 1]) for s in (1, -1)})
        have = {(0,) * 28}
        for n, k in enumerate(ids):
            odd = self.odd[k][weights[n] if weights else (0, 0, 0)]
            have = {tuple((np.array(z) + s * o).tolist()) for z in have for o in odd for s in (1, -1)}
        return any(not any(z[:22]) and z[22] in goal[0] and z[24] in goal[1] and not any(z[26:]) and z[23] == -z[22] and z[25] == -z[24] for z in have)


class Terms:
    """All multisets of up to kmax vevs that complete given fields: hash join on the charge, then an exact test."""

    def __init__(self, m, vevs, half=3):
        self.m, self.v = m, np.array(sorted(vevs))
        self.lev = [(np.zeros(1, np.int64), np.zeros((1, 0), np.int16))]
        h = m.hp[self.v]
        with np.errstate(over="ignore"):
            for k in range(1, half + 1):
                t = np.fromiter(itertools.chain.from_iterable(itertools.combinations_with_replacement(range(len(self.v)), k)), np.int16).reshape(-1, k)
                s = h[t].sum(1)
                o = np.argsort(s, kind="stable")
                self.lev.append((s[o], t[o]))

    def find(self, extra, k, weights=None, first=False):
        """Sorted tuples of component numbers. `extra`: component numbers whose colour and weak parts are contracted by the caller."""
        extra = list(extra)
        a, b = k // 2, k - k // 2
        with np.errstate(over="ignore"):
            want = -(self.m.hp[extra].sum() + self.lev[a][0])
        hb, tb = self.lev[b]
        lo, hi = np.searchsorted(hb, want), np.searchsorted(hb, want, "right")
        out, no = set(), set()
        for i in np.flatnonzero(hi > lo):
            x = self.lev[a][1][i].tolist()
            for j in range(lo[i], hi[i]):
                t = tuple(sorted(x + tb[j].tolist()))
                if t in out or t in no:
                    continue
                ids = self.v[list(t)].tolist()
                if not (self.m.p[extra + ids].sum(0)).any() and self.m.allowed(extra + ids, None if weights is None else [*weights, *[(0, 0, 0)] * k]):
                    out.add(t)
                    if first:
                        break
                else:
                    no.add(t)
            if first and out:
                break
        return [tuple(self.v[list(t)].tolist()) for t in sorted(out)]


# one colour and weak weight (steps down from the highest one) for each invariant; the rules do not depend on the choice except through rule N
OPS = {"Q u H": (("Q", (0, 0, 0)), ("u", (1, 1, 0)), ("H", (0, 0, 1))), "Q d L": (("Q", (0, 0, 0)), ("d", (1, 1, 0)), ("L", (0, 0, 1))), "L L e": (("L", (0, 0, 0)), ("L", (0, 0, 1)), ("e", (0, 0, 0))),
       "H L": (("H", (0, 0, 0)), ("L", (0, 0, 1))), "db d": (("db", (0, 0, 0)), ("d", (1, 1, 0))), "ub u": (("ub", (0, 0, 0)), ("u", (1, 1, 0))), "Qb Q": (("Qb", (1, 1, 1)), ("Q", (0, 0, 0))), "eb e": (("eb", (0, 0, 0)), ("e", (0, 0, 0))),
       "W3 W3": (("W3", (0, 0, 0)), ("W3", (0, 0, 2)))}


if __name__ == "__main__":
    t0 = time.time()
    build(*sys.argv[1:])
    print("  seconds", round(time.time() - t0, 1))
