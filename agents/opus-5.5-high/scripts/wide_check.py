# ruff: noqa: E501
r"""wide-check: spectrum, anomalies, tachyons, integral charges and cubic Q u H_u of the leading a2cubed-wide contents.

Engine: lr_check_engine.py (branch opus-5.5-high/local-lr-check @ 546701dc), which imports json, collections and numpy only. NOT a2cubed_check_engine.py:
that one is the engine of a2cubed-wide and wide-tests. Everything else here is new code.
Needs lr_check_engine.py on PYTHONPATH. Published data are read as data only.
Run: python FILE KEY FIELDS.json [OUT.jsonl]     KEY = key of a2cubed_wide.json, or 28 (control, FIELDS = a2cubed_check_fields.json)
"""

import ctypes
import itertools
import json
import sys
import time
from collections import Counter
from ctypes import wintypes
from fractions import Fraction as Fr
from pathlib import Path

import lr_check_engine as le
import numpy as np

D = le.D
DATA = Path(__file__).resolve().parents[1] / "data"
SM = {"Q": (0, 1, 1, 1), "u": (1, 0, 0, -4), "d": (1, 0, 0, 2), "L": (0, 0, 1, -3), "e": (0, 0, 0, 6)}
CAP = 180


def memory():
    """Peak working set in MB (Windows)."""
    class C(ctypes.Structure):
        _fields_ = [("cb", wintypes.DWORD), ("f", wintypes.DWORD)] + [(x, ctypes.c_size_t) for x in "abcdefgh"]
    c = C()
    c.cb = ctypes.sizeof(c)
    k = ctypes.windll.kernel32
    k.GetCurrentProcess.restype = wintypes.HANDLE
    k.K32GetProcessMemoryInfo(wintypes.HANDLE(k.GetCurrentProcess()), ctypes.byref(c), c.cb)
    if c.a / 2**20 > CAP:
        sys.exit(f"stopped: {c.a / 2**20:.0f} MB")
    return c.a / 2**20


def definition(key):
    wide = key != "28"
    d = json.loads((DATA / ("a2cubed_wide.json" if wide else "a2cubed_definitions.json")).read_text(encoding="utf8"))
    m = next(x for x in d["models"] if x["key"] == key) if wide else d["models"][28]
    return d["cases"][str(m["case"])], m


def bar(k):
    return k[1], k[0], k[2], -k[3]


def su3(p, q):
    """Weights (labels) of the SU(3) representation (p, q), by Gelfand-Tsetlin patterns."""
    out = Counter()
    for a, b in itertools.product(range(q, p + q + 1), range(q + 1)):
        for c in range(b, a + 1):
            x, y, z = c, a + b - c, p + 2 * q - a - b
            out[x - y, y - z] += 1
    return out


class Content:
    def __init__(self, key, order, torsion):
        self.case, self.pub = definition(key)
        m, self.key = self.pub, key
        self.e = le.Engine(self.case, m["432 h"], m["432 s"], order, torsion).spectrum()
        self.g = self.e.gl.astype(np.int64)
        self.a, self.b, self.w, self.F = (np.array(x, np.int64) * (D // 432) for x in m["432 frame a, b, w, F"])
        self.Y3 = 3 * self.F - 4 * self.a - 2 * self.b - 3 * self.w  # 3 Y
        self.vec = Counter(q for q, s in self.e.vec if s == 1)
        assert self.vec == Counter(tuple(-x for x in q) for q, s in self.e.vec if s == -1)
        self.rank = self.vec[(0,) * 22]
        self.roots = [np.array(q) for q in self.vec if any(q)]
        gau, self.st = Counter(self.vec), []
        for c in self.e.chiral:
            if c["g"] == (0, 0, 0) and c["r"] == (-D // 2,) * 4 and gau[c["q"]]:
                gau[c["q"]] -= 1
            else:
                self.st.append(c)
        assert not any(gau.values()), "gauginos"
        self.q = np.array([c["q"] for c in self.st], np.int64)
        self.lab = self.labels(self.q)
        self.sign = 1
        n = self.irreps()
        if n[SM["Q"]] < n[bar(SM["Q"])]:
            self.sign = -1  # the mirror name: every left-handed field is read as its conjugate

    def ip(self, x, y):
        return np.asarray(x) @ self.g @ np.asarray(y).T

    def labels(self, q):
        """(l1, l2, 2T, 6Y) of weights; exact."""
        out = []
        for v in (self.a, self.b, self.w):
            n, s = 2 * self.ip(q, v), int(self.ip(v, v))
            assert not (n % s).any()
            out.append(n // s)
        y = 2 * self.ip(q, self.Y3)
        assert not (y % D**2).any(), "6Y not integral"
        return np.stack([*out, y // D**2], -1)

    def irreps(self):
        raw, out = Counter(map(tuple, self.lab.tolist())), Counter()
        while raw:
            k = max(raw, key=lambda k: (k[0] + k[1], k[2], k[0], k[3]))
            n = raw[k]
            assert n > 0 and min(k[:3]) >= 0
            out[k] = n
            for (x, y), c in su3(*k[:2]).items():
                for t in range(-k[2], k[2] + 1, 2):
                    z = (x, y, t, k[3])
                    raw[z] -= n * c
                    assert raw[z] >= 0, "not a representation"
                    if not raw[z]:
                        del raw[z]
        return out

    # ---------------------------------------------------------------- group
    def factors(self):
        v = np.random.default_rng(1).integers(-(10**6), 10**6, 22)
        pos = [r for r in self.roots if int(self.ip(r, v)) > 0]
        keys = {tuple(r) for r in pos}
        simple = [r for r in pos if not any(tuple(r - s) in keys for s in pos)]
        out = []
        while simple:
            c = [simple.pop()]
            for r in c:
                near = [i for i, s in enumerate(simple) if int(self.ip(r, s))]
                c += [simple[i] for i in near]
                simple = [s for i, s in enumerate(simple) if i not in near]
            rt = [r for r in self.roots if any(int(self.ip(r, s)) for s in c)]
            touch = any(self.labels(np.array(rt))[:, i].any() for i in range(4))
            sm = [bool(any((r == x).all() for r in rt)) for x in (self.a, self.w)]
            out.append({"rank": len(c), "roots": len(rt), "level": [str(Fr(2 * D * D, int(self.ip(s, s)))) for s in c][0], "same length": len({int(self.ip(s, s)) for s in rt}) == 1, "touches SM": touch, "contains (colour, weak)": sm})
        return out

    def group(self):
        y = Fr(int(self.ip(self.Y3, self.Y3)), 9 * D * D)
        sm = self.labels(np.array(self.roots))
        beyond = sum(1 for r, x in zip(self.roots, sm.tolist(), strict=True) if any(x) and not self.is_sm(r))
        f = self.factors()
        return {"rank": self.rank, "roots": len(self.roots), "levels (colour, weak, Y)": [str(Fr(2 * D * D, int(self.ip(self.a, self.a)))), str(Fr(2 * D * D, int(self.ip(self.w, self.w)))), str(2 * y)],
                "factors": sorted(f"{x['roots']}/{x['level']}/{0 if x['same length'] else 1}" for x in f), "factors with SM charge": [f"{x['roots']}/{x['level']}" for x in f if x["touches SM"]],
                "roots with SM charge beyond the SM": beyond, "their labels": sorted(tuple(x) for r, x in zip(self.roots, sm.tolist(), strict=True) if any(x) and not self.is_sm(r)), "SM a separate factor": beyond == 0}

    def is_sm(self, r):
        return any((r == s * x).all() for s in (1, -1) for x in (self.a, self.b, self.a + self.b, self.w))

    # ---------------------------------------------------------------- matter
    def matter(self):
        c = Counter({(k if self.sign > 0 else bar(k)): n for k, n in self.irreps().items()})
        net, pairs = {}, {}
        for k, n in c.items():
            b = bar(k)
            if not any(k):
                continue
            if b == k:
                pairs[k] = n
                continue
            if n - c[b] > 0:
                net[k] = n - c[b]
            if min(n, c[b]) and (k in SM.values() or (b not in SM.values() and k > b)):
                pairs[k] = min(n, c[b])
        pairs[SM["L"]] = pairs.get(SM["L"], 0) - 1
        pairs = {str(k): n for k, n in sorted(pairs.items()) if n}
        return {"net": {next((s for s, x in SM.items() if x == k), str(k)): n for k, n in net.items()}, "extra pairs": pairs, "singlets": c[0, 0, 0, 0], "chiral states": len(self.st)}

    # ---------------------------------------------------------------- anomalies
    def anomaly(self):
        """sum (x.q)(y.q)(z.q) = c [t.x (y.z) + ...] on a basis of the whole Cartan; c must be 1/12 (same as sum T q = k Tr q / 24)."""
        t = self.q.astype(object).sum(0)
        b = np.array(le.hnf(self.q.tolist()), dtype=object)
        g = self.g.astype(object)
        assert len(b) == self.rank
        x, m, tb = self.q.astype(object) @ g @ b.T, b @ g @ b.T, b @ g @ t
        bad, seen = 0, 0
        for i, j, k in itertools.combinations_with_replacement(range(len(b)), 3):
            lhs, rhs = int((x[:, i] * x[:, j] * x[:, k]).sum()), int(tb[i] * m[j, k] + tb[j] * m[i, k] + tb[k] * m[i, j])
            bad += 12 * lhs != rhs * D * D  # three products of charges against two
            seen += bool(rhs)
        self.t = t
        ty = Fr(2 * int(t @ g @ self.Y3), D * D)
        return {"triples": len(b) * (len(b) + 1) * (len(b) + 2) // 6, "violations of c = 1/12": bad, "non-zero": seen, "Tr 6Y": str(ty), "|Tr q|^2": str(Fr(int(t @ g @ t), D * D))}

    # ---------------------------------------------------------------- charges at every level
    def integral(self):
        z = np.zeros(32, np.int64)
        z[:22] = self.F
        e, d2 = self.e, D * D
        lat = not (e.ip(e.L, z) % d2).any()
        tw = [int(e.ip(z, 3 * e.UT)) % d2, bool((z @ e.N == z).all())]
        frac = [int(x) for x in np.unique((self.ip(self.q, self.F)) % d2)]
        single = self.lab[(self.lab[:, 0] == 0) & (self.lab[:, 1] == 0)]
        qe = 3 * single[:, 2] + single[:, 3]  # 6 (T3 + Y)
        return {"F.Lambda integral": lat, "F.U_T integral, F even": [tw[0] == 0, tw[1]], "massless F.q mod 1": frac, "colour singlets with charge not integral": int((qe % 6 != 0).sum())}

    # ---------------------------------------------------------------- tachyons and supersymmetry
    def tachyons(self):
        """Level-matched states of negative energy before the last projection, all 18 sectors; and gravitini."""
        e, found, low = self.e, 0, 0
        proj = np.eye(32, dtype=int) + e.N
        for a, b, tw in itertools.product(range(3), range(3), (0, 1)):
            u = a * e.xa + b * e.xb + e.v
            if tw:
                u = (u @ proj) // 2 + e.U
            room, top = 1.0 - 0.25 * tw, 2.0 - e.n / 8 * tw
            basis = e.F if tw else e.L
            off = e.ip(u, basis) % D**2
            rs = right_below(u, room, tw)
            low += len(rs)
            for x in rs:
                en = (float(-(x @ e.met[22:, 22:] @ x)) / D**2 - room) / 2
                assert en < -1e-9
                bound = top + 2 * en
                if bound < -1e-9:
                    continue
                ls = e.left(u[:22], bound, bool(tw))
                ok = ~((ls @ e.met[:22, :22] @ basis[:, :22].T + x @ e.met[22:, 22:] @ basis[:, 22:].T - off) % D**2).any(1)
                lev = (bound - np.einsum("ni,ij,nj->n", ls[ok], self.g, ls[ok]) / D**2) / 2
                step = 2 if tw else 1
                found += int((np.abs(lev * step - np.round(lev * step)) < 1e-6).sum())
        gr = Counter()
        for r, n in e.grav.items():
            gr["gravitini, helicity -" if r[0] == -D // 2 else "gravitini, helicity +" if r[0] == D // 2 else "vectors" if abs(r[0]) == D else "other"] += n
        return {"right momenta below zero energy (in the cosets)": low, "level-matched states with negative energy": found, "gravity multiplet": dict(gr)}


def right_below(u, bound, tw):
    """(pR, r) in the coset (a little larger than the coset: membership is tested later) with norm < bound."""
    pl = []
    for i in range(3):
        a = u[22 + 2 * i : 24 + 2 * i]
        if tw and i < 2:
            x = [[y, y] for y in range(int(a[0]) % (D // 2) - 3 * D, 3 * D, D // 2)]
        else:
            x = np.vstack([le.short(le.A2, (a + j * le.ONE["2"]) % D, bound) for j in range(3)]).tolist()
        pl.append([(y, 2 * (y[0] ** 2 + y[1] ** 2 - y[0] * y[1])) for y in x if 2 * (y[0] ** 2 + y[1] ** 2 - y[0] * y[1]) < bound * D * D])
    fer = []
    for half in (0, D // 2):
        for k in np.ndindex(5, 5, 5, 5):
            r = np.array(k) * D - 2 * D + half + u[28:] % D
            if r @ r < bound * D * D:
                fer.append((r.tolist(), int(r @ r)))
    lim = round(bound * D * D)
    return [np.array([*x, *y, *z, *r], np.int64) for x, a in pl[0] for y, b in pl[1] if a + b < lim for z, c in pl[2] if a + b + c < lim for r, f in fer if a + b + c + f < lim]


# ---------------------------------------------------------------- cubic coupling
def cubic(c):
    """All allowed Q u H_u of actual states: Q (colour weight x, weak up), u (colour weight -x), H_u (weak down).
    Rules: sectors, whole left charge, H-momentum, right momentum (no picture change in a cubic term), odd parts up to one sign per field if nothing is twisted."""
    s = c.sign
    want = {"Q": (0, 1, 1, 1), "u": (0, -1, 0, -4), "H": (0, 0, -1, 3)}
    got = {k: [] for k in want}
    for st, lab in zip(c.st, c.lab.tolist(), strict=True):
        for k, w in want.items():
            if lab == [s * x for x in w]:
                got[k].append(st)
    # an octet or triplet never shares these labels with Q, u, H: count against the irreps
    n = c.irreps()
    n = Counter({(k if s > 0 else bar(k)): v for k, v in n.items()})
    assert [len(got[k]) for k in "QuH"] == [n[0, 1, 1, 1], n[1, 0, 0, -4], n[0, 0, 1, 3]]
    out, charges_only = {}, {}
    for h, z in enumerate(got["H"]):
        for i, x in enumerate(got["Q"]):
            for j, y in enumerate(got["u"]):
                f = (x, y, z)
                if any(sum(t["q"][m] for t in f) for m in range(22)):
                    continue
                g = [sum(t["g"][m] for t in f) for m in range(3)]
                r = [sum(t["r"][m] for t in f) - D // 2 for m in (1, 2, 3)]
                if g[0] % 2 or g[1] % 3 or g[2] % 3 or any(r):
                    continue
                charges_only.setdefault(h, []).append((i, j))
                if any(sum(t["pr"][m] for t in f) for m in range(6)):
                    continue
                if not any(t["g"][0] for t in f):
                    o = [np.array(t["odd"]) for t in f]
                    if not any(not (o[0] + e1 * o[1] + e2 * o[2]).any() for e1 in (1, -1) for e2 in (1, -1)):
                        continue
                out.setdefault(h, []).append((i, j))
    def table(d):
        res = []
        for h, e in d.items():
            m = np.zeros((len(got["Q"]), len(got["u"])))
            rng = np.random.default_rng(3)
            for i, j in e:
                m[i, j] = rng.uniform(1, 2)
            g = got["H"][h]["g"]
            sec = next(k for k in range(6) if k % 2 == g[0] and k % 3 == g[1]), g[2]
            res.append([list(sec), int(np.linalg.matrix_rank(m)), len(e)])
        return sorted(res)
    detail = [{"H": got["H"][h]["g"], "Q": got["Q"][i]["g"], "u": got["u"][j]["g"], "ids (H, Q, u)": [h, i, j]} for h, e in out.items() for i, j in e]
    return {"numbers Q, u, H_u": [len(got[k]) for k in "QuH"], "coupled H_u (theta, phi sector; rank; entries)": table(out), "without right-momentum rules": table(charges_only), "couplings": detail}


# ---------------------------------------------------------------- published fields
def published(key, path):
    """{(sector, charge): number of states}; both files list every state, colour and weak weights included."""
    d = json.loads(Path(path).read_text(encoding="utf8"))
    out = Counter()
    if key == "28":
        for f in d["content 28"]["fields"]:
            th, ph = f["sector"]
            for q in f["components"]:
                out[(th % 2, th % 3, ph), tuple(2 * x for x in q)] += 1
        return out
    for f in d["fields"]:
        th, ph = f["n"]
        out[(th % 2, th % 3, ph), tuple(2 * x for x in f["charge"])] += 1
    return out


def compare(c, pub):
    """Number of states in one list only, direct and with every sign reversed."""
    mine = Counter((x["g"], x["q"]) for x in c.st)
    conj = Counter({(((-g[0]) % 2, (-g[1]) % 3, (-g[2]) % 3), tuple(-x for x in q)): n for (g, q), n in pub.items()})
    return [sum(((mine - p) + (p - mine)).values()) for p in (pub, conj)]


def explain(c, pub):
    """States in one list only, and whether each is the second zero weight of an octet (its root partners present in the same sector)."""
    mine = Counter((x["g"], x["q"]) for x in c.st)
    out = []
    for name, d in (("only mine", mine - pub), ("only published", pub - mine)):
        for (g, q), n in d.items():
            oct_ = all(mine[g, tuple((np.array(q) + s * r).tolist())] for r in (c.a, c.b, c.a + c.b) for s in (1, -1))
            out.append({"list": name, "sector": g, "copies": n, "labels": c.labels(np.array(q)).tolist(), "mine, published": [mine[g, q], pub[g, q]], "zero weight of an octet": oct_})
    return out


def main(key, path, out=None):
    t0 = time.time()
    hits = []
    pub = published(key, path)
    for o, t in itertools.product((0, 1), range(3)):
        c = Content(key, o, t)
        d = compare(c, pub)
        print(key, "order, torsion", (o, t), "states", len(c.st), "published", sum(pub.values()), "differences (direct, conjugate)", d, "roots", len(c.roots), "rank", c.rank, f"{memory():.0f} MB", flush=True)
        if min(d) <= 1:  # 1 is reported and explained below, never dropped
            hits.append((o, t))
        del c
    if not hits:
        print("NO MATCH", key)
        return
    c = Content(key, *hits[0])
    rec = {"key": key, "my (order, torsion) that match": hits, "states in one list only": explain(c, pub), "published (order, torsion)": c.pub.get("engine (order of planes, torsion)"), "conjugate names": c.sign, "group": c.group(), "matter": c.matter(), "anomalies": c.anomaly(), "charges": c.integral(), "energies": c.tachyons(), "cubic Q u H_u": cubic(c)}
    if key != "28":
        m, g, x = c.pub, rec["group"], rec["matter"]
        rec["as published"] = {"group": g["factors"] == sorted(m["gauge group [roots/level/short roots]"].split()), "rank": g["rank"] == m["total rank"], "extra roots": g["roots with SM charge beyond the SM"] == m["roots with SM charge beyond the SM"], "separate factor": g["SM a separate factor"] == m["SM a separate factor"],
                               "pairs": x["extra pairs"] == m["extra pairs (l1, l2, 2T, 6Y)"], "number of pairs": sum(x["extra pairs"].values()) == m["P"], "Q, u, H_u": rec["cubic Q u H_u"]["numbers Q, u, H_u"] == m["cubic top by charges"]["Q, u, H_u"], "cubic": rec["cubic Q u H_u"]["coupled H_u (theta, phi sector; rank; entries)"] == sorted(m["cubic top by charges"]["coupled H_u (sector, rank, entries)"])}
        rec["published cubic"] = m["cubic top by charges"]
    rec["own tests"] = {"three families, nothing else": x3(rec["matter"]["net"]), "levels 2, 2, 10/3": rec["group"]["levels (colour, weak, Y)"] == ["2", "2", "10/3"], "N = 1": rec["energies"]["gravity multiplet"].get("gravitini, helicity -") == 1 == rec["energies"]["gravity multiplet"].get("gravitini, helicity +"),
                        "no tachyon": rec["energies"]["level-matched states with negative energy"] == 0, "Green-Schwarz": rec["anomalies"]["violations of c = 1/12"] == 0, "Tr Y = 0": rec["anomalies"]["Tr 6Y"] == "0",
                        "integral charges, every level": rec["charges"]["F.Lambda integral"] and all(rec["charges"]["F.U_T integral, F even"]) and rec["charges"]["colour singlets with charge not integral"] == 0 and rec["charges"]["massless F.q mod 1"] == [0]}
    rec["seconds, MB"] = [round(time.time() - t0, 1), round(memory())]
    print(json.dumps(rec, indent=1, default=str))
    if out:
        with open(out, "a", encoding="utf8", newline="\n") as fo:
            fo.write(json.dumps(rec, default=str) + "\n")


def x3(net):
    return net == dict.fromkeys(net, 3) and set(net) == set(SM)


if __name__ == "__main__":
    main(*sys.argv[1:])
