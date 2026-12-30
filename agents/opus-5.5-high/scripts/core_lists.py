# ruff: noqa: E501, E741
r"""core-lists: the forces filter of core-honest over every string already stored  (report core-lists.md, R13100 to R13119)

No string is generated and no vacuum solved: only the stored contents, or the stored label and the spectrum rebuilt from it.
gather NAME OUT : contents of one stored list -> OUT/NAME.jsonl    (names: see SOURCES)
sieve OUT       : least spread heavy / light (core_honest.spread, miss 0.5, m_S = 1e8 GeV, gauginos 3 TeV) of every different content -> OUT/sieve.json, resumable, stops after SECONDS
check OUT       : M1, M51, M56, M60 and the others of core_honest.json through this code
table OUT       : counts and order;   save OUT: small file data/core_lists.json (needs OUT/independent.json, the summary of wide2b_spectrum.py on the first five; section 2 of the report)
A content: {"list", "id", "k": levels (Y, weak, colour), "x": [[colour, weak, 6Y, extra pairs]], "v": [[..., pairs of broken vectors]], "note"}.  x counts the pairs BEFORE broken vectors eat theirs, without one Higgs pair.
Run: CORE_DATA=<folder with the stored data> PYTHONPATH=src:agents/opus-5.5-high/scripts python core_lists.py <command> ...
"""
import json
import os
import re
import sys
import time
from ast import literal_eval
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

import core_honest as H
import numpy as np

DATA = H.DATA
SECONDS = float(os.environ.get("SECONDS_", 55))
load = lambda f: json.loads((DATA / f).read_text())                      # noqa: E731
lines = lambda f: [json.loads(x) for x in open(DATA / f)]                # noqa: E731
SHORT = {"Q": (3, 2, 1), "u": (3, 1, 4), "d": (3, 1, -2), "L": (1, 2, 3), "e": (1, 1, 6), "X": (3, 2, -5), "O": (8, 1, 0), "T": (1, 3, 0), "octet": (8, 1, 0), "triplet": (1, 3, 0), "H": (1, 2, 3), "W": (1, 3, 0), "8": (8, 1, 0)}
L2 = (10 / 3, 2, 2)


COLOUR = {(0, 0): 1, (1, 0): -3, (0, 1): 3, (1, 1): 8, (2, 0): -6, (0, 2): 6}      # the stored contents call Q (0, 1, 1, 1)


def nice(y):
    return int(round(y)) if abs(y - round(y)) < 1e-3 else float(Fraction(y).limit_denominator(60))


def kind(k):
    """(l1, l2, 2T, 6Y) or a short name -> (colour, weak, 6Y), the member with colour 3, 6 or with 6Y > 0"""
    if k in SHORT:
        return SHORT[k]
    a, b, t, y = literal_eval(k) if isinstance(k, str) else k
    r = (COLOUR[a, b], t + 1, nice(y))
    n = r[0]
    return H.conj(r) if n in (-3, -6) or (n in (1, 8) and r[2] < 0) else r


def rec(name, i, k, x, v=(), **more):
    x, v = Counter(dict(x)), Counter(dict(v))
    return {"list": name, "id": i, "k": [round(float(t), 5) for t in k], "x": sorted([*a, n] for a, n in x.items() if n), "v": sorted([*a, n] for a, n in v.items() if n)} | more


def tally(d, higgs=0):
    out = Counter()
    for a, n in d.items():
        out[kind(a)] += n
    out[1, 2, 3] -= higgs
    return out


# ---------- strings like M1: contents are stored; broken vectors rebuilt from the stored label when only their number is ----------
class Family:
    def __init__(self):
        import a2cubed_check_models as cm
        import a2cubed_lattices as al
        self.cm, self.cases, self.at = cm, {str(k): c for k, c in enumerate(al.cases().values())}, {}

    def vectors(self, case, h, s, frame, order, torsion):
        """pairs of broken charged vectors and the extra pairs of the spectrum"""
        from a2cubed_check_left import Left
        from a2cubed_wide_filters import Study, pairs
        if case not in self.at:
            b = self.cases[case]
            lat = Left(b.kinds, b.code.tolist(), b.perm, b.sign)
            self.at[case] = lat, self.cm.glue_vectors(lat)
        lat, R = self.at[case]
        st = Study(lat, {"h": h, "s": s, "frame": frame}, order, torsion, R)
        return self.roots(st), tally(pairs(st.cont)[1]), st

    def roots(self, st):
        r, ip = self.cm.factors(st.sp)[1], st.lat.ip
        a, b, w, f = st.fr
        y = f - (4 * a + 2 * b) / 3 - w
        t = np.c_[2 * ip(r, a), 2 * ip(r, b), 2 * ip(r, w), 6 * ip(r, y)]
        assert np.abs(t - np.round(t)).max() < 1e-4
        ours = (np.abs(t[:, 3]) < 1e-4) & (np.abs(t[:, :3]).max(1) > .5)
        t = np.round(t).astype(int)
        c = Counter(map(tuple, t[np.abs(t).max(1) > 0].tolist()))
        for z in ((2, -1, 0, 0), (-1, 2, 0, 0), (1, 1, 0, 0), (-2, 1, 0, 0), (1, -2, 0, 0), (-1, -1, 0, 0), (0, 0, 2, 0), (0, 0, -2, 0)):
            c[z] -= 1
        assert min(c.values()) >= 0 and ours.sum() >= 8
        c = +c
        # colour or weak adjoints among the broken ones would need their zero weights
        z = np.array([k for k, n in c.items() for _ in range(n)]).reshape(-1, 4)
        add = [[0, 0, 0, 0]] * (2 * c[1, 1, 0, 0] + c[0, 0, 2, 0])
        z = np.vstack([z, np.array(add).reshape(-1, 4)]).astype(int)
        return Counter(H.pairs(H.irreps(z), {}, 0)[0]) if len(z) else Counter()


def fam78(F):
    for k, r in load("a2cubed_filters_all.json").items():
        f = r["forces"]
        v = tally(f["vectors"])                                         # stored after the vectors ate theirs and without a Higgs pair
        yield rec("a2cubed-78", f"content {k}", L2, tally(f["pairs"]) + v, v, note="missing Goldstone pairs" if f["pairs missing to be eaten"] else "")


def wide(F, lo=0, hi=400):
    done = {k for k in load("a2cubed_filters_all.json")}
    for m in load("a2cubed_wide.json")["models"][lo:hi]:
        if m["key"] in done:                                            # the same content is in fam78, with its broken vectors
            continue
        x, v, n = tally(m["extra pairs (l1, l2, 2T, 6Y)"]), Counter(), ""
        if m["roots with SM charge beyond the SM"]:
            v, y, _ = F.vectors(m["case"], m["432 h"], m["432 s"], m["432 frame a, b, w, F"], *m["engine (order of planes, torsion)"])
            n = "" if y == x else "the rebuilt content differs"
        yield rec("a2cubed-wide", m["key"], L2, x, v, note=n)


def wide2(F):
    f = lambda s, both: tally({f"({k})": int(n) / (2 if both else 1) for k, n in (q.split(":") for q in s.split())})        # noqa: E731
    for t in ("wide2.json", "wide2_b.json", "wide2_c.json", "wide20.json"):
        for m in load(t)["models"]:
            v = f(m["extra vectors"], True)
            if any(k[0] in (8,) or k == (1, 3, 0) for k in v):
                v = Counter({k: n * 2 if H.real(k) else n for k, n in v.items()})
            yield rec("a2cubed-" + t.split(".")[0], m["key"], L2, f(m["pairs left"], False) + v, v)


def torsions(F):
    """same labels, other torsion"""
    for k, r in load("other_torsions_filters.json").items():
        f = r["forces"]
        v = tally(f["vectors"])
        yield rec("a2cubed-torsions", k, L2, tally(f["pairs"]) + v, v, note="missing Goldstone pairs" if f["pairs missing to be eaten"] else "")


def kind_signed(k):
    a, b, t, y = literal_eval(k)
    return COLOUR[a, b], t + 1, nice(y)


# ---------- other strings with colour and weak force at level 2 ----------
def level2(F):
    for r in load("z3xz6.json")["three families"]:
        c = Counter({kind_signed(k): n[0] for k, n in r["multiplets (l1, l2, 2T, 6Y): [left, conjugate]"].items()})
        for k, n in r["multiplets (l1, l2, 2T, 6Y): [left, conjugate]"].items():
            if H.conj(kind_signed(k)) != kind_signed(k):
                c[H.conj(kind_signed(k))] = n[1]
        if c[3, 2, 1] < c[-3, 2, -1]:
            c = Counter({H.conj(k): n for k, n in c.items()})
        yield rec("z3xz6", r["row"]["case"], (r["row"]["kY"], *r["row"]["levels"]), H.pairs(c)[0], note=f"SM roots beyond ours {r['roots with SM charge beyond the SM']}" if r["roots with SM charge beyond the SM"] else "")
    for t, f in (("z3xz6-siblings", load("z3xz6_siblings.json")["rows"]), ("larger-groups", load("larger_groups.json"))):
        for i, r in enumerate(f):
            if not r.get("pairs"):
                yield rec(t, f"{i} {r['model']}", (r["kY"], *r["levels"]), {}, note="fails before the pairs are stored")
                continue
            u = 6 / r["charge unit"]
            g = lambda d, u=u: {(*literal_eval(k)[:3], literal_eval(k)[3] * u): n for k, n in d.items()}                 # noqa: E731
            v = tally(g(r.get("eaten") or {}))
            x = tally(g(r["pairs"]), 1) + v
            yield rec(t, f"{i} {r['model']}", (r["kY"], *r["levels"][::-1]), x, v, note="" if r["fails"] is None else "fails: " + str(r["fails"]))
    for r in load("z6ii_forces_contents.json"):
        v = Counter({kind(k): 0 for k in r["vectors"]})
        w = r["extra vector weights"]
        yield rec("z6ii-rest", r["content"], L2, tally(r["pairs"]), v, note=f"broken vectors {r['vectors']} {w}" if r["vectors"] else "")
    for i, m in enumerate(load("odd_families_z6i.json")["models"]):
        yield rec("odd-families", i, L2, tally(m["pairs"], 1) + Counter({(1, 3, 0): sum(m["weak triplets by sector"].values())}), note="" if not m["other roots with SM charge"] else "broken vectors")
    S, seen = load("det192_tests.json")["scan"], load("index_audit.json")["three families at (2, 2, 10/3)"]
    for r in S:
        if "extras after" not in r:
            continue
        b, a = tally(seen[r["row"]]["pairs before breaking"], 1), tally(r["extras after"], 1)
        v = b - a
        ok = not (a - b) and r["unbroken"] == 12
        yield rec("det192", f"{r['model']} row {r['row']}", L2, b, v, note="" if ok else f"{r['unbroken']} forces left" if not (a - b) else "after exceeds before")


# ---------- level one, spectrum rebuilt from the stored label ----------
def scaled(P, M):
    """components (a, b, w, 6Y s) and s, the least number that makes every 6Y s whole"""
    y = 6 * P @ M.Y
    s = next(s for s in range(1, 2000) if np.abs(s * y - np.round(s * y)).max() < 2e-3 * s**.5)
    return np.round(np.c_[P @ np.atleast_2d(M.c).T, P @ np.atleast_2d(M.w)[0], s * y]).astype(int), s


def content(M):
    x, s = scaled(np.array(M.P), M)
    r = Counter({(a, b, nice(y / s)): n for (a, b, y), n in H.irreps(x).items()})
    E, left = H.pairs(r)
    g, t = scaled(np.array(M.g), M)
    assert not np.abs(g[np.abs(g[:, 3]) > 0]).any()
    more = np.abs(g[:, :3]).any(1).sum()
    return (2 * float(M.Y @ M.Y), 1, 1), E, f"left over {left}" if left else "" if more == 8 else f"{more} coloured or weak roots"


def rows_one():
    """(list, id, tag, row)"""
    for r in load("forces_filter.json")["pass both"]:
        yield "forces-filter", r["list"], r
    for r in load("guarded_build_lists.json")["rows"]:
        yield "guarded-build", r["list"], r
    for r in load("sixth_lattices.json")["survivors"]:
        yield "sixth-lattices", r["tag"], r | {"c": r["colour"], "w": r["weak"], "kY": r["k_Y"]}
    for r in load("low_ky_strings.json")["pass"]:
        yield "low-ky", r["lattice"], r
    for r in load("low_ky2_a4_screen.json")["strings"]:
        yield "low-ky-2", "a4", r
    for t, R in load("one_heavy_lists.json")["screens"].items():
        for r in R:
            if "y" in r:
                yield "one-heavy", "a5" if "A5" in t else "a4", {"c": None} | r


def one(F, only=None):
    from sixth_lattices_tests import model
    from sixth_susy_yukawa import Model  # noqa: F401
    for n, tag, r in rows_one():
        if only and n not in only:
            continue
        i = f"{tag} {' '.join(map(str, r.get('V', [])))} c{r.get('c')} w{r.get('w')} kY {r['kY']}"
        if tag not in ("a2", "a4", "a5", "d4"):
            yield rec(n, i, (r["kY"], 1, 1), {}, note="e6 list: not rebuilt")
            continue
        M = None
        for c in ([r["c"]] if r["c"] else [[a, b] for a in range(5) for b in range(3)]):
            try:
                M = model(tag, r | {"c": c, "y": np.array(r["y"]), "V": tuple(r["V"])})
                break
            except (AssertionError, IndexError, ValueError, KeyError):
                continue
        if M is None:
            yield rec(n, i, (r["kY"], 1, 1), {}, note="not rebuilt")
            continue
        k, x, note = content(M)
        yield rec(n, i, k, x, note=note)


def daughters(F):
    """M43 daughters: the 21 with a label in the repository, and the 225 contents of the same screen when its output is still there"""
    from one_heavy_children_screen import build
    from sixth_lattices_tests import model
    d = load("m43_shift.json")
    p, more = d["parent"], Path(os.environ.get("M43_SCREEN", "/none"))
    M = model("d4", p | {"y": np.array(p["y"]), "V": tuple(p["V"])})
    for r in d["daughters"]:
        k, x, note = content(build(M.L, tuple(p["V"]), np.array(r["l"]), r["k"], M.c, M.w, np.array(r["Y"])))
        yield rec("m43-daughters", f"daughter {r['content']}", k, x, note=note)
    if more.exists():
        for i, r in enumerate(json.loads(more.read_text())):
            k, x, note = content(build(M.L, tuple(p["V"]), np.array(r["l"]), r["k"], M.c, M.w, np.array(r["Y"])))
            assert [int(z) for z in r["extra Q u d e, Hu"]][2] == Counter(x)[3, 1, -2] and r["kY"] == d["screen"][i]["kY"]
            yield rec("m43-screen", f"content {i}", k, x, note=note)
    m = load("m46_children.json")
    p = m["parents"][0]
    M = model("a4", p | {"y": np.array(p["y"]), "V": tuple(p["V"])})
    for i, r in enumerate([m["C1"], *m["screened contents that break B - L (at most 16 parities with D = 0 tried)"]]):
        k, x, note = content(build(M.L, tuple(p["V"]), np.array(r["l"]), r["k"], M.c, M.w, np.array(r["Y"])))
        yield rec("m46-daughters", f"content {i}", k, x, note=note)


def rung(F, lo=0, hi=561):
    """version B, zero or one rung below zero: the 561 readings of core_rung.json; the place of colour and weak force found again from Y"""
    import core_direct as C
    from core_rung import states
    from nosusy_z3_class import algebra
    L, last = {}, None
    for r in load("core_rung.json")[lo:hi]:
        t = r["lattice"]
        L.setdefault(t, C.Lattice(t))
        if (t, r["V"]) != last:
            _, P, I = states(L[t], r["V"])
            n = (P * P).sum(1)
            g0 = (I[:, 0] == 0) & (I[:, 1] == 0) & (I[:, 2] == 0) & (I[:, 3] == 0) & (n > 1)
            last, al = (t, r["V"]), algebra(P[g0])
            x, ch = C.chirals(L[t], [{tuple(l): k for k, (l, _) in enumerate(L[t].lab[u])}[tuple(z)] for u, z in zip(L[t].T, r["V"], strict=True)])
            g = C.gauge(L[t], x)
        Y, hit = np.array(r["Y"]), {}
        fr = [s for _, s in al if np.abs(s @ Y).max() < 1e-4]
        for c in fr:
            for w in fr:
                if len(c) != 2 or len(w) != 1:
                    continue
                M = type("M", (), {})()
                M.P, M.g, M.Y, M.w = np.array([q[0] for q in ch]), g, Y, w
                for M.c in (c, c[::-1]):
                    try:
                        k, x, note = content(M)
                    except (AssertionError, StopIteration):
                        continue
                    z = r["numbers"]
                    if not note and [x.get(q, 0) for q in ((3, 2, 1), (3, 1, 4), (3, 1, -2), (1, 1, 6))] == [z[q] for q in ("Qb", "xu", "xd", "xe")] and x.get((1, 2, 3), 0) == z["Hu"] - 1:
                        hit[json.dumps(sorted(map(str, x.items())))] = k, x
        if not hit:
            yield rec("version-B", f"{t} {r['small']}", (r["k_Y"], 1, 1), {}, note="not rebuilt")
        for k, x in hit.values():
            yield rec("version-B", f"{t} {r['small']}", k, x, note="", up1=r["numbers"]["up1"], loose=r["numbers"]["loose"], n=r["n"])


def second(F):
    """order 3 alone: pairs stored in full"""
    K = {"(3,1)": (3, 1), "(1,2)": (1, 2), "(1,1)": (1, 1), "(3,2)": (3, 2)}
    for t, e in load("core_second2.json").items():
        if not isinstance(e, dict) or "control" in t:
            continue
        for r in e["list"]:
            for s in r["sol"]:
                x = Counter({(*K[n], nice(-y if n == "(3,1)" and y in (2, -4) else y)): m for n, y, m, _ in s["pairs"]})
                yield rec("order-3-alone", f"{t} {r['v']}", (5 / 3 if abs(s["kY"] - 5 / 3) < 1e-3 else s["kY"], 1, 1), x)


def shifted(F):
    for r in load("z4r_shift.json")["clean strings"]:
        c = Counter({kind_low(k): n for k, n in r["content"]})
        E, left = H.pairs(c)
        yield rec("z4r-shift", f"row {r['row']}", (r["kY"] if abs(r["kY"] - 5 / 3) > 1e-3 else 5 / 3, *r["levels"]), E, note=f"left over {left}" if left else "")


def kind_low(k):
    """lowest weight -> kind"""
    a, b, w, y = literal_eval(k)
    n = {(0, 0): 1, (0, 1): 3, (0, -1): -3}[a, b]
    return n, abs(w) + 1, nice(y)


# ---------- the 441: levels (2, 2, 10/3), two copies of colour and of the weak force joined ----------
def joined(F, lo=0, hi=441):
    from core_families import readings, residue
    from core_families_model import FAMILY as FM
    from core_families_states import sm_labels
    from core_level2_orders import load as build
    rows, scan = load("core_families_h.json"), {r["n"]: r for r in load("core_level2_scan.json")}
    X = {k: 3 * n for k, n in FM.items()}
    os.chdir(DATA.parent / "scripts")
    bad = set()
    for n in sorted(scan):
        if not lo <= n < hi or not scan[n]["joined"]:
            continue
        S, _, M = build(rows[n])
        readings(S, levels=[(2, 2)])
        seen, R = set(), S.roots()
        for _, _, kY, A, B, W in S.three:
            z = np.abs(np.c_[sum(M.P @ x.T for x in A), sum(M.P @ y for y in B), M.P @ W]).max(1) < 1e-6
            N = M.P[z]
            if min(int((np.abs(N @ x) > .5).any(1).sum()) for x in (A[0].T, B[0][:, None])) == 0:
                continue
            q = residue(S, A, B, W)
            if q not in (X, {k: -m for k, m in X.items()}):
                continue
            lab = np.array(sm_labels(M.P, A, B, W))
            r = Counter(map(tuple, lab.tolist()))
            g = 1 if r.get((0, 1, 1, 1), 0) > r.get((1, 0, 1, -1), 0) else -1

            def f(x, g=g):
                a, b, w = x[:, :3].T
                return np.c_[x[:, :3], 6 * g * x[:, 3] + 3 * w + 2 * (2 * a + b)].astype(int)
            for s in (g, -g):                                            # the overall sign of the last label is fixed by the three families
                try:
                    c = H.content({"x": f(lab, s), "g": np.vstack([f(np.array(sm_labels(R, A, B, W)), s), np.zeros((60, 4), int)]), "susy": True})      # room for the zero weights of every broken adjoint; what is left over is neutral
                except AssertionError:
                    c = None
                if c and not c[1]:
                    break
            if c is None or c[1]:
                if n in bad:
                    continue
                bad.add(n)
                yield rec("joined-441", f"row {n}", (kY, 2, 2), {}, note="reading not understood")
                continue
            key = json.dumps(sorted((a, m) for a, m, _ in c[0]))
            if key in seen:
                continue
            seen.add(key)
            v = Counter({un(a[2:]): m for a, m, _ in c[0] if a.startswith("V ")})
            x = Counter({un(a): m for a, m, _ in c[0] if not a.startswith("V ")}) + Counter()
            yield rec("joined-441", f"row {n}", (10 / 3, 2, 2), {k: x[k] + v[k] for k in {*x, *v}}, v, joined=len(scan[n]["joined"]), HQu=max(o["HQu"] for o in scan[n]["joined"]))


def un(s):
    for k, v in H.NAMES.items():
        if v == s:
            return k
    a, w, sg, q = re.match(r"\((-?\d+),(\d+)\)_(-?)(.+)", s).groups()
    return int(a), int(w), nice(float(Fraction(q)) * 6 * (-1 if sg else 1))


def siblings(F):
    """E6 siblings: pairs stored, broken vectors with our charges not stored"""
    for r in load("e6_siblings_screen.json"):
        yield rec("e6-siblings", f"{r['model']} {r['doublets']}", L2, tally(r["extra"], 1), note="broken vectors not stored")


def known(F):
    for n, o in load("core_honest.json")["strings"].items():
        if n == "M57":
            continue
        v = Counter({un(a[2:]): m for a, m, _ in o["pairs"] if a.startswith("V ")})
        x = Counter({un(a): m for a, m, _ in o["pairs"] if not a.startswith("V ")})
        yield rec("known", n, o["k"], {k: x[k] + v[k] for k in {*x, *v}}, v, old=o["scale"]["1e+08"]["least heavy / light"])


SOURCES = {f.__name__: f for f in (known, fam78, wide, wide2, torsions, level2, one, daughters, rung, second, shifted, joined, siblings)}


def gather(name, out, *a):
    out, t0 = Path(out), time.time()
    out.mkdir(exist_ok=True)
    F, p, n, c = Family() if name in ("wide",) else None, out / f"{'-'.join((name, *a)).replace(' ', '')}.jsonl", 0, Counter()
    with open(p, "w") as f:
        for r in SOURCES[name](F, *[int(x) if x.isdigit() else x.split(",") for x in a]):
            f.write(json.dumps(r) + "\n")
            f.flush()
            n += 1
            c[r["list"], r.get("note", "")[:40]] += 1
    print(name, n, dict(c), f"{time.time() - t0:.0f} s", flush=True)


# ---------- the filter ----------
def terms(r):
    v = {tuple(k[:3]): k[3] for k in r["v"]}
    L = [(H.name(tuple(k[:3])), k[3] - v.get(tuple(k[:3]), 0), H.push(tuple(k[:3]))) for k in r["x"]]
    L += [("V " + H.name(k), n, -2 * H.push(k)) for k, n in v.items()]
    return [t for t in L if np.abs(t[2]).max() and t[1]]


def least(L, k, ms, full, **a):
    """core_honest.spread, on a coarse grid of 1/alpha and then on the full one around its best point; full: the whole grid"""
    G = H.GRID
    if full:
        return H.spread(L, k, ms, **a)
    try:
        H.GRID = G[::5]
        s = H.spread(L, k, ms, **a)
        if s is None:
            H.GRID = G
            return H.spread(L, k, ms, **a)
        H.GRID = G[np.abs(G - s[1]) < 2.6]
        return H.spread(L, k, ms, **a)
    finally:
        H.GRID = G


def test(r, ms=1e8, full=False):
    """(spread, 1/alpha), the same with octet and weak triplet of equal mass, best single mass (miss, mass), push per level"""
    L, k = terms(r), r["k"]
    k = [5 / 3 if abs(k[0] - 5 / 3) < 2e-3 else 10 / 3 if abs(k[0] - 10 / 3) < 2e-3 else k[0], *k[1:]]
    b = sum((m * p for _, m, p in L), np.zeros(3))
    if min(m for _, m, _ in L) < 0:
        return {"bad": "a broken vector has no pair to eat"}
    s = least(L, k, ms, full)
    q = {t[0] for t in L}
    t = least(L, k, ms, full, tie=("(8,1)_0", "(1,3)_0")) if {"(8,1)_0", "(1,3)_0"} <= q and s else s
    o = min((*H.one_mass(L, k, ms, M), M) for M in 10**np.arange(8, 18.1, .5))
    return {"spread": s and [s[0], s[1]], "tied": t and [t[0], t[1]], "one": [o[0], o[2]], "per level": np.round(b / np.array(k), 3).tolist(), "light": s and min(s[2].values())}


def full(out, n="60"):
    """the best n again on the whole grid of 1/alpha"""
    p = Path(out) / "sieve.json"
    D, t0, w = json.loads(p.read_text()), time.time(), 0
    R = {key(r): r for r in rows(out)}
    for k in sorted((k for k, z in D.items() if z.get("spread")), key=lambda k: D[k]["spread"][0])[:int(n)]:
        z = test(R[k], full=True)
        w = max(w, abs(z["spread"][0] / D[k]["spread"][0] - 1))
        D[k] = z
    p.write_text(json.dumps(D))
    print("whole grid:", n, "largest relative change", w, f"{time.time() - t0:.0f} s")


def key(r):
    """what the test sees: levels and pushes (colour or its conjugate gives the same)"""
    return json.dumps([[round(float(k), 4) for k in r["k"]], sorted([float(m), np.round(p, 4).tolist()] for _, m, p in terms(r))])


def rows(out):
    return [json.loads(l) for p in sorted(Path(out).glob("*.jsonl")) for l in open(p)]


def usable(r):
    k = r["k"]
    return abs(k[0] / k[1] - 5 / 3) < 2e-3 and k[1] == k[2]


def sieve(out, which="usable"):
    p, t0 = Path(out) / "sieve.json", time.time()
    D = json.loads(p.read_text()) if p.exists() else {}
    R = {key(r): r for r in rows(out) if r["x"] and (usable(r) or which == "all")}
    todo = [k for k in R if k not in D]
    print(len(R), "different contents,", len(todo), "to do", flush=True)
    for k in todo:
        D[k] = test(R[k])
        if time.time() - t0 > SECONDS:
            break
    p.write_text(json.dumps(D))
    print("left", sum(k not in D for k in R), f"{time.time() - t0:.0f} s", flush=True)


def check(out):
    D = json.loads((Path(out) / "sieve.json").read_text())
    for r in rows(out):
        if r["list"] == "known":
            z = D.get(key(r)) or test(r)
            print(f"{r['id']:4s} stored {r['old'] and round(r['old'][0], 2)} here {z['spread'] and round(z['spread'][0], 2)} tied {z['tied'] and round(z['tied'][0], 2)} one mass {np.round(z['one'][0], 2)} per level", z["per level"])


def show(r):
    v = {tuple(k[:3]): k[3] for k in r["v"]}
    return ", ".join(f"{k[3] - v.get(tuple(k[:3]), 0):g} {H.name(tuple(k[:3]))}" for k in r["x"]) + (" | broken " + ", ".join(f"{n:g} {H.name(k)}" for k, n in v.items()) if v else "")


def table(out, top="25"):
    D, G = json.loads((Path(out) / "sieve.json").read_text()), defaultdict(list)
    for r in rows(out):
        G[r["list"]].append(r)
    for n, R in G.items():
        z = [D[key(r)] for r in R if key(r) in D]
        s = sorted(q["spread"][0] for q in z if q.get("spread"))
        print(f"{n:18s} strings {len(R):4d} | contents {len({key(r) for r in R}):4d} | tested {len({key(r) for r in R if key(r) in D}):4d} | no solution {sum('spread' in q and q['spread'] is None for q in z):3d} | least", [round(x, 1) for x in s[:4]], "| below 5.4:", sum(x < 5.4 for x in s), "| notes", dict(Counter(r.get("note", "") for r in R).most_common(4)))
    seen = {}
    for r in rows(out):
        z = D.get(key(r))
        if z and z.get("spread"):
            seen.setdefault(key(r), (z["spread"][0], r, z, []))[3].append(f"{r['list']}: {r['id']}")
    for s, r, z, who in sorted(seen.values(), key=lambda t: t[0])[:int(top)]:
        print(f"{s:6.2f} tied {z['tied'] and round(z['tied'][0], 2)} one {z['one'][0]:.2f} x {z['spread'][1]} light {z['light']:.0e} k {r['k']} per level {z['per level']} | {show(r)} | {r.get('note', '')} | {who[:4]} ({len(who)})")


FIVE = ("7FC8358B7819", "FA28429A66F1", "58BFA92ACD0F", "8F71D8187AE6", "C20-D6AABBF9")
MORE = ("D1275E86375F", "C20-EDCD2151", "F8DD76DEDA0D", "69C078D17D3F", "M1")


def vary(out):
    """the first ten with another scale of the partners and a smaller miss; octet and weak triplet of equal mass"""
    R, V = {r["id"]: r for r in rows(out) if r["id"] in FIVE + MORE}, {}
    for n in FIVE + MORE:
        L, k = terms(R[n]), [10 / 3, 2, 2]
        tie = ("(8,1)_0", "(1,3)_0") if {"(8,1)_0", "(1,3)_0"} <= {t[0] for t in L} else ()
        V[n] = {f"{ms:.0e}, {err}": (s := least(L, k, ms, False, tie=tie, err=err)) and [round(s[0], 2), s[1], {q: float(f"{m:.1e}") for q, m in s[2].items()}] for ms, err in ((3e3, .5), (1e6, .5), (1e8, .5), (1e10, .5), (1e11, .5), (1e8, .25))}
        G, H.GRID = H.GRID, H.GRID[H.GRID > 6.4]                          # not more strongly coupled than M1 at its best point
        q = H.spread(L, k, 1e8, tie=tie)
        H.GRID = np.arange(3, 20, .05)
        z = [(H.one_mass(L, k, 1e8, M)[0], M) for M in 10**np.arange(9, 18.01, .05)]
        ok = [M for a, M in z if a <= .5]
        V[n]["one mass: least miss, GeV, window with 0.5"] = [round(min(z)[0], 2), float(f"{min(z)[1]:.1e}"), ok and [float(f"{ok[0]:.1e}"), float(f"{ok[-1]:.1e}")]]
        H.GRID = G
        V[n]["1e+08, 0.5, 1/alpha from 6.5"] = q and [round(q[0], 2), q[1], {a: float(f"{m:.1e}") for a, m in q[2].items()}]
        print(n, {q: v and v[:2] for q, v in V[n].items()}, flush=True)
    (Path(out) / "vary.json").write_text(json.dumps(V))


def facts():
    """what the repository stores on the strings of the class of M1: (Standard Model a separate factor, an H_u with one heavy up quark)"""
    F = {}
    for t, pre in (("a2cubed_filters_all.json", "content "), ("other_torsions_filters.json", ""), ("wide2_filters.json", "")):
        for k, r in load(t).items():
            F[pre + k] = r["Standard Model a factor"], r["yukawas"]["one heavy family"]
    for t in ("wide2.json", "wide2_b.json", "wide2_c.json", "wide20.json"):
        for m in load(t)["models"]:
            F.setdefault(m["key"], (m["kind"] == "S", "1" in m["H_u by rank"]))
    for m in load("a2cubed_wide.json")["models"]:
        F.setdefault(m["key"], (m["SM a separate factor"], "1" in m["cubic top by charges"]["H_u by rank"]))
    return F


def ours(out):
    """the first ten and M1 rebuilt from the stored label by the engine that made the lists (not an independent check): contents, forces left with every neutral field that D = 0 (Cartan part) allows, cubic couplings Q u H_u"""
    F, R, J = Family(), {r["id"]: r for r in rows(out) if r["list"].startswith("a2cubed-") or r["id"] == "M1"}, {}
    W = {m["key"]: m for t in ("wide2.json", "wide2_b.json", "wide2_c.json", "wide20.json") for m in load(t)["models"]}
    W["M1"] = next(m for m in load("a2cubed_wide.json")["models"] if m["key"] == "551D40AD725A")
    for n in FIVE + MORE:
        m, r = W[n], R[n]
        v, x, st = F.vectors(str(m["case"]), m["432 h"], m["432 s"], m["432 frame a, b, w, F"], *(m.get("engine (order of planes, torsion)") or (m["order"], m["torsion"])))
        q = rec("", 0, L2, x, v)
        st.prepare()
        f = st.flat(st.single)
        J[n] = {"same pairs": key(q) == key(r), "D = 0": f["flat"], "rank and roots left": list(map(int, f.get("left", ()))), "neutral fields": len(st.single), "hidden factors (rank, roots)": [[h["rank"], len(h["roots"])] for h in st.hidden], "H_u by rank": st.top()["H_u by rank"], "6Y of all pairs whole": all(float(k[2]).is_integer() for k in r["x"])}
        print(n, J[n], flush=True)
    (Path(out) / "ours.json").write_text(json.dumps(J))


def save(out):
    """data/core_lists.json: every list with its counts, every content below M1, the first ten under other choices"""
    D, F, T, best = json.loads((Path(out) / "sieve.json").read_text()), facts(), {}, {}
    m1 = next(D[key(r)]["tied"][0] for r in rows(out) if r["id"] == "M1")
    for r in rows(out):
        t = T.setdefault(r["list"], {"strings": 0, "contents": set(), "usable": set(), "no masses": set(), "below M1": set(), "below M1, ours a separate factor": set(), "least": None})
        q, z = key(r), D.get(key(r)) if r["x"] and usable(r) else None
        t["strings"] += r["list"] != "joined-441" or r["id"] not in t.setdefault("ids", set())
        t["ids"] = t.get("ids", set()) | {r["id"]}
        t["contents"].add(json.dumps([r["k"], r["x"], r["v"], r.get("note", "") if not r["x"] else ""]))
        if z is None or "bad" in z:
            continue
        t["usable"].add(q)
        if z["spread"] is None:
            t["no masses"].add(q)
            continue
        s = z["tied"][0] if z["tied"] else None
        if s is None:
            continue
        t["least"] = min(t["least"] or 1e99, round(s, 2))
        if s < m1 - 1e-6 and r["list"] != "known":
            sep = not r["v"] and F.get(r["id"], (True, None))[0] and not r.get("note")
            t["below M1"].add(q)
            if sep:
                t["below M1, ours a separate factor"].add(q)
            best.setdefault(q, {"ids": [], "spread": round(z["spread"][0], 3), "tied": round(s, 3), "one mass (miss, GeV)": [round(z["one"][0], 2), float(f"{z['one'][1]:.1e}")], "push per level": z["per level"], "pairs": show(r), "separate factor": sep, "one heavy up": F.get(r["id"], (None, None))[1]})["ids"].append(f"{r['list']}: {r['id']}")
    T = {k: {a: len(b) if isinstance(b, set) else b for a, b in v.items() if a != "ids"} for k, v in T.items()}
    J = {"what": "core-lists: least spread of the extra pairs (miss 0.5, partners 1e8 GeV, gauginos 3 TeV, one loop) of the stored strings; tied = octet and weak triplet of equal mass", "M1": m1, "lists": T, "below M1": sorted(best.values(), key=lambda b: (not b["separate factor"], b["tied"])), "first ten, by partner scale and miss": json.loads((Path(out) / "vary.json").read_text()), "first ten rebuilt": json.loads((Path(out) / "ours.json").read_text()), "first five, independent engine": json.loads((Path(out) / "independent.json").read_text())}
    H.OUT.parent.mkdir(exist_ok=True)
    (H.OUT.parent / "core_lists.json").write_text(json.dumps(J, separators=(",", ":"), ensure_ascii=False).replace('{"ids"', '\n{"ids"') + "\n")
    for k, v in T.items():
        print(k, v)
    print("below M1", len(best), "separate factor", sum(b["separate factor"] for b in best.values()))


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
