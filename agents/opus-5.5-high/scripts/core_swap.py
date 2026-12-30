# ruff: noqa: E501, E741
r"""core-swap: is the exchange of two equal copies the reason why the class of M1 joins the three forces best?  (report core-swap.md, R13380 to R13399)

No string is generated, no vacuum solved, no mass fitted: the contents that core_lists.py gathers from the stored lists, one loop, conventions of core_honest.py.
need          : what the measured forces ask from the extra pairs, by hand numbers: gaps per level, and the common mass that one octet + one weak triplet would need
classes OUT   : strings of core-lists by class (exchange of M1, other exchanges, copies joined by fields, level one): how many pass each filter
controls OUT  : least spread again (a) without octets and weak triplets, (b) the same pairs at level one, (c) without extra Q, for the 18 sisters and M1; (a) also for every content of level 2 with ours a separate factor -> OUT/controls.json, resumable
loose OUT     : the level-one strings of core-honest without their half charges, and with one octet and one triplet added by hand (not strings: controls of the arithmetic) -> OUT/loose.json
sectors OUT   : in which class A^m B^n of the turn the octets and weak triplets of the 18 and of M1 live (engine of a2cubed_check) -> OUT/sectors.json
save OUT      : data/core_swap.json
quick OUT     : fills OUT from the stored lists, seconds (first command). Left out: strings of a2cubed-wide with our forces inside a larger group, and the long lists of level one and of the 441, whose counts are read from core_lists.json
Run: CORE_DATA=<folder with the stored data> PYTHONPATH=src:agents/opus-5.5-high/scripts python core_swap.py <command> OUT
"""
import json
import subprocess
import sys
import time
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from pathlib import Path

import core_honest as H
import core_lists as C
import numpy as np

HERE = Path(__file__).resolve().parent.parent / "data"
O, T = "(8,1)_0", "(1,3)_0"
CHOSEN = {"a2cubed-wide2", "a2cubed-wide2_b", "a2cubed-wide2_c", "a2cubed-wide20"}     # stored after a rule that asks for pieces that help the forces (F5 and m of local-wide-2.md; S >= 5 and the window of local-wide-20.md)
OTHER = {"z3xz6", "z3xz6-siblings", "larger-groups", "z6ii-rest", "odd-families", "det192", "e6-siblings"}


def stored():
    """data/core_lists.json, from the working tree or from git when the tree is sparse"""
    p = HERE / "core_lists.json"
    return json.loads(p.read_text() if p.exists() else subprocess.run(["git", "show", "HEAD:agents/opus-5.5-high/data/core_lists.json"], capture_output=True, text=True, check=True).stdout)


def group(r):
    t = r["list"]
    if t.startswith("a2cubed") or r["id"] == "M1":
        return "exchange, class of M1"
    if t in OTHER:
        return "exchange, other turns"
    if t == "joined-441" or r["id"] == "M51":
        return "level 2, copies joined by fields"
    assert r["k"][1] == 1, r
    return "level 1"


def load(out):
    """{key: [records]} of the usable contents"""
    G = defaultdict(list)
    for r in C.rows(out):
        if r["x"] and C.usable(r):
            G[C.key(r)].append(r)
    return G


def number(r, q):
    v = {tuple(k[:3]): k[3] for k in r["v"]}
    return sum(k[3] - v.get(tuple(k[:3]), 0) for k in r["x"] if H.name(tuple(k[:3])) == q)


def separate(r, F):
    return not r["v"] and not r.get("note") and bool(F.get(r["id"], (True, None))[0])


def whole(r):
    """free charge of every stored pair whole: Y + (weak - 1)/2 + (colour class)/3"""
    t = {1: 0, 8: 0, 3: 1, 6: 2}
    return all((Fr(k[2]).limit_denominator(60) / 6 + Fr(k[1] - 1, 2) + Fr(t[abs(k[0])], 3)).denominator == 1 for k in r["x"])


def level(r):
    b = sum((m * p for _, m, p in C.terms(r)), np.zeros(3))
    return b / np.array([5 / 3 * r["k"][1], r["k"][1], r["k"][1]])


# ---------- the arithmetic ----------
def need(*_):
    for k2 in (1, 2):
        k = np.array([5 / 3 * k2, k2, k2])
        for ms in (1e8,):
            x = 25 / k2                                                  # only the string scale depends on it, as its square root
            g = H.need(x, ms, k) / k + x
            top = H.top(x)
            print(f"level {k2}, m_S {ms:.0e}, string scale {top:.2e}: 1/alpha per level (Y, weak, colour)", np.round(g, 2), "gaps weak - Y", round(g[1] - g[0], 2), "colour - Y", round(g[2] - g[0], 2), "ratio", round((g[2] - g[0]) / (g[1] - g[0]), 2))
            for n8, n3 in ((1, 1), (2, 3)):
                b = np.array([0, 2 * n3, 3 * n8]) / k2
                z = [(np.abs(g - x0 - b * t).max(), np.exp(-2 * np.pi * t) * top) for x0 in np.arange(1, 45, .05) for t in np.arange(0, 3.5, .02)]
                e, M = min(z)
                print(f"   {n8} octet(s) + {n3} triplet(s) alone, per level {b}: least miss per level {e:.2f} with common mass {M:.1e} GeV")


# ---------- classes ----------
class Skip:
    """stands for the slow engine: a string with forces beyond ours is marked and dropped"""
    def vectors(self, *_):
        return Counter({(1, 1, 6): 1}), Counter(), None


def quick(out):
    """the lists of level 2 and the short ones of level one, in seconds; of a2cubed-wide only the strings with ours a separate factor"""
    Path(out).mkdir(exist_ok=True)
    for n in ("known", "fam78", "wide2", "torsions", "level2", "second", "siblings", "wide"):
        with open(Path(out) / f"{n}.jsonl", "w") as f:
            f.writelines(json.dumps(r) + "\n" for r in C.SOURCES[n](Skip()) if n != "wide" or not r["v"])


def totals():
    """per class, from the counts stored by core-lists: usable contents (those in two lists count twice), below M1, below M1 with ours a separate factor"""
    N = defaultdict(lambda: np.zeros(3, int))
    for n, t in stored()["lists"].items():
        g = "exchange, class of M1" if n.startswith("a2cubed") else "exchange, other turns" if n in OTHER else "level 2, copies joined by fields" if n == "joined-441" else "level 1"
        N[g] += 0 if n == "known" else np.array([t["usable"], t["below M1"], t["below M1, ours a separate factor"]])
    return {g: x.tolist() for g, x in N.items()}


def classes(out):
    G, F, J = load(out), C.facts(), stored()
    below = {q.split(": ", 1)[1]: b for b in J["below M1"] for q in b["ids"]}
    S = defaultdict(lambda: defaultdict(set))
    lost = set(below)
    for q, R in G.items():
        b = next((below[r["id"]] for r in R if r["id"] in below), None)
        lost -= {r["id"] for r in R}
        g = group(R[0])
        assert len({group(r) for r in R}) == 1 or {group(r) for r in R} <= {"level 1"}, [group(r) for r in R]
        sep = any(separate(r, F) for r in R)
        w = all(whole(r) for r in R)
        up = any(F.get(r["id"], (None, None))[1] for r in R)
        adj = number(R[0], O) + number(R[0], T) > 0
        p = level(R[0])
        for n, y in {"contents": True, "separate": sep, "whole": w, "separate and whole": sep and w, "spread below M1": b, "below M1, separate": b and sep, "below M1, separate, whole": b and sep and w, "all filters": b and b["separate factor"] and w and b["one heavy up"],
                     "octet or triplet": adj, "octet or triplet, below M1": adj and b, "separate, octet or triplet": sep and adj, "separate, octet or triplet, below M1": sep and adj and b,
                     "push colour > weak > Y": p[2] > p[1] > p[0], "separate, push colour > weak > Y": sep and p[2] > p[1] > p[0], "separate, one heavy up": sep and up}.items():
            if y:
                S[g][n].add(q)
    N = {g: {n: len(v) for n, v in s.items()} for g, s in S.items()}
    for g, s in N.items():
        print(g, s)
    print("different contents", len(G), "below M1 found", sum(s.get("spread below M1", 0) for s in N.values()), "of", len(J["below M1"]), "ids not rebuilt here", sorted(lost))
    V = defaultdict(lambda: [0, 0])                                      # inside the class of M1, ours separate: what the 18 have and the others do not
    P = defaultdict(list)
    for R in G.values():
        r, g = R[0], group(R[0])
        if not any(separate(x, F) for x in R):
            continue
        p = level(r)
        P[g].append([p[2] - p[0], p[1] - p[0], *p])
        if g != "exchange, class of M1":
            continue
        b = any(x["id"] in below for x in R)
        n8, n3, nq = number(r, O), number(r, T), number(r, "Q")
        for n in ("list stored with a forces rule" if {x["list"] for x in R} <= CHOSEN else "list stored without a forces rule", f"S = 2 Q + octets + triplets {'at least 5' if 2 * nq + n8 + n3 >= 5 else '4 or less'}", f"octets {min(n8, 2):g}", f"triplets {min(n3, 2):g}", f"extra Q {min(nq, 3):g}", f"octets + extra Q {min(n8 + nq, 4):g}", f"push colour - Y {'above 1.5' if p[2] - p[0] > 1.5 else '0 to 1.5' if p[2] > p[0] else 'below 0'}"):
            V[n][0] += b
            V[n][1] += 1
    for n in sorted(V):
        print(f"   {n}: below M1 {V[n][0]} of {V[n][1]}")
    M = {}
    for g, x in P.items():
        x = np.array(x)
        M[g] = {"contents": len(x), "median push per level (colour - Y, weak - Y, Y, weak, colour)": np.round(np.median(x, 0), 2).tolist(), "colour and weak above Y": int((x[:, :2] > 0).all(1).sum())}
        print("  ", g, M[g])
    print("stored totals [usable, below M1, and ours a separate factor]", totals())
    (Path(out) / "classes.json").write_text(json.dumps({"stored totals of core-lists: [usable, below M1, and ours a separate factor]": totals(), "classes": N, "class of M1, separate: [below M1, all]": V, "pushes, ours separate": M}))
    return G, F, below


# ---------- controls ----------
def without(L, names):
    return [t for t in L if t[0] not in names]


def least(L, k):
    if not L:
        return None
    q = {t[0] for t in L}
    s = C.least(L, k, 1e8, False, tie=(O, T) if {O, T} <= q else ())
    return s and round(s[0], 2)


def eighteen():
    return [b["ids"][0].split(": ", 1)[1] for b in stored()["below M1"] if b["separate factor"] and b["one heavy up"]] + ["M1"]


def controls(out):
    p, t0 = Path(out) / "controls.json", time.time()
    D = json.loads(p.read_text()) if p.exists() else {}
    G, F, E = load(out), C.facts(), eighteen()
    J = stored()
    old = {q.split(": ", 1)[1]: b for b in J["below M1"] for q in b["ids"]}
    todo = []
    for R in G.values():
        r = next((r for r in R if r["id"] in E), R[0])
        if r["k"][1] == 2 and (r["id"] in E or any(separate(x, F) for x in R)):
            todo.append(r)
    todo.sort(key=lambda r: r["id"] not in E)
    print(len(todo), "contents")
    for r in todo:
        if r["id"] in D:
            continue
        L, k, k1 = C.terms(r), [10 / 3, 2, 2], [5 / 3, 1, 1]
        d = {"list": r["list"], "pairs": C.show(r), "octets": number(r, O), "triplets": number(r, T), "Q": number(r, "Q"), "per level": np.round(level(r), 2).tolist(), "spread": least(L, k), "without octets and triplets": least(without(L, (O, T)), k)}
        if r["id"] in E:
            d |= {"same pairs at level one": least(L, k1), "without extra Q": least(without(L, ("Q",)), k), "stored": old.get(r["id"], {}).get("tied")}
            print(r["id"], d, flush=True)
        D[r["id"]] = d
        if time.time() - t0 > C.SECONDS:
            break
    D = {r["id"]: D[r["id"]] for r in todo if r["id"] in D}
    p.write_text(json.dumps(D))
    print("done", len(D), "of", len(todo), f"{time.time() - t0:.0f} s")
    m = next((d["spread"] for i, d in D.items() if i == "M1"), 5.4)
    ok = lambda s: s is not None and s < m                               # noqa: E731
    c = Counter((bool(d["octets"] or d["triplets"]), ok(d["spread"]), ok(d["without octets and triplets"])) for i, d in D.items() if i != "M1")
    for z, n in sorted(c.items()):
        print("with octet or triplet {} | below M1 {} | still below without them {}:".format(*z), n)


def loose(out):
    """the level-one strings of core-honest without their colourless weakless half charges, and without extra d"""
    D = {}
    for r in C.rows(out):
        if r["list"] != "known" or not C.usable(r) or r["k"][1] != 1:
            continue
        L, k = C.terms(r), [5 / 3, 1, 1]
        X = without(L, ("(1,1)_1/2",))
        f = lambda L, k=k: np.round(sum(m * p for _, m, p in L) / np.array(k), 1).tolist()                                     # noqa: E731
        D[r["id"]] = {"push": f(L), "spread": least(L, k), "push without half charges": f(X), "spread without half charges": least(X, k), "spread with one octet and one triplet added": least([*L, (O, 1, H.push((8, 1, 0))), (T, 1, H.push((1, 3, 0)))], k)}
        print(r["id"], D[r["id"]], flush=True)
    (Path(out) / "loose.json").write_text(json.dumps(D))


# ---------- where the difference comes back ----------
def sectors(out):
    fam, E, J = C.Family(), eighteen(), {}
    W = {m["key"]: m for t in ("wide2.json", "wide2_b.json", "wide2_c.json", "wide20.json", "a2cubed_wide.json") for m in C.load(t)["models"][::-1]}
    W["M1"] = W["551D40AD725A"]
    for n in E:
        q = n.split(":")[0]
        m = W[q]
        eng = list(m.get("engine (order of planes, torsion)") or (m["order"], m["torsion"]))
        if ":" in n:
            print(n, "other torsion: label", n, "engine of the parent", eng)
            eng = [int(n.split(":")[1]), int(n.split(":")[2])]
        *_, st = fam.vectors(str(m["case"]), m["432 h"], m["432 s"], m["432 frame a, b, w, F"], *eng)
        a, b, w, f = st.fr
        y, ip, c, no = f - (4 * a + 2 * b) / 3 - w, st.lat.ip, {O: Counter(), T: Counter()}, set()
        # states q with the weights of the highest component of an octet or of a weak triplet, no hypercharge
        for g, x in st.sp.sector_of.items():
            for z, k in x.items():
                v = np.array(z, float) / 432
                l = [round(float(2 * ip(v, s)), 3) for s in (a, b, w)] + [round(float(6 * ip(v, y)), 3)]
                if np.abs(v).max() < 1e-9:
                    continue
                k = k - (st.sp.gauge[z] if g == (0, 0) else 0)            # the gauginos
                if k and l in ([1, 1, 0, 0], [0, 0, 2, 0]):
                    no.add((g[0] % 2, round(float(ip(v, v)), 3)))        # length squared kept by the exchange: 1 would be the current of one copy, 5/3 in M1 is 3 x 3bar and 2 x 2 with other charges (core-octet)
                if l == [1, 1, 0, 0]:
                    c[O][str(g)] += k
                if l == [0, 0, 2, 0]:
                    c[T][str(g)] += k
        J[n] = {"label": [m["case"], *eng], "octets by class (m, n)": {g: k for g, k in c[O].items() if k}, "triplets by class (m, n)": {g: k for g, k in c[T].items() if k}, "(class with the exchange, length squared)": sorted(no)}
        print(n, J[n], flush=True)
    (Path(out) / "sectors.json").write_text(json.dumps(J))


def save(out):
    R = {n: json.loads((Path(out) / f"{n}.json").read_text()) for n in ("classes", "controls", "loose", "sectors")}
    J = {"what": "core-swap: usable contents of core-lists by class and filter; least spread with and without octets and weak triplets; class (m, n) of the turn where each octet or triplet lives", **R}
    R["controls"] = {k: v for k, v in R["controls"].items() if "stored" in v} | {"all with ours a separate factor: [octets, triplets, Q, spread, without octets and triplets]": {k: [v[q] for q in ("octets", "triplets", "Q", "spread", "without octets and triplets")] for k, v in R["controls"].items()}}
    J |= R
    HERE.mkdir(exist_ok=True)
    (HERE / "core_swap.json").write_text(json.dumps(J, separators=(",", ":"), ensure_ascii=False).replace('},"', '},\n"') + "\n")


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
