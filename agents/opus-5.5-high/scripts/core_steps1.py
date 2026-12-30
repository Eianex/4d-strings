# ruff: noqa: E501
r"""core-steps1: in which step of the turn of M1 = 551D40AD725A does each known particle live, and does the step say which one is heavy?  (report core-steps1.md, R13160 to R13179)

Point: the 37 values of core-fair1 @ 8825d316 (stored set 63, 60.0 on, 124.0 off).  A class A^m B^n is a 'step': right turn (m/6 + n/3, m/6 - n/3, -m/3).
steps    : every candidate Q, u, d, L, e, Higgs with its class, right start and the excitation its spin-0 partner pays; the energy balance is checked for the 272 stored fields
first    : couplings Q u H, Q d L, L e L of three fields: which ones the steps alone allow, and which exist
fixed    : what the selection rules fix at the point to every order (classes modulo the 37 values): who can pair with a mirror
light    : what each light particle is made of, 40 draws of the coefficients that are not known (exact to four fields)
higgs    : the pair tuned light can be more than one: up, down and lepton masses and make-up for each choice, 40 draws
extract  : makes data/core_steps1.json; needs core_fair1.py of that commit and its work files (FAIR = folder of core_fair1.py, WORK and SCRATCH as there) and a full checkout
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_steps1.py [steps first fixed light higgs]     (seconds, repository files only; extract: under a minute)
"""
import json
import os
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

DATA = Path(os.environ.get("CORE_DATA", Path(__file__).resolve().parents[1] / "data"))
OUT = DATA / "core_steps1.json"
DRAWS = 40
BLOCK = {"Q": ("Qb", "Q"), "d": ("db", "d"), "e": ("eb", "e"), "L": ("H", "L"), "yu": ("Q", "u", "H"), "yd": ("Q", "d", "L"), "ye": ("L", "e", "L")}
FAIR1 = [[.489, .0617, .0461], [.88, .0116, .00343], [.449, .0582, .0276], [.834, .0103, .00236], [.464, .0934, .0433], [.47, .267, .0207], [.465, .173, .0546], [.955, .0115, .00279]]     # up couplings stored in core_fair1.json, draws 100 to 107
KIND = {1: "no turn", 2: "halves", 3: "thirds", 6: "sixths"}


def turn(m, n):
    return [min(x % 1, -x % 1) for x in (Fr(m, 6) + Fr(n, 3), Fr(m, 6) - Fr(n, 3), Fr(-m, 3))]


def label(g):
    """class up to its inverse, its order, right start and the excitation that brings the start back to zero"""
    m, n = min(tuple(g), (-g[0] % 6, -g[1] % 3))
    order = next(k for k in (1, 2, 3, 6) if k * m % 6 == 0 and k * n % 3 == 0)
    start = Fr(-1, 2) + sum(turn(m, n)) / 2
    return (f"A{m}B{n}" if m or n else "still"), order, start, -start


def extract():
    sys.path.insert(0, os.environ["FAIR"])
    import core_fair1 as F
    F.load()
    s, m, c = F.At("A"), F.m, F.m.c
    k2 = s.p.t.c                                                             # the vector of a term does not depend on the draw: keep it
    memo, slow = {}, k2.vector
    k2.vector = lambda f, *a: memo[k] if (k := (*f, "|", *a)) in memo else memo.setdefault(k, slow(f, *a))
    use = [k for k in ("Q", "Qb", "u", "d", "db", "e", "eb", "L", "H") if k in F.T]
    fields = {k: [{"name": c.name[j], "class": c.g[j].tolist(), "r": c.r[j].tolist()} for j in F.T[k]] for k in use}
    allowed, order = {}, {}
    for k, z in BLOCK.items():
        rows = [F.T[x] for x in z]
        allowed[k] = [list(i) for i in np.ndindex(*map(len, rows)) if s.red(sum(m.x[r[a]] for r, a in zip(rows, i, strict=True))) == s.w]
        o = {}
        for f, r in s.o[k]:
            i = tuple(x.index(j) for x, j in zip(rows, f, strict=True))
            for i in {i, i[::-1]} if k == "ye" else {i}:                       # noqa: B020, PLW2901
                o[i] = min(o.get(i, 99), len(r))
        order[k] = [[*i, v] for i, v in sorted(o.items())]
    t = F.gr.Terms(str(F.SCR / "L.pkl"), 0, F.nm)
    three = {k: [[*map(int, i)] for i in np.ndindex(*(len(F.T[x]) for x in BLOCK[k])) if len(t.rows(tuple(F.T[x][a] for x, a in zip(BLOCK[k], i, strict=True)), 0))] for k in ("yu", "yd", "ye")}
    mirror = [[c.name[j], [c.name[t.on[i[0]]] for i in t.rows((F.T["Qb"][0], j), 1)]] for j in F.T["Q"]]
    sets = Counter()
    for p in F.P:
        b = m.lattice(F.ct.neu[[F.at[x] for x in p["names"]]])
        sets[" ".join(c.name[j] for j in F.T["Q"] if F.reduce(b, m.x[F.T["Qb"][0]] + m.x[j]) == F.reduce(b, m.t))] += 1
    par = {k: [int(s.c[j] == s.c[F.T[k][0]]) for j in F.T[k]] for k in use}
    draws = []
    for seed in range(100, 100 + DRAWS):
        s.draw(seed)
        draws.append({k: [[float(f"{x:.8g}") for x in (v.real, v.imag)] for v in (s.C[k][tuple(o[:-1])] for o in order[k])] for k in BLOCK})
    OUT.write_text(json.dumps({"point": "core-fair1 A, 8825d316", "on": s.names, "fields": fields, "allowed": allowed, "order": order, "three fields": three, "mirror Q": mirror, "heavy Q in the 80 sets": dict(sets), "same class as the first": par, "draws": draws}, separators=(",", ":")) + "\n")


def load():
    d = json.loads(OUT.read_text())
    d["n"] = {k: [f["name"] for f in v] for k, v in d["fields"].items()}
    d["s"] = {k: [label(f["class"])[0] for f in v] for k, v in d["fields"].items()}
    return d


def tag(d, k, i):
    return f"{d['n'][k][i]}({d['s'][k][i]})"


def steps():
    n = Counter()
    for f in json.loads((DATA / "a2cubed_551D40AD725A_fields.json").read_text())["fields"]:
        name, order, start, exc = label(f["n"])
        t = turn(*f["n"])
        # weight of the spin-0 partner: 1/2 + H^2/2 + turn fields = 1 leaves no room for another vibration nor for momentum
        w = Fr(1, 2) + sum(Fr(x, 6)**2 for x in f["r"]) / 2 + sum(x * (1 - x) for x in t) / 2
        long = [str(t[i]) for i in range(3) if abs(Fr(f["r"][i], 6)) > Fr(1, 2)]
        n[name, KIND[order], str(start), str(exc), str(w), " ".join(long) or "none"] += 1
    print("class, order, right start, excitation, weight reached with the ground vibration alone, turn of the plane that vibrates: fields")
    for k, v in sorted(n.items()):
        print("  ", *k, ":", v)
    d = load()
    for k in d["fields"]:
        print(k, [f"{tag(d, k, i)} {KIND[label(f['class'])[1]]} {label(f['class'])[3]}" for i, f in enumerate(d["fields"][k])])


def first():
    d = load()
    for k in ("yu", "yd", "ye"):
        z, ok = BLOCK[k], []
        for i in np.ndindex(*(len(d["fields"][x]) for x in z)):
            f = [d["fields"][x][a] for x, a in zip(z, i, strict=True)]
            g, r = np.sum([x["class"] for x in f], 0), np.sum([x["r"] for x in f], 0)
            if g[0] % 6 == 0 and g[1] % 3 == 0 and (r == -6).all() and (k != "ye" or i[0] < i[2]):
                ok.append(i)
        there = [tuple(i) for i in d["three fields"][k]]
        print(k, "| allowed by steps", len(ok), [" ".join(tag(d, x, a) for x, a in zip(z, i, strict=True)) for i in ok] if k == "yu" else "", "| exist", [" ".join(tag(d, x, a) for x, a in zip(z, i, strict=True)) for i in there])
        assert set(there) <= {*ok, *(i[::-1] for i in ok if k == "ye")}


def matching(edges, n):
    """largest number of rows paired"""
    mate = {}

    def go(a, seen):
        for b in edges[a]:
            if b not in seen:
                seen.add(b)
                if b not in mate or go(mate[b], seen):
                    mate[b] = a
                    return True
        return False
    return sum(go(a, set()) for a in range(n))


def fixed():
    d = load()
    print("mirror Q: neutral fields that pair it at first order", d["mirror Q"], "| on at the point", [x for _, v in d["mirror Q"] for x in v if x in d["on"]])
    print("Q that may pair with the mirror in the 80 stored sets, every order:", d["heavy Q in the 80 sets"])
    for k in ("Q", "d", "e", "L"):
        a, b = BLOCK[k]
        e = defaultdict(list)
        for i, j in d["allowed"][k]:
            e[i].append(j)
        r = matching(e, len(d["n"][a]))
        can = sorted({j for _, j in d["allowed"][k]})
        print(k, "rows", len(d["n"][a]), "columns", len(d["n"][b]), "| heavy pairs possible", r, "| light left", len(d["n"][b]) - r, "| can be heavy", [tag(d, b, j) for j in can], "| always light", [tag(d, b, j) for j in range(len(d["n"][b])) if j not in can])
        g = defaultdict(list)
        for i, v in e.items():
            g[tuple(v)].append(i)
        for cols, rows in g.items():
            print("    a block:", len(rows), "mirrors", [tag(d, a, i) for i in rows], "for", len(cols), [tag(d, b, j) for j in cols])


def matrices(d, z):
    C = {}
    for k, names in BLOCK.items():
        C[k] = np.zeros([len(d["n"][x]) for x in names], complex)
        for o, (a, b) in zip(d["order"][k], z[k], strict=True):
            C[k][tuple(o[:-1])] = a + 1j * b
    return C


def null(M):
    return np.linalg.svd(M)[2][len(M):].conj().T


def text(v, names, least=.1, main=True):
    """median and range of the part of each field"""
    v = np.array(v)
    m = np.median(v, 0)
    return ", ".join(f"{names[i]} {m[i]:.2f} [{v[:, i].min():.2f}, {v[:, i].max():.2f}]" + (f" main in {(v.argmax(1) == i).sum()}/{len(v)}" if main else "") for i in np.argsort(-m) if m[i] > least)


def pairs(d):
    """the class of H and L whose pair is tuned"""
    e = defaultdict(list)
    for i, j in d["allowed"]["L"]:
        e[i].append(j)
    g = defaultdict(list)
    for i, v in e.items():
        g[tuple(v)].append(i)
    return next((rows, list(cols)) for cols, rows in g.items() if len(rows) == len(cols))


def light():
    d = load()
    U, D = pairs(d)
    il, ih = [j for j in range(len(d["n"]["L"])) if j not in D], [i for i in range(len(d["n"]["H"])) if i not in U]
    W = defaultdict(list)
    for z in d["draws"]:
        C = matrices(d, z)
        for k in ("Q", "d", "e"):
            W[k].append((abs(null(C[k]))**2).sum(1))
        W["L"].append(np.zeros(len(d["n"]["L"])))
        W["L"][-1][il] = (abs(null(C["L"][np.ix_(ih, il)]))**2).sum(1)
    print("how much of each field is in the three light ones: 1 = whole, 0 = nothing; median [least, most] of", len(d["draws"]), "draws")
    for k, v in W.items():
        print("  ", k, text(v, [tag(d, k, i) for i in range(len(d["n"][k]))], .005, False))
        by = defaultdict(float)
        for i, f in enumerate(d["fields"][k]):
            by[KIND[label(f["class"])[1]]] = by[KIND[label(f["class"])[1]]] + np.array(v)[:, i]
        print("      by order of the turn, of 3:", {a: f"{np.median(b):.2f} [{b.min():.2f}, {b.max():.2f}]" for a, b in by.items()})
        by = defaultdict(float)
        for i, f in enumerate(d["fields"][k]):
            by[str(label(f["class"])[3])] = by[str(label(f["class"])[3])] + np.array(v)[:, i]
        print("      by excitation, of 3:", {a: f"{np.median(b):.2f} [{b.min():.2f}, {b.max():.2f}]" for a, b in by.items()})


def higgs():
    d = load()
    U, D = pairs(d)
    il, ih = [j for j in range(len(d["n"]["L"])) if j not in D], [i for i in range(len(d["n"]["H"])) if i not in U]
    nH, nL = len(d["n"]["H"]), len(d["n"]["L"])
    o = {tuple(x[:-1]): x[-1] for x in d["order"]["L"]}
    print("mass matrix of the pairs, least number of values:", {f"{tag(d, 'H', i)} {tag(d, 'L', j)}": o[i, j] for i in U for j in D if (i, j) in o})
    for i in U:
        print("  Q u with", tag(d, "H", i), {f"{tag(d, 'Q', x[0])} {tag(d, 'u', x[1])}": x[-1] for x in d["order"]["yu"] if x[2] == i})
    R, small, eight, kind = defaultdict(lambda: defaultdict(list)), Counter(), [], []
    for z in d["draws"]:
        C = matrices(d, z)
        u, S, w = np.linalg.svd(C["L"][np.ix_(U, D)])
        lq, ld, le, LL = null(C["Q"]), null(C["d"]), null(C["e"]), np.zeros((nL, 3), complex)
        LL[il] = null(C["L"][np.ix_(ih, il)])
        for a in range(len(U)):
            hu, hd = np.zeros(nH, complex), np.zeros(nL, complex)
            hu[U], hd[D] = u[:, a].conj(), w[a].conj()
            top = int(np.argmax(abs(hu)))
            r = R[top]
            small[tag(d, "H", top)] += a == len(U) - 1
            r["hu"].append(abs(hu)**2)
            r["hd"].append(abs(hd)**2)
            r["size"].append(S[a])
            for n, y, A, B, ka, kb in (("up", np.einsum("quh,h->qu", C["yu"], hu), lq, np.eye(len(d["n"]["u"])), "Q", "u"), ("down", np.einsum("qdl,l->qd", C["yd"], hd), lq, ld, "Q", "d"), ("lepton", np.einsum("lek,k->le", C["ye"], hd), LL, le, "L", "e")):
                P, s, V = np.linalg.svd(A.T @ y @ B)
                r[n].append(s)
                if n == "up" and a == len(U) - 1:
                    eight.append(s)
                    kind.append(tag(d, "H", top))
                for i in range(3):
                    r[n, i, ka].append(abs(A @ P[:, i].conj())**2)
                    r[n, i, kb].append(abs(B @ V[i].conj())**2)
    assert np.allclose(eight[:8], FAIR1, rtol=.01)
    print("the eight draws of core-fair1 come back to 1 %; light Higgs in each:", kind[:8])
    print("smallest of the three pair masses, that is the pair which core-fair1 takes as tuned:", dict(small))
    for top, r in R.items():
        print("== light Higgs mostly", tag(d, "H", top), "| purity", text(r["hu"], [tag(d, "H", i) for i in range(nH)]), "| partner", text(r["hd"], [tag(d, "L", i) for i in range(nL)]), "| the number tuned", f"{min(r['size']):.3f} to {max(r['size']):.3f}")
        for n, ka, kb in (("up", "Q", "u"), ("down", "Q", "d"), ("lepton", "L", "e")):
            s = np.array(r[n])
            print(f"  {n}: couplings", [f"{x.min():.2g} to {x.max():.2g}" for x in s.T], "| second / third", f"{(s[:, 1] / s[:, 0]).min():.3g} to {(s[:, 1] / s[:, 0]).max():.3g}, median {np.median(s[:, 1] / s[:, 0]):.3g}")
            if n == "up":
                g = np.array(r["hu"]).max(1) > .99
                print("     when the light Higgs is one field to 99 %:", g.sum(), "draws, second / third", f"{(s[g, 1] / s[g, 0]).min():.3g} to {(s[g, 1] / s[g, 0]).max():.3g}, median {np.median(s[g, 1] / s[g, 0]):.3g}")
            for i in range(3):
                print("     ", ("third", "second", "first")[i], "family:", ka, text(r[n, i, ka], [tag(d, ka, j) for j in range(len(d["n"][ka]))]), "|", kb, text(r[n, i, kb], [tag(d, kb, j) for j in range(len(d["n"][kb]))]))


if __name__ == "__main__":
    for part in sys.argv[1:] or ("steps", "first", "fixed", "light", "higgs"):
        print("==", part)
        globals()[part]()
