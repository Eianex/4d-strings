# ruff: noqa: B023, E501, E731, E741, E743
r"""core-rulepoint: M1 (551D40AD725A) with field 60.0 off (points of core_small60.json): proton, forces, quark masses from loops  (report core-rulepoint.md, R13800 to R13819)

classes         : what is left of the selection rules (matter parity x one class modulo 3), label of every charged state, light states, which proton coupling of which extra d pair is allowed, ranks and mixing
rows PARTS K    : every product with up to K values (program of core_proton.py) -> WORK;  zeros PARTS K : exact zero rule on them; both may be repeated
proton [seeds]  : u u d e and Q Q Q L, direct and by exchange, pair by pair; least m_S; exchange of the scalar partners of the light pair
longer P PART [1]: the largest products of any length of every mass entry, point P = 0 or 1 -> WORK
mixing          : masses with the Higgs that is light by the rule, and |V| (quark mixing)
forces POINT    : push of every pair, and which moves would close the miss
electron        : least number of values of the lepton masses
loops           : charges after supersymmetry breaking, the gluino loop, its largest value, the bounce that limits A
Order: classes; rows ued,udd,QQd,QLd,uude,QQQL,yu,yd,ye 7; rows Q,d,e,L 11; longer 0 d 1; longer 1 d; zeros d 8; zeros (the rest) 5; proton; mixing; electron; forces 0; forces 1; loops
Run: SCRATCH=/tmp/m1-joint LABELS=/tmp/m1-joint/L.pkl WORK=<folder> PYTHONPATH=../../../src:. python core_rulepoint.py <command>      (each about a minute or less)
"""
import itertools
import json
import os
import sys
import warnings
from collections import Counter, defaultdict
from pathlib import Path

import core_proton as p
import numpy as np

MS, POINTS = p.MS, json.loads((p.DATA / "core_small60.json").read_text())["points"]
p.OUT = p.HERE / "core_rulepoint.json"
p.PART |= {"yu": ("Q", "u", "H"), "yd": ("Q", "d", "L"), "ye": ("L", "e", "L")}
NAMES = next(iter(POINTS.values()))["names"]
COUPLE = ("QQd", "QLd", "ued", "udd")


def points(_):
    return {k: (z["names"], np.array(z["log values, phases"], float).reshape(2, -1).T, True, []) for k, z in POINTS.items()}


p.points = points
sp = lambda v, f="{:.1e}": f.format(min(v)) if min(v) == max(v) else f.format(min(v)) + " to " + f.format(max(v))


def rows(parts, K, secs="55"):
    if not (p.WORK / "M1").exists():
        (p.WORK / "M1").mkdir()
        for f in ("L.pkl", "f.pkl", "zc.json"):
            (p.WORK / "M1" / f).symlink_to(Path(os.environ["SCRATCH"]) / f)
    p.rows("M1", "0", parts, K, secs)


def zeros(parts, K, secs="50"):
    p.zeros("M1", "0", parts, K, secs)


# ---------------------------------------------------------------- charges
class Label:
    """every charged state -> (matter parity, class mod 3), additive, with Q(34.0) = 0 and H(78.0) = 1; an allowed product adds to (0, 1).  The gauged charges fix the other origins"""
    def __init__(s):
        import core_fair1 as c
        c.load()
        s.c, m, T = c, c.m, c.T
        s.b = m.lattice(c.ct.neu[[c.at[n] for n in NAMES]])
        red, X, t = lambda v: c.reduce(s.b, np.array(v)), m.x, m.t
        zero = red(0 * t)
        grp = {}
        for j in c.ct.neu:                                       # the neutral group: every neutral class is k t or odd + k t
            grp.setdefault(red(X[j]), X[j])
        tt = {red(k * t): k for k in range(3)}
        odd = next(x for q, x in sorted(grp.items()) if q not in tt)
        G = {red(a * 3 * odd + k * t): (a, k) for a in range(2) for k in range(3)}
        assert len(G) == 6 and red(3 * t) == zero and all(q in G for q in grp)
        s.neutral = Counter(G[red(X[j])] for j in c.ct.neu)
        q, h = X[next(j for j in T["Q"] if m.c.name[j] == "34.0")], X[next(j for j in T["H"] if m.c.name[j] == "78.0")]
        o = {"Q": (q, 0), "H": (h, 1), "u": (t - q - h, 0), "L": (-h, 2), "d": (t - q + h, 2), "e": (t + 2 * h, 0)}
        o |= {k + "b": (-o[k][0], -o[k][1]) for k in "Qde"}
        s.lab = {}
        for k, (r, x) in o.items():
            for j in T[k]:
                a, n = G[red(X[j] - r)]
                s.lab[j] = (a, (n + x) % 3)
        n = 0
        for fs in p.PART.values():                               # the labels reproduce the full rule in every kind of product
            for f in itertools.product(*(T[k] for k in fs)):
                full, short = red(sum(X[j] for j in f)) == red(t), (sum(s.lab[j][0] for j in f) % 2, sum(s.lab[j][1] for j in f) % 3) == (0, 1)
                assert full == short, (fs, [m.c.name[j] for j in f])
                n += 1
        s.tested = n
        _, light = c.ct.massless(s.b)
        ref = {k: {red(X[j]): s.lab[j] for j in T[k]} for k in "QudeLH"}
        s.light = {k: sorted(ref[k][v] for v in c.spread(light[k])) for k in ref}


def classes():
    s = Label()
    T, N = s.c.T, s.c.m.c.name
    print("neutral fields by (parity, class)", dict(s.neutral), "| products tested against the full rule", s.tested)
    for k in ("Q", "u", "d", "e", "L", "H", "Qb", "db", "eb"):
        d = defaultdict(list)
        for j in T[k]:
            d[s.lab[j]].append(N[j])
        print("  ", k, dict(sorted(d.items())))
    print("light", s.light)
    par = {k: Counter(a for a, _ in v) for k, v in s.light.items()}
    hd = next(v for v in s.light["L"] if par["L"][v[0]] == 1)
    li = {k: [v[1] for v in s.light[k] if k != "L" or v != hd] for k in "QudeL"}
    hu, hd = s.light["H"][0][1], hd[1]
    print("light classes", li, "Hu", hu, "Hd", hd, "| Hu Hd adds to", (hu + hd) % 3, "(a mass needs 1)")
    ok = lambda *v: sum(v) % 3 == 1
    for n, a, b, h in (("up", "Q", "u", hu), ("down", "Q", "d", hd), ("leptons", "L", "e", hd)):
        print("  ", n, "sum of classes, 1 = allowed", [[(x + y + h) % 3 for y in li[b]] for x in li[a]])
    out = {"light": li, "Hu": hu, "Hd": hd, "pairs": {}}
    for x in range(3):                                           # extra pair d of class x with db of class 1 - x (parity against that of the light d)
        y = (1 - x) % 3
        c = {"Q Q Dc": [(a, b) for a, b in itertools.combinations_with_replacement(range(3), 2) if ok(li["Q"][a], li["Q"][b], y)], "Q L D": [(a, b) for a in range(3) for b in range(3) if ok(li["Q"][a], li["L"][b], x)],
             "u e Dc": [(a, b) for a in range(3) for b in range(3) if ok(li["u"][a], li["e"][b], y)], "u d D": [(a, b) for a in range(3) for b in range(3) if ok(li["u"][a], li["d"][b], x)]}
        rr = any(u != w for u, _ in c["u e Dc"] for w, _ in c["u d D"])
        ll = any(len({a, b, q}) > 1 for a, b in c["Q Q Dc"] for q, _ in c["Q L D"])
        out["pairs"][x] = {**c, "uude": rr, "QQQL": ll}
        print(f"   extra pair D of class {x}:", {k: len(v) for k, v in c.items()}, "| u u d e through it", rr, "| Q Q Q L through it", ll)
    print("   direct: Q Q Q L", sum(ok(*(li["Q"][i] for i in q), l) for q in itertools.combinations_with_replacement(range(3), 3) if len(set(q)) > 1 for l in li["L"]),
          "u u d e", sum(ok(li["u"][a], li["u"][b], d, e) for a, b in itertools.combinations(range(3), 2) for d in li["d"] for e in li["e"]))
    print("   neutrinos: L L Hu Hu allowed", [[ok(a, b, 2 * hu) for a in li["L"]] for b in li["L"]])
    p.store(classes=out)


def longer(point="0", part="d", least="0"):
    """largest products of any length for every mass entry of PART at one point (integer programme of core_m1both.Entry); LEAST = 1: also the smallest number of values"""
    import pickle
    import time

    import core_fair1 as c
    import core_m1both as b
    c.load()
    t0, lab, N = time.time(), list(POINTS)[int(point)], c.m.c.name
    on, y = [c.at[n] for n in NAMES], points(0)[lab][1][:, 0]
    fn, w = p.WORK / f"long{point}.pkl", c.reduce(c.m.lattice(c.ct.neu[on]), c.m.t)
    out = pickle.loads(fn.read_bytes()) if fn.exists() else {}
    neu = {int(j): i for i, j in enumerate(c.ct.neu)}
    pos = {neu[int(j)]: i for i, j in enumerate(c.gr.Terms(str(c.SCR / "L.pkl"), 0, NAMES).on)}
    for f in itertools.product(*(c.T[k] for k in p.PART[part])):
        if c.reduce(c.m.lattice(c.ct.neu[on]), sum(c.m.x[j] for j in f)) != w:
            continue
        E = b.Entry(on, f, 40)
        out[part, f] = [tuple(sorted(pos[i] for i in r)) for _, r in E(b.sizes(on, y), 2, 6)]
        few = [len(r) for _, r in E(dict.fromkeys(on, 1.), 1, 6)] if int(least) else ""
        print(lab, N[f[0]], N[f[1]], "values of the largest products", [len(r) for r in out[part, f]], "| least number", few, round(time.time() - t0), "s", flush=True)
        fn.write_bytes(pickle.dumps(out))


# ---------------------------------------------------------------- the point in numbers
class At:
    def __init__(s, lab):
        import pickle

        s.lab = Label().lab

        import m1_m4_physics as ph
        s.ph, (s.names, y, _, _) = ph, points(0)[lab]
        s.s = p.String("M1", s.names)
        s.x = np.exp(y[:, 0] + 1j * y[:, 1]) * [s.s.p.ex.s[j] for j in s.s.p.t.on]
        s.d = pickle.loads((p.WORK / "M1.0.rows.pkl").read_bytes())
        for (t, f), z in pickle.loads((p.WORK / f"long{list(POINTS).index(lab)}.pkl").read_bytes()).items():
            for r in z:
                e = s.d.setdefault((t, len(r)), {}).setdefault(f, [])
                if r not in {tuple(sorted(q)) for q in e}:
                    e.append(r)
        s.dead = {k for k, v in json.loads((p.WORK / "M1.0.zeros.json").read_text()).items() if v == "zero"}
        s.odd, s.nm = p.parity(s.s, s.x), s.s.p.t.c.name

    def draw(s, seed):
        q, S = s.ph.Physics(None, None, None, seed, True, s.s.p), s.s
        g = lambda t: sum(p.matrices(S, s.d, q, s.x, t, s.dead, 99).values())
        s.q, s.M = q, {t: g(t) for t in "QdeL"}
        s.z = {t: g(t) for t in (*COUPLE, "uude", "QQQL", "yu", "yd", "ye")}
        for f in ((a, b, c) for (t, _), z in s.d.items() if t == "ye" for a, b, c in z):          # L e L: antisymmetric in the two doublets
            i, k, j = S.T["L"].index(f[0]), S.T["e"].index(f[1]), S.T["L"].index(f[2])
            s.z["ye"][j, k, i] = -s.z["ye"][i, k, j]
        s.U, s.w, s.V, keep = [], [], [], {}
        for t in "Qde":                                          # class by class: the zeros of the rule stay exact zeros
            A, a, b = s.M[t], S.T[t + "b"], S.T[t]
            nul = []
            for x in sorted({s.lab[j] for j in b}):
                J, I = [i for i, j in enumerate(b) if s.lab[j] == x], [i for i, j in enumerate(a) if s.lab[j] == (x[0], (1 - x[1]) % 3)]
                u, w, v = np.linalg.svd(A[np.ix_(I, J)]) if I else (0, [], np.eye(len(J)))
                for r in range(len(J)):
                    z = np.zeros(len(b), complex)
                    z[J] = v[r]
                    if r < len(w) and w[r]:
                        if t == "d":
                            y = np.zeros(len(a), complex)
                            y[I] = u[:, r]
                            s.U, s.w, s.V = [*s.U, y], [*s.w, w[r]], [*s.V, z]
                    else:
                        nul.append(z.conj())
            keep[t] = np.array(nul).T
            assert keep[t].shape[1] == 3, (t, keep[t].shape)
        o = np.argsort(s.w)[::-1]
        s.U, s.w, s.V = np.array(s.U)[o], np.array(s.w)[o], np.array(s.V)[o]
        il, ih = [i for i, j in enumerate(S.T["L"]) if s.odd[j]], [i for i, j in enumerate(S.T["H"]) if s.odd[j]]
        el, eh = [i for i in range(len(S.T["L"])) if i not in il], [i for i in range(len(S.T["H"])) if i not in ih]
        s.l = keep | {"L": np.zeros((len(S.T["L"]), 3), complex)}
        s.l["L"][il] = p.light(s.M["L"][np.ix_(ih, il)])
        s.ML = np.linalg.svd(s.M["L"][np.ix_(ih, il)], compute_uv=False)
        h = s.M["L"][np.ix_(eh, el)]
        s.hu, s.hd = np.zeros(len(S.T["H"]), complex), np.zeros(len(S.T["L"]), complex)
        a, b = np.linalg.svd(h)[0][:, -1].conj(), np.linalg.svd(h)[2][-1].conj()
        s.hu[eh], s.hd[el] = a, b
        s.mu = np.linalg.svd(h, compute_uv=False)


def proton(seeds="8"):
    from a2cubed_5_proton import LIMIT
    out = {}
    for lab in POINTS:
        s, R = At(lab), []
        for seed in p.SEEDS[:int(seeds)]:
            s.draw(seed)
            l, z = s.l, s.z
            U, w, V = s.U, s.w, s.V
            ue, ud = np.einsum("abh,bj->ajh", z["ued"], l["e"]), np.einsum("abh,bj->ajh", z["udd"], l["d"])
            qq, ql = np.einsum("abh,ai,bj->ijh", z["QQd"], l["Q"], l["Q"]), np.einsum("abh,ai,bj->ijh", z["QLd"], l["Q"], l["L"])
            r = {"d pairs, GeV": (w * MS).tolist(), "by pair": [], "pairs": []}
            tot = {"uude": np.einsum("abcd,ck,dl->albk", z["uude"], l["d"], l["e"]), "QQQL": np.einsum("abcd,ai,bj,ck,dl->ijkl", z["QQQL"], l["Q"], l["Q"], l["Q"], l["L"], optimize=True)}
            r["direct"] = {k: float(abs(v).max()) for k, v in tot.items()}
            for h in range(len(w)):
                u, v = U[h].conj(), V[h].conj()
                f = {"u e Dc": ue @ u, "u d D": ud @ v, "Q Q Dc": qq @ u, "Q L D": ql @ v}
                a = np.einsum("ij,kl->ijkl", f["u e Dc"], f["u d D"]) / w[h]
                a = (a - a.transpose(2, 1, 0, 3)) / 2
                b = np.einsum("ij,kl->ijkl", f["Q Q Dc"], f["Q L D"]) / w[h]
                b = b - (b + b.transpose(1, 2, 0, 3) + b.transpose(2, 0, 1, 3)) / 3          # the part symmetric in the three Q vanishes
                tot["uude"], tot["QQQL"] = tot["uude"] + a, tot["QQQL"] + b
                r["by pair"].append([float(abs(a).max()), float(abs(b).max())])
                g = {k: float(abs(x).max()) for k, x in f.items()}
                r["pairs"].append({"GeV": float(w[h] * MS), "states": [s.nm[s.s.T["db"][int(abs(u).argmax())]], s.nm[s.s.T["d"][int(abs(v).argmax())]]], **g,
                                   "same scalar": max(g["u e Dc"] * g["Q Q Dc"], g["u d D"] * g["Q L D"]), "scalars mixed": max(g["u e Dc"] * g["u d D"], g["Q Q Dc"] * g["Q L D"])})
            r["k"] = {k: float(abs(v).max()) for k, v in tot.items()}
            r["floor"] = p.floors(max(r["k"].values()))
            r["all at m_S"] = max(r["k"].values()) / MS / LIMIT / 32 / np.pi**2
            # scalar partners, four-fermion term without a loop: same scalar c c' / (M^2 + m_S^2); D with Dc needs the mixed mass, at most c c' m_S M / (M^2 + m_S^2)^2
            r["scalars at m_S 1.5e8, times the limit"] = max(max(q["same scalar"] / (q["GeV"]**2 + 2.25e16), q["scalars mixed"] * 1.5e8 * q["GeV"] / (q["GeV"]**2 + 2.25e16)**2) for q in r["pairs"]) / LIMIT
            R.append(r)
            if seed == p.SEEDS[0]:
                for q, z_ in zip(r["pairs"], r["by pair"], strict=True):
                    print("     ", *q["states"], f"{q['GeV']:.1e} GeV | k, uude {z_[0]:.1e} QQQL {z_[1]:.1e} |", {k: f"{v:.1e}" for k, v in q.items() if k not in ("GeV", "states")})
        i = max(range(len(w)), key=lambda h: R[-1]["by pair"][h][0])
        lead, q = leading(s, U[i], V[i]), lambda k: sp([r[k] for r in R])
        print(lab, "| two lightest d pairs", [(R[0]["pairs"][h]["states"], sp([r["pairs"][h]["GeV"] for r in R])) for h in (-2, -1)], "| k uude", sp([r["k"]["uude"] for r in R]), "QQQL", sp([r["k"]["QQQL"] for r in R]), "\n    floor, gauginos 3 TeV", q("floor"), "| amplitude over the limit at m_S 1.5e8", sp([(r["floor"] / 1.5e8)**2 for r in R]),
              "| Q Q Q L alone", sp([p.floors(r["k"]["QQQL"]) for r in R]), "| direct terms alone", sp([p.floors(max(r["direct"].values())) for r in R]), "| all superpartners at m_S", q("all at m_S"), "| scalars at 1.5e8 over the limit", q("scalars at m_S 1.5e8, times the limit"))
        for k, v in lead.items():
            print("     ", k, *v, sep=" | ")
        out[lab] = {"draws": R, "leading products, last draw": lead}
    p.store(proton=out)


def leading(s, U, V):
    def best(t, vec, most=3):
        o = []
        for (a, _), zz in s.d.items():
            for f, rr in zz.items() if a == t else ():
                e = np.prod([1. if v is None else abs(v[s.s.T[u].index(j)]) if v.ndim == 1 else np.linalg.norm(v[s.s.T[u].index(j)]) for v, u, j in zip(vec, p.PART[t], f, strict=True)])
                if e > 1e-9:
                    o += [(e * abs(s.q.coef([*f, *(s.s.p.t.on[i] for i in m)], len(f)) * np.prod(s.x[list(m)])), " ".join(s.nm[j] for j in f), " ".join(s.names[i] for i in m)) for m in rr if f"{t} {f} {m}" not in s.dead]
        return [(float(f"{a:.2g}"), f, m) for a, f, m in sorted(o, reverse=True)[:most]]
    l = s.l
    return {"mass (x M_s)": best("d", (U, V), 5), "u e Dc": best("ued", (None, l["e"], U)), "u d D": [*best("udd", (None, l["d"], V)), *best("udd", (None, V, l["d"]))], "Q Q Dc": best("QQd", (l["Q"], l["Q"], U)), "Q L D": best("QLd", (l["Q"], l["L"], V))}


def mixing():
    out = {}
    for lab in POINTS:
        s, R = At(lab), []
        for seed in p.SEEDS:
            s.draw(seed)
            yu = s.l["Q"].T @ np.einsum("quh,h->qu", s.z["yu"], s.hu)
            yd = s.l["Q"].T @ np.einsum("qdl,l->qd", s.z["yd"], s.hd) @ s.l["d"]
            ye = s.l["L"].T @ np.einsum("lek,k->le", s.z["ye"], s.hd) @ s.l["e"]
            (a, u, _), (b, d, _) = np.linalg.svd(yu), np.linalg.svd(yd)
            # supersymmetry breaking (F of class 0) allows a mass term of size m_S for every pair whose classes add to 0, as for Hu Hd: 77.0 with the light d of class 1.  77.0 (M D30 + m_S d1): the light d is M d1 - m_S D30
            T, i = s.s.T, [s.nm[j] for j in s.s.T["db"]].index("77.0")
            h = int(np.argmax(abs(s.U[:, i])))
            M, D, n1 = s.w[h] * MS, s.V[h].conj(), next(n for n in range(3) if s.lab[T["d"][int(abs(s.l["d"][:, n]).argmax())]] == (1, 1))
            y30 = s.l["Q"].T @ np.einsum("qdl,l->qd", s.z["yd"], s.hd) @ D
            mix = {}
            for ms in (1.5e8, 5e11):
                v = (yd[:, n1] * M - y30 * ms) / np.hypot(M, ms)
                mix[f"{ms:.1e}"] = [float(np.linalg.norm(v)), float(abs(a[:, 0].conj() @ v) / np.linalg.norm(v))]
            R.append({"mass of 77.0 30.0": float(M), "coupling Q 30.0 Hd": float(np.linalg.norm(y30)), "with m_S mixing: bottom, V_tb": mix, "Higgs mass / next": float(s.mu[-1] / s.mu[-2]), "up": u.tolist(), "down": d.tolist(), "leptons": np.linalg.svd(ye, compute_uv=False).tolist(), "V_tb": float(abs(a[:, 0].conj() @ b[:, 0]))})
        print(lab, "| Higgs mass / next pair", sp([r["Higgs mass / next"] for r in R]), *(f"| {k} " + "; ".join(sp([r[k][i] for r in R]) for i in range(3)) for k in ("up", "down", "leptons")), "| overlap of the doublet of the top with that of the bottom", sp([r["V_tb"] for r in R]),
              "\n     coupling Q 30.0 Hd", sp([r["coupling Q 30.0 Hd"] for r in R]), "| after mixing with 77.0 30.0", {k: ["bottom " + sp([r["with m_S mixing: bottom, V_tb"][k][0] for r in R]), "V_tb " + sp([r["with m_S mixing: bottom, V_tb"][k][1] for r in R], "{:.2g}")] for k in R[0]["with m_S mixing: bottom, V_tb"]})
        out[lab] = R
    p.store(mixing=out)


def electron():
    """least number of values, any length, of every lepton product that the rule allows (L x e x Hd), by classes"""
    import time

    import core_fair1 as c
    import core_m1both as b
    s, t0, N = Label(), time.time(), c.m.c.name
    on, out = [c.at[n] for n in NAMES], {}
    T = c.T
    for f in itertools.product([j for j in T["L"] if s.lab[j] in ((0, 0), (0, 1))], T["e"], [j for j in T["L"] if s.lab[j] == (1, 2)]):
        if (sum(s.lab[j][0] for j in f) % 2, sum(s.lab[j][1] for j in f) % 3) == (0, 1):
            r = b.Entry(on, f, 40)(dict.fromkeys(on, 1.), 1, 4)
            out[" ".join(N[j] for j in f)] = [[s.lab[j][1] for j in f], [len(q) for _, q in r]]
    print(out, round(time.time() - t0), "s")
    # the light L of class 1 is 15.0, the light Hd is 53.0: direct product, or through a small part of 128.0 or 103.0
    for lab in POINTS:
        size, y = b.sizes(on, points(0)[lab][1][:, 0]), {}
        at = lambda k, n: next(j for j in T[k] if N[j] == n)
        for n, f in {"15 99 53": (at("L", "15.0"), at("e", "99.0"), at("L", "53.0")), "128 99 53": (at("L", "128.0"), at("e", "99.0"), at("L", "53.0")), "15 99 103": (at("L", "15.0"), at("e", "99.0"), at("L", "103.0")),
                     "125 15": (at("H", "125.0"), at("L", "15.0")), "125 128": (at("H", "125.0"), at("L", "128.0")), "37 53": (at("H", "37.0"), at("L", "53.0")), "37 103": (at("H", "37.0"), at("L", "103.0"))}.items():
            r = b.Entry(on, f, 40)(size, 1, 5)
            y[n] = 10**-r[0][0] * (2.5 if len(f) == 3 else 1) / 2.5 if r else 0.
            print("     ", lab, n, f"{y[n]:.1e}", [len(q) for _, q in r])
        e = [y["15 99 53"], y["128 99 53"] * y["125 15"] / y["125 128"], y["15 99 103"] * y["37 53"] / y["37 103"]]
        print("   ", lab, "electron coupling, upper size: direct, through 128.0, through 103.0", [f"{q:.0e}" for q in e], round(time.time() - t0), "s", flush=True)
        out[lab] = e
    p.store(electron=out)


def listed(s):
    m = lambda v: [float(q * MS) for q in v]
    sv = lambda t: np.linalg.svd(s.M[t], compute_uv=False)
    return [("Q", q) for q in m(sv("Q"))] + [("d", q) for q in m(s.w)] + [("e", q) for q in m(sv("e"))] + [("L", q) for q in m([*s.mu[:-1], *s.ML])]


def forces(point="0", ms="1.5e8"):
    import core_forces1 as cf
    ms, out, grid = float(ms), json.loads(p.OUT.read_text()).get("forces", {}), np.arange(6, 20, 1.)
    cf.PUSH["8o"] = cf.PUSH["8"]
    W, lev = 1.5e14, np.array([.3, .5, .5])
    for lab in [list(POINTS)[int(point)]]:
        s, P = At(lab), []
        for seed in p.SEEDS[:3]:
            s.draw(seed)
            P.append([*listed(s), ("8o", W), ("W", W)])
        miss = {f: [cf.best(q, ms, 3e3, grid, up=f, down=f)[0] for q in P] for f in (1, 3)}
        x = cf.best(P[0], ms, 3e3, grid)[2]
        r, top = cf.high(ms, 3e3, x)
        r = r * lev
        push = np.array([[np.array(cf.PUSH[k]) * lev * np.log(top / max(q, ms)) / 2 / np.pi for k, q in z] for z in P])
        print(lab, f"m_S {ms:.1e} | miss, masses as they are", sp(miss[1], "{:.2f}"), "| factor 3", sp(miss[3], "{:.2f}"), f"| needed: colour - Y {r[2] - r[0]:+.2f}, weak - Y {r[1] - r[0]:+.2f}; all pairs give {sp(push.sum(1)[:, 2] - push.sum(1)[:, 0], '{:+.2f}')} and {sp(push.sum(1)[:, 1] - push.sum(1)[:, 0], '{:+.2f}')}")
        rows = []
        for i, (k, _) in enumerate(P[0]):
            alone = []
            for z in P:                                          # this pair anywhere, the others within a factor 3
                best = min((cf.best([(kk, v if j == i else q) for j, (kk, q) in enumerate(z)], ms, 3e3, grid[::2], up=3, down=3)[0], v) for v in 10**np.arange(8.2, 18, 1.6))
                alone.append(best)
            rows.append([k, [min(z[i][1] for z in P), max(z[i][1] for z in P)], push[:, i, 2].mean() - push[:, i, 0].mean(), push[:, i, 1].mean() - push[:, i, 0].mean(), [min(a for a, _ in alone), max(a for a, _ in alone)], alone[0][1]])
            print(f"      {k:3} {sp(rows[-1][1])} GeV | colour - Y {rows[-1][2]:+.2f} | weak - Y {rows[-1][3]:+.2f} | miss if only this one could go anywhere {sp(rows[-1][4], '{:.2f}')} at {rows[-1][5]:.0e} GeV", flush=True)
        i = [j for j, (k, _) in enumerate(P[0]) if k == "d"][-2:]
        for q in (1, 15, 100):
            v = [[(k, 1e16 if j in i else m / q if k == "Q" else m) for j, (k, m) in enumerate(z)] for z in P]
            rows.append([f"two light d at 1e16, Q / {q}", *([round(cf.best(z, ms, 3e3, grid, up=f, down=f)[0], 2) for z in v] for f in (1, 3))])
            print("     ", *rows[-1], "(as they are; factor 3)")
        out[lab] = {"miss": miss, "rows": rows}
    p.store(forces=out)


def loops():
    from scipy.integrate import solve_ivp
    c = json.loads(p.OUT.read_text())["classes"]
    li, hu, hd = c["light"], c["Hu"], c["Hd"]
    # spurions modulo 3.  F of a neutral field X of class r: gaugino mass needs X W W (class r = 0); a trilinear term X Q u Hu needs r + sum = 1; mixing of partners a, b by X^+ X' needs r' - r = a - b
    rng = np.random.default_rng(0)
    rk = lambda A: int(np.linalg.matrix_rank(np.array(A, float) * rng.normal(size=(3, 3))))
    for n, a, h in (("up", "u", hu), ("down", "d", hd)):
        S = [[(q + u + h) % 3 for u in li[a]] for q in li["Q"]]
        print(n, "sums", S, "| rank of mass + trilinear terms with F in class 0 only", rk([[v == 1 for v in z] for z in S]), "| F in classes 0 and 1", rk([[v in (0, 1) for v in z] for z in S]), "| 0 and 2", rk([[v in (1, 2) for v in z] for z in S]), "| all", 3)
    # gluino loop: y = (2 alpha / 3 pi) M3 A I(m1^2, m2^2, M3^2)
    def I(a, b, g):
        a, b = a * (1 + 1e-5), b * (1 - 1e-5)
        g = g * (1 + 3e-5)
        return (a * b * np.log(a / b) + b * g * np.log(b / g) + g * a * np.log(g / a)) / ((a - b) * (b - g) * (a - g))
    al = lambda m: 1 / (1 / .118 + 7 * np.log(m / 91.19) / 2 / np.pi)
    need, out = {"up": 1e-5, "down": 3e-5, "strange": 5e-4, "charm": 3e-3}, {}
    for t, m, g in (("gauginos 3 TeV, partners 1.5e8", 1.5e8, 3e3), ("all at 1.5e8", 1.5e8, 1.5e8), ("all at 5e11", 5e11, 5e11)):
        y = 2 * al(m) / 3 / np.pi * g * m * I(m**2, m**2, g**2)
        big = max(2 * al(m) / 3 / np.pi * x * m * m * I(m**2, m**2, (x * m)**2) for x in np.arange(.2, 10, .1))
        print(f"{t}: alpha_s {al(m):.3f}, loop for A = m_S {y:.1e} (best gluino mass {big:.1e}) | A / m_S needed", {k: f"{v / y:.2g}" for k, v in need.items()})
        out[t] = {"loop at A = m_S": y, "A / m_S needed": {k: v / y for k, v in need.items()}}
    # bounce of V = f^2 / 2 - f^3 / 3 in four dimensions, and the limit on A: action S0 M^2 / d^2, with M^2 = (mQ^2 + mu^2 + mH^2) / 3, d = A / 6^(1/2)
    def shoot(f0, full=False):
        z = solve_ivp(lambda r, y: [y[1], -3 * y[1] / r + y[0] - y[0]**2], (1e-3, 14), [f0, 0], rtol=1e-10, atol=1e-12, max_step=.02, events=[lambda r, y: y[0]])
        return z if full else (1 if z.t_events[0].size else -1)
    a, b = 1.6, 60.
    for _ in range(45):
        q = (a + b) / 2
        a, b = (q, b) if shoot(q) < 0 else (a, q)
    z = shoot(a, True)
    n = np.argmax((z.y[1] > -1e-5) & (z.t > 2)) or len(z.t)
    r, f, d = z.t[:n], z.y[0][:n], z.y[1][:n]
    K = 2 * np.pi**2 * np.trapezoid(r**3 * d**2 / 2, r)           # action = kinetic part / 2 in four dimensions
    pot = 2 * np.pi**2 * np.trapezoid(r**3 * (f**2 / 2 - f**3 / 3), r)
    S0 = K + pot
    lim = {h: (S0 * 6 * h / 3 / 400)**.5 for h in (2., 3.)}
    print(f"bounce: start {a:.3f}, S0 {S0:.1f}, check K + 2 V = {K + 2 * pot:.2f} | a life longer than the universe (action 400) asks A / m_S below {lim[2.]:.2f} (light Higgs) to {lim[3.]:.2f}")
    p.store(loops={**out, "bounce S0": S0, "largest A / m_S": lim})


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    np.seterr(all="ignore")
    globals()[sys.argv[1]](*sys.argv[2:])
