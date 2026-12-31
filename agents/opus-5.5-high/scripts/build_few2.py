# ruff: noqa: B023, E501, E731, E741
"""build-few2: how many weak-charged spares may sit at the size v of the scalars for the forces to meet; the gate on the stored contents; the best string with its symmetry vacuum.
Commands: hand (written before the gate), gate, sym, vac, lines, pick (writes data/build_few2.json), look, table, orders (writes data/build_few2_orders.json), forces, proton, three.  Stored lists of build_deep.py in $NOSUSY13: they are not in the repository; make them (about 20 minutes) with build_deep.py blocks; tables B; net B 0 ... net B 16; dzero 1000; content 1500."""
import collections
import json
import re
import sys
import time

import build_color as K
import build_deep as B
import build_nosusytop as N
import build_tie6 as T6
import numpy as np

C = collections.Counter
MS = 2.9e17


def off(e, n6=0, pairs=(0, 0, 0), scal=(0, 0, 0), ms=.1, light=1e9, under=0, big=1):
    """distance 1/a SU(4) - 1/a weak at the string scale.  n6 sextets under M_R (under: how many still under it), pairs: coefficient (weak, SU(4), right) of the spares at v = e Ms, scal: of the scalars at ms x Ms, (6,2,2) at e^3 Ms"""
    K.ABOVE |= {"p": np.array(pairs, float), "s": np.array(scal, float)}
    K.BELOW |= {"p": np.zeros(3), "s": np.zeros(3)}
    r = K.stair([("big", big, big, MS * e**3), ("six", n6, under, light), ("p", 1, 0, MS * e), ("s", 1, 0, MS * ms)])
    return None if r is None else (r[3] - r[2], r[0])


def hand():
    for e in (.06, .17, .3, .5):
        z = off(e)[0]
        print(f"e {e}: nothing at v, no light sextet: off {z:+.2f} | one light (6): {off(e, 1)[0] - z:+.2f} (one of them also under M_R at 1e9: {off(e, 1, under=1)[0] - z:+.2f}) | at v, per unit of coefficient: weak {off(e, 0, (1, 0, 0))[0] - z:+.2f}, SU(4) {off(e, 0, (0, 1, 0))[0] - z:+.2f}, right {off(e, 0, (0, 0, 1))[0] - z:+.2f}",
              "| scalars at 0.1 Ms per unit: weak {:+.2f}, SU(4) {:+.2f}, right {:+.2f}".format(*(off(e, 0, scal=s)[0] - z for s in ((1, 0, 0), (0, 1, 0), (0, 0, 1)))))
    print("largest W (weak - SU(4) coefficient of the spares at v) with |off| < 1, by the number of light (6):")
    for e in (.06, .17, .3, .5):
        print(f"  e {e}:", {n: round((1 - off(e, n)[0]) / (off(e, n, (1, 0, 0))[0] - off(e, n)[0]), 1) for n in range(0, 10)})


def three():
    """by hand, after the forces of D18: one breaker marries at most three (6), one for every family F_R; the other n - 3 keep a d pair at m under M_R.  Window of W (weak - SU(4) coefficient at v) with |off| < 1 at e = 0.17"""
    for m in (1e10, 1e8, 1e6, 2e3):
        row = {}
        for n in range(3, 10):
            z, u = off(.17, n, light=m, under=n - 3)[0], off(.17, n, (1, 0, 0), light=m, under=n - 3)[0]
            row[n] = (round((-1 - z) / (u - z), 1), round((1 - z) / (u - z), 1))
        print(f"  d pairs at {m:.0e}: W from, to by number of light (6):", row)


def frame(st, q):
    """rows of SU(4), weak SU(2), right SU(2) and of the hidden simple factors, for the reading q"""
    al = [(n, a) for n, a in B.algebra(st.roots)]
    vis = [(n, a) for n, a in al if np.abs(a[:, :8]).max() > 1e-6]
    a4 = next((a for n, a in vis if n == "D3"), None)
    if a4 is None:
        return None
    w, r = (next(a for n, a in vis if n == "A1" and np.abs(a @ v).max() > 1e-6) for v in (q[2], q[3]))
    return a4, w, r, [(n, a) for n, a in al if np.abs(a[:, :8]).max() < 1e-6]


def index(o, a4, w, r):
    """sum over the fields of the index of (weak, SU(4), right), from the weights: sum of (charge along one root)^2 / 4 for su(2) and / 4 x 1 for SU(4)"""
    f = lambda a: float(o.m @ (np.round(o.X @ a) ** 2)) / 4
    return np.array([f(w[0]), f(a4[0]), f(r[0])])


def stored():
    """the 25 contents as listed in data/build_color.txt: hidden forces, entry, reading"""
    f = T6.HERE / "build_color.txt"
    t = f.read_text() if f.exists() else T6.subprocess.run(["git", "show", "HEAD:agents/opus-5.5-high/data/build_color.txt"], capture_output=True, text=True, check=True).stdout
    return [(m[1].strip(), ("B", *(int(x) for x in m[2].split(","))), int(m[3])) for m in re.finditer(r"^    (.*?) \| \('B', ([\d, ]+)\) (\d+) \| ups by", t, re.M)]


def gate():
    """the 25 contents of the visible block SU(4) x SU(2) x SU(2)R x SU(2)': all (6) light, everything else at v = 0.17 Ms"""
    rows = []
    for nm, e, z in stored():
        st, q = B.make(*e), B.reading(e[0], e[1], z)
        a4, w, r, hid = frame(st, q)
        # gauginos of SU(4) x SU(2) x SU(2) are absent (their label is odd or even as the forces); every fermion field is counted
        t = index(st.f, a4, w, r) * 2 / 3 - np.array([4, 4, 4])
        s = index(st.b, a4, w, r) / 3
        W = np.round(st.f.X @ np.vstack([a4, w, r]).T).astype(int)
        m = next(i for i in range(3) if (np.round(a4 @ a4.T)[i] != 0).sum() == 3)
        v = lambda *x: int(st.f.m[(W == np.array(x)).all(1)].sum())
        six = [0, 0, 0]
        six[m] = 1
        n6, n22, big = v(*six, 0, 0), v(0, 0, 0, 1, 1), v(*six, 1, 1)
        p = t - n6 * K.S6 - big * K.G
        o, MR = off(.17, n6, p, big=big) or (99, 0)
        o1 = (off(.17, n6, p, s, big=big) or (99, 0))[0]
        rows.append((o, o1, n6, n22, big, np.round(p, 1).tolist(), np.round(s, 1).tolist(), nm, e, z, MR))
    print("(6) fermions, (2,1,2) fermions, (6,2,2); coefficient of the rest at v (weak, SU(4), right) and W; distance; with the scalars at 0.1 Ms")
    for o, o1, n6, n22, big, p, s, nm, e, z, MR in sorted(rows, key=lambda x: x[0]):
        print(f"  {o:+.1f} {'PASS' if abs(o) < 1 else 'low' if o < -1 else 'no':4} | {n6} {n22} {big} | {p} W {p[0] - p[1]:+.1f} | scalars {s}: {o1:+.1f} | M_R {MR:.0e} | {nm} | {e} {z}")


def use(n):
    """make the tools of build_tie6 work on the n-th content of the gate list instead of D17"""
    nm, e, z = stored()[int(n)]
    st, q = B.make(*e), B.reading(e[0], e[1], z)
    a4, w, r, hid = frame(st, q)
    big = [a for k, a in hid if k in ("A7", "A5")]
    H = big[0]
    T6.d17 = lambda: (st, a4, [w, r], H, np.arange(0))
    print("==", nm, e, z, "| hidden", [k for k, _ in hid])
    return st, a4, w, r, H


def sym(n):
    use(n)
    st, R, F, good, _ = T6.charge("90")


NAMES = {(1, 0, 0, 0, 0): "(6)", (0, 0, 0, 1, 1): "(2,1,2)", (1, 0, 0, 1, 1): "(6,2,2)", (0, 1, 0, 1, 0): "F_L", (0, 0, 1, 1, 0): "F_L", (0, 1, 0, 0, 1): "F_R", (0, 0, 1, 0, 1): "F_R", (0, 0, 0, 1, 0): "hid 2L", (0, 0, 0, 0, 1): "hid 2R"}


def free(st, R, L, x):
    """charged fermions that no product of these scalars can make massive: {kind: how many pairs or real fields}, net families not counted"""
    fr, hf, out = st.f.raw.reshape(len(st.f.nm), -1), K.right(st.f, True), C()
    for k, (I, J) in L.items():
        if not I or not J:
            out[NAMES.get(k[:5], str(k)), k[5:]] += 0
            continue
        ok = np.array([[st.f.s[i] == st.f.s[j] and x.has(fr[i] + fr[j], hf[i] + hf[j]) for j in J] for i in I])
        n = min(int(st.f.m[I].sum()), int(st.f.m[J].sum())) - T6.rank(st, (I, J), ok)
        if n:
            out[NAMES.get(k[:5], str(k)), k[5:]] += n
    return {k[0] + (" x 8" if any(k[1]) else ""): v for k, v in out.items() if v}


KIN = {"d": (0, 1, 0, 2), "L": (0, 0, 1, -3), "Q": (1, 0, 1, 1), "u": (0, 1, 0, -4), "e": (0, 0, 0, 6)}


def after(st, R, H, a4, w, r, on, full=False):
    """breaker on: scalars, forces, and the pairs of each kind that get mass with at most 0, 1, 2 and any number of breaker fields"""
    br, q = T6.breakers(st, R, a4, [w, r], H)
    s = np.r_[on, br]
    al, fi = B.point(st, st.b.X[s])
    s = s[al]
    bs = np.array([i for i in s if i in set(br)], int)
    rt, rk = B.stay(st, s)
    h8 = int((np.abs(rt[:, :8]) < 1e-7).all(1).sum())
    raw, fr, hb, hf = st.b.raw.reshape(len(st.b.nm), -1), st.f.raw.reshape(len(st.f.nm), -1), K.right(st.b, False), K.right(st.f, True)
    x, y = T6.Lattice(raw[on], hb[on]), T6.Lattice(raw[s], hb[s])
    prod, one = [{tuple([0] * 27)}], {tuple(g * np.r_[raw[i], hb[i]]) for i in bs for g in (1, -1)}
    for _ in range(2):
        prod.append({tuple(np.add(a, b)) for a in prod[-1] for b in one})
    Wq, hid, out = T6.six_y(st, q), np.abs(st.f.X @ H.T).max(1) > 1e-6, {}
    for nm, v in KIN.items():
        I, J = ([i for i in range(len(Wq)) if tuple((g * Wq[i]).tolist()) == v and not hid[i]] for g in (1, -1))
        n = min(int(st.f.m[I].sum()), int(st.f.m[J].sum()))
        res = []
        for k in ((0, 1, 2, 9) if full else (9,)):
            ok = np.array([[y.has(fr[i] + fr[j], hf[i] + hf[j]) if k == 9 else any(x.has((t := np.add(p, np.r_[fr[i] + fr[j], hf[i] + hf[j]]))[:24], t[24:], m) for m in range(k + 1) for p in prod[m]) for j in J] for i in I]).reshape(len(I), len(J))
            res.append(T6.rank(st, (I, J), ok) if n else 0)
        out[nm] = n, *res
    return {"off": len(on) - int(np.isin(on, s).sum()), "breakers": len(bs), "signs": sorted(np.round(st.b.X[bs] @ r[0]).astype(int).tolist()), "roots ours, hidden": (len(rt) - h8, h8), "rank": rk, "D": round(fi, 2)}, out, s, q


def vac(n, least="4", limit="85"):
    """the vacua kept by the charges of `sym`: scalars neutral under them, D = 0, forces left, what stays without mass at any order"""
    t0 = time.time()
    st, a4, w, r, H = use(n)
    st, R, F, good, _ = T6.charge("90")
    P = np.eye(22) - R.T @ np.linalg.solve(R @ R.T, R)
    four, ne = T6.hidden28(st, R) if len(H) == 7 else np.zeros(0, int), B.neutral(st, R)
    raw, hb, L, seen = st.b.raw.reshape(len(st.b.nm), -1), K.right(st.b, False), T6.weights(st, R), {}
    for m, d, x in sorted(good, key=lambda g: (-g[0], g[1])):
        if m < int(least) or (len(four) and np.abs(x @ P @ st.b.X[four[0]]).max() > 1e-6):
            continue
        s = np.r_[ne[(np.abs(st.b.X[ne] @ x.T) < 1e-6).all(1)], four].astype(int)
        al, fi = B.point(st, st.b.X[s])
        on = s[al]
        if not len(on) or not set(four) <= set(on) or tuple(sorted(on)) in seen:
            continue
        rt, rk = B.stay(st, on)
        f = free(st, R, L, T6.Lattice(raw[on], hb[on]))
        seen[tuple(sorted(on))] = 1
        print(f"  charges kept {d}, protects {m}: scalars on {len(on)}, D term {fi:.2f}, roots {len(rt)}, rank {rk} | without mass at any order {f}", flush=True)
        if time.time() - t0 < float(limit):
            i, o, s, q = after(st, R, H, a4, w, r, on)
            print("      breaker:", i, "| pairs, massive at any order:", o, flush=True)


def lines(n, limit="80"):
    """every single charge inside the spaces of `sym` that is fixed by asking one or two more scalars to be neutral: the vacua where the breaker gives mass to all the spare d and L"""
    t0 = time.time()
    st, a4, w, r, H = use(n)
    st, R, F, good, _ = T6.charge("60")
    P = np.eye(22) - R.T @ np.linalg.solve(R @ R.T, R)
    four, ne = T6.hidden28(st, R) if len(H) == 7 else np.zeros(0, int), B.neutral(st, R)
    raw, hb, L = st.b.raw.reshape(len(st.b.nm), -1), K.right(st.b, False), T6.weights(st, R)
    S = {}
    for _, _, x in good:
        if len(four):
            x = T6.cut(x, P @ st.b.X[four[0]])
        if len(x):
            S[T6.name(x)] = x
    todo = [x for x in S.values()]
    while todo:
        x = todo.pop()
        if len(x) > 1:
            for i in ne:
                y = T6.cut(x, st.b.X[i])
                if 0 < len(y) < len(x) and T6.name(y) not in S:
                    S[T6.name(y)] = y
                    todo.append(y)
    one = [x for x in S.values() if len(x) == 1]
    print("spaces", len(S), "single charges", len(one), f"{time.time() - t0:.0f} s", flush=True)
    sets = {}
    for x in one:
        z = np.r_[ne[np.abs(st.b.X[ne] @ x[0]) < 1e-6], four].astype(int)
        sets.setdefault(tuple(sorted(z.tolist())), x[0])
    br, q = T6.breakers(st, R, a4, [w, r], H)
    fr, hf = st.f.raw.reshape(len(st.f.nm), -1), K.right(st.f, True)
    Wq, hid = T6.six_y(st, q), np.abs(st.f.X @ H.T).max(1) > 1e-6
    IJ = {nm: [[i for i in range(len(Wq)) if tuple((g * Wq[i]).tolist()) == v and not hid[i]] for g in (1, -1)] for nm, v in KIN.items() if nm in "dL"}

    def lifted(s):
        y = T6.Lattice(raw[s], hb[s])
        return all(min(int(st.f.m[I].sum()), int(st.f.m[J].sum())) == T6.rank(st, (I, J), np.array([[y.has(fr[i] + fr[j], hf[i] + hf[j]) for j in J] for i in I])) for I, J in IJ.values())
    c, keep, n6 = C(), [], {k: v for k, v in L.items() if k[:5] == T6.SIX[:5]}
    print("different sets of neutral scalars", len(sets), flush=True)
    for k in sorted(sets, key=len, reverse=True):
        if time.time() - t0 > float(limit):
            c["not reached"] += 1
            continue
        z = np.array(k)
        g = free(st, R, n6, T6.Lattice(raw[z], hb[z])).get("(6)", 0)
        if g < 4:
            c["fewer than four (6) protected"] += 1
            continue
        if not lifted(np.r_[z, br]):
            c["some d or L never gets a mass"] += 1
            continue
        try:
            al, fi = B.point(st, st.b.X[z])
        except AssertionError:
            c["D = 0 not decided"] += 1
            continue
        on = z[al]
        if not len(on) or not set(four) <= set(on):
            c["the (28) cannot be on"] += 1
            continue
        f = free(st, R, L, T6.Lattice(raw[on], hb[on]))
        i, o, s, q = after(st, R, H, a4, w, r, on)
        left = {a: v[0] - v[1] for a, v in o.items() if v[0] - v[1]}
        c[f"passes the filter: without mass {f}; left with the breaker {left}; roots {i['roots ours, hidden']} rank {i['rank']}"] += 1
        keep.append((f, left, i, sets[k], on))
    for a, b in sorted(c.items()):
        print("  ", b, a)
    return st, a4, w, r, H, R, keep


def pick(n, limit="75"):
    """store the vacua of `lines` in which nothing charged is left: only (6) light above M_R, our forces and the hidden one at the end; most protected first, then most scalars"""
    st, a4, w, r, H, R, keep = lines(n, limit)
    good = [x for x in keep if not x[1] and set(x[0]) == {"(6)"} and x[2]["rank"] == 8 and x[2]["roots ours, hidden"] == (8, 8) and not x[2]["off"]]
    good.sort(key=lambda x: (-x[0]["(6)"], -len(x[4]), x[4].tolist()))
    nm, e, z = stored()[int(n)]
    (T6.HERE / "build_few2.json").write_text(json.dumps({"content": nm, "entry": e, "reading": z, "shifts": {"V1": [v.tolist() for v in st.V1], "V2": [v.tolist() for v in st.V2], "d": [v.tolist() for v in st.d], "phase": int(st.t)},
                                                         "vacua": [{"protected (6)": x[0]["(6)"], "breakers": x[2]["breakers"], "charge": np.round(x[3], 6).tolist(), "scalars": x[4].tolist(), "classes": dict(C(st.b.nm[i] for i in x[4]))} for x in good]}, indent=0, default=int))
    print("stored", len(good), dict(C(x[0]["(6)"] for x in good)))


def look(n, first="0", last="2"):
    """masses in the stored vacua: spares by one and three scalars, d and L by number of breaker fields, ups by Higgs"""
    st, a4, w, r, H = use(n)
    R = np.vstack([a4, w, r, H])
    L, T, hf, hb = T6.weights(st, R), N.Terms(st), K.right(st.f, True), K.right(st.b, False)
    for j, v in list(enumerate(T6.load("build_few2.json")["vacua"]))[int(first):int(last)]:
        on = np.array(v["scalars"])
        pr = B.matrix(st, on, T)
        print("vacuum", j, "protected", v["protected (6)"], "scalars", len(on), v["classes"])
        for k, (I, J) in L.items():
            if I and J:
                x = K.ranks(st, on, I, J, pr, hf, hb)
                print("    ", NAMES.get(k[:5], k), "hidden" if any(k[5:]) else "", "fields", x[0], "mirrors", int(st.f.m[J].sum()), "by one, by three", x[1:])
        i, o, s, q = after(st, R, H, a4, w, r, on, True)
        pr = B.matrix(st, s, T)
        print("     breaker:", i, "\n      pairs, with at most 0, 1, 2, any breakers:", o, "\n      ups by Higgs:", {k: x for k, x in B.higgs(st, np.vstack([q[:3], q[3]]), pr, T)["up"].items() if k[1]}, flush=True)


def table(n, first="0", last="99"):
    """all stored vacua in one line: spares by one and three scalars (numbers massive), hidden doublets as states so that Sp(8) can pair them, d pairs by breakers, ups"""
    st, a4, w, r, H = use(n)
    R = np.vstack([a4, w, r, H])
    L, T, hf, hb = T6.weights(st, R), N.Terms(st), K.right(st.f, True), K.right(st.b, False)
    raw, fr = st.b.raw.reshape(len(st.b.nm), -1), st.f.raw.reshape(len(st.f.nm), -1)
    W, hid = np.round(st.f.X @ np.vstack([a4, w, r]).T).astype(int), np.abs(st.f.X @ H.T).max(1) > 1e-6
    for j, v in list(enumerate(T6.load("build_few2.json")["vacua"]))[int(first):int(last)]:
        on = np.array(v["scalars"])
        pr, x, txt = B.matrix(st, on, T), T6.Lattice(raw[on], hb[on]), []
        for nm, k in (("(2,1,2)", T6.TWO), ("(6)", T6.SIX)):
            txt.append(f"{nm} {K.ranks(st, on, *L[k], pr, hf, hb)}")
        for nm, k in (("(2L;8)", (0, 0, 0, 1, 0)), ("(2R;8)", (0, 0, 0, 0, 1))):
            I, J = ([i for i in range(len(W)) if (g * W[i] == k).all() and hid[i]] for g in (1, -1))
            ok = np.array([[st.f.s[i] == st.f.s[q] and x.has(fr[i] + fr[q], hf[i] + hf[q]) for q in J] for i in I])
            txt.append(f"{nm} {K.ranks(st, on, I, J, pr, hf, hb)} any {T6.rank(st, (I, J), ok)}")
        i, o, s, q = after(st, R, H, a4, w, r, on, True)
        ups = {k: y for k, y in B.higgs(st, np.vstack([q[:3], q[3]]), B.matrix(st, s, T), T)["up"].items() if k[1]}
        print(j, "protected", v["protected (6)"], "scalars", len(on), "|", "; ".join(txt), "| d", o["d"], "L", o["L"], "| ups", ups, flush=True)


def square(O, f=T6.steps):
    """T6.steps for a table with more fields than mirrors: the missing mirrors are columns without mass"""
    n = max(O.shape)
    P = np.full((n, n), np.inf)
    P[:O.shape[0], :O.shape[1]] = O
    return f(P)


def orders(n, *which):
    """least number of scalars of the mass of every spare in the given vacua, to all orders; d pairs with the breaker on, a breaker costing 5.8 scalars (v_B / Ms = 3.4e-5 = 0.17^5.8).  Written after every kind in data/build_few2_orders.json, so that it can go on"""
    f, cb = T6.HERE / "build_few2_orders.json", 5.8
    st, a4, w, r, H = use(n)
    R = np.vstack([a4, w, r, H])
    fr, hb, hf, hid = st.f.raw.reshape(len(st.f.nm), -1), K.right(st.b, False), K.right(st.f, True), np.abs(st.f.X @ H.T).max(1) > 1e-6
    for v in which:
        D = json.loads(f.read_text()) if f.exists() else {}
        out = D.setdefault(v, {})
        on = np.array(T6.load("build_few2.json")["vacua"][int(v)]["scalars"])
        i, o, s, q = after(st, R, H, a4, w, r, on)
        Wq, W = T6.six_y(st, q), np.round(st.f.X @ np.vstack([a4, w, r]).T).astype(int)
        # the hidden doublets as states, because Sp(8) pairs them; the rest without hidden charge
        pick = {"six": (T6.SIX, False, on), "two": (T6.TWO, False, on), "fr": ((0, 1, 0, 0, 1), False, on), "fl": ((0, 1, 0, 1, 0), False, on), "big": ((1, 0, 0, 1, 1), False, on), "hr": ((0, 0, 0, 0, 1), True, on), "hl": ((0, 0, 0, 1, 0), True, on), "d": (KIN["d"], False, s)}
        for k, (x, h, use_) in pick.items():
            if k in out:
                continue
            t = Wq if k == "d" else W
            x = np.array(x)[:t.shape[1]]
            I, J = (np.array([i for i in range(len(t)) if (g * t[i] == x).all() and hid[i] == h], int) for g in (1, -1))
            c, lat, O, seen = np.where(np.isin(use_, on), 1., cb), T6.Lattice(st.b.raw.reshape(len(st.b.nm), -1)[use_], hb[use_]), np.full((len(I), len(J)), np.inf), {}
            for a, i in enumerate(I):
                for b, j in enumerate(J):
                    y = tuple(np.r_[fr[i] + fr[j], hf[i] + hf[j]])
                    if y not in seen:
                        z = T6.shortest(st.f.X[i] + st.f.X[j], hf[i] + hf[j], st.b.X[use_], hb[use_], c, 20) if lat.has(fr[i] + fr[j], hf[i] + hf[j]) else None
                        seen[y] = np.inf if z is None else float(c @ (z[0] + z[1]))
                    O[a, b] = seen[y]
            a, b = (np.repeat(np.arange(len(m)), st.f.m[m]) for m in (I, J))
            e = [round(z, 1) if np.isfinite(z) else None for z in square(O[np.ix_(a, b)])]
            out[k] = e[4::8] if h else e                                 # eight states of the 8, one entry for each
            f.write_text(json.dumps(D))
            print(v, k, e if not h else C(e), "asked", len(seen), flush=True)


def proton(n, which="0"):
    """T6.proton for a vacuum of this string: do the scalar triplets of its (6) touch QQ, QL, ud, ue of the light families"""
    on = [int(i) for i in T6.load("build_few2.json")["vacua"][int(which)]["scalars"]]
    st, a4, w, r, H = use(n)
    T6.d17, T6.load = (lambda: (st, a4, [w, r], H, np.array(on))), (lambda name: [{"index": on}])
    T6.proton()


def forces(*which):
    """forces in the vacua `which` with nothing fitted: a mass with n scalars and k breaker fields is Ms e^n (v_B / Ms)^k, v_B = M_R / 0.55, orders from `orders`; M_R comes from the hypercharge"""
    A = {"fr": [0, 4, 8], "fl": [8, 4, 0], "hr": [0, 0, 8], "hl": [8, 0, 0]}        # one (4,2R) or (4,2L) with its mirror; one (2;8), which Sp(8) lets pair with itself or another
    K.ABOVE |= {k: np.array(x) / 3 for k, x in A.items()} | {"s": np.array([10.3, 7., 7.7])}
    K.BELOW |= {k: np.zeros(3) for k in ("fr", "fl", "hr", "hl", "s")}
    D = T6.load("build_few2_orders.json")

    def door(z):
        """(breakers, scalars) of a cost"""
        return next((k, round(z - 5.8 * k)) for k in range(9) if abs(z - 5.8 * k - round(z - 5.8 * k)) < .05)

    def run(o, e, sc=None, c=1., lift=0):
        MR, n6 = 1e13, sum(x is None for x in o["six"])
        ds = [door(z) for z in o["d"] if z]
        for _ in range(12):
            G = collections.defaultdict(lambda: [0, 0])
            for k in ("six", "two", "big", "fr", "fl", "hr", "hl"):
                for x in o[k]:
                    if x:
                        m = G[k, min(MS, c * MS * e**x)]
                        m[0] += 1
                        m[1] += k in ("two", "big")                # under M_R the d pairs of the sextets are followed by ds
            for k, n in ds:
                G["six", max(1e3, lift, min(MR if k else MS, c * MS * (MR / .55 / MS)**k * e**n))][1] += 1
            G["six", 1e3][0] += n6
            if sc:
                G["s", sc * MS][0] += 1
            r = K.stair([(k, *x, m) for (k, m), x in G.items()])
            if r is None or abs(r[0] / MR - 1) < .01:
                break
            MR = r[0]
        return r

    s = lambda r: "none" if r is None else f"{r[3] - r[2]:+.1f} (M_R {r[0]:.0e})"
    print("wanted, written before: |off| < 1 at e = 0.17, scalars at the string scale")
    for v in which or D:
        o = D[v]
        ds = [z and door(z) for z in o["d"]]
        print(f"vacuum {v}: light (6) {sum(x is None for x in o['six'])} | orders", {k: x for k, x in o.items() if k != "d"}, "| d pairs (breakers, scalars)", ds)
        print("   e:", {e: s(run(o, e)) for e in (.06, .1, .17, .3, .5)}, "\n   e 0.17, scalars at 0.1 Ms:", s(run(o, .17, .1)), "| coefficients 3, 1/3:", s(run(o, .17, c=3)), s(run(o, .17, c=1 / 3)), "| all d pairs at M_R:", s(run(o, .17, lift=1e14)), "\n   d masses at e 0.17:", [f"{MS * (run(o, .17)[0] / .55 / MS)**k * .17**n:.0e}" for k, n in filter(None, ds) if k], flush=True)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
