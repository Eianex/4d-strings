# ruff: noqa: E501, E741, N803, N806
"""build-free70: what string 70 has to break its SU(6), and directions that keep top and bottom on the same Q (report build-free70.md)

Needs the local files of build_vac24.py and, for string 70, those of build_twelve.py.
six70                : chiral scalars of string 70 by SU(6) representation, and the sign of the SU(6) generator X on every neutral component
pairs N              : first-order tops and bottoms on the same Q: which H_u, and which two five-plets F = (d, H_d)
same N COLUMN HOLD NEED ORDER SECONDS CLOCK SEED EXTRA : directions with D = F = 0 that keep H_u number COLUMN and the five-plets HOLD (i,j) free of any mass, with one of the sets NEED on (a,b;c ... or -); EXTRA = further rows, one of which must be married (d:2/d:8 ... or -)
show N FIELDS SEEDS  : content and powers of e, with each light H_d alone
"""
import collections
import sys
import time

import numpy as np

if sys.argv[1:2] != ["six70"]:                                            # build_vac24 changes the lattice for the whole process
    import build_vac24 as V

    K3 = V.K3
C = collections.Counter


def six70():
    import build_weakthree
    st = build_weakthree.Str("70:0")
    r = next(r for n, r in st.names if "colour" in n)
    c = C()
    for a in range(len(st.p)):
        l = [np.round(x @ st.p[a]).astype(int) for _, x in st.names]
        if all((x >= 0).all() for x in l):
            c[st.born(st.box[a], st.z[a]), st.rep(st.p[a])] += 1
    for k, v in sorted(c.items()):
        if "colour" in k[1]:
            print("    ", v, *k)
    R = st.cr                                                              # X: in the span of SU(6), zero on colour and on the roots inside the other three indices
    T = np.linalg.svd(r)[2][:5]
    free = R[np.abs(R @ st.S[:2].T).max(1) < 1e-6]
    X = np.linalg.svd(np.vstack([st.S[:2] @ T.T, free @ T.T]))[2][-1] @ T
    X /= np.abs(R @ X).max() / 2
    print("roots of SU(6)", len(R), "| values of X on them", sorted(C(np.round(R @ X, 3).tolist()).items()))
    for what, P in (("neutral chiral", st.p[st.neutral]), ("all neutral, odd boxes included", st.o.s.out["s"][0][st.o.neutral] if "s" in st.o.s.out else np.zeros((0, 33)))):
        print(what, sorted(C((np.round(P @ X, 3) + 0.).tolist()).items()))


def pairs(n):
    st = V.Str(int(n))
    F = st.o.p.F
    Hu, Hd = V.partners(st)
    c = st.o.p.g * st.S[3]
    born = lambda i: V.born(st, i)

    def hit(A, B, H, sa, ok=lambda a, b: True):
        return [(a, b, h) for a, i in enumerate(A) for b, j in enumerate(B) for h, k in enumerate(H) if np.abs(st.fp[i] - sa + st.fp[j] + st.p[k]).max() < 1e-6 and st.ok([st.fz[i], st.fz[j], st.z[k]])]
    up, down = hit(F["Q"], F["u"], Hu, 0.), hit(F["Q"], F["d"], Hd, c)
    print("string", n)
    for h in range(len(Hu)):
        t = [(a, b) for a, b, x in up if x == h]
        for a, b in t:
            d = sorted({tuple(sorted((i, j))) for q, i, j in down if q == a})
            print(f"     H_u {h} ({st.born(st.box[Hu[h]], st.z[Hu[h]])}): top Q{a} ({born(F['Q'][a])}) u{b} ({born(F['u'][b])}), {len(t)} with this H_u | bottom on the same Q:", [(i, j, born(F["d"][i]), born(F["d"][j])) for i, j in d] or "none")


def same(n, column, hold, need="-", order="4", seconds="90", clock="20", seed="0", extra="-", strict="6", show="0", allq="1"):
    """STRICT: products of up to so many fields that would give mass to a free five-plet are forbidden; longer ones are allowed (small mixing); COLUMN -1: no H_u kept; ALLQ 0: Q pairs may stay"""
    t0, st, rng = time.time(), V.Str(int(n)), np.random.default_rng(int(seed))
    hold = {int(x) for x in hold.split(",")}
    assert int(strict) <= 6
    bad0 = [tuple(c) for c in K3.twins(st, st.neutral) + K3.small(st, st.neutral)]
    bad, cuts, mass, must = {frozenset(c) for c in bad0}, list(bad0), [], set()
    want = [("Q", allq == "1"), ("d", False), ("L", False)]
    for q, (k, all_) in enumerate(want):
        m = K3.options(st, k, 6 if k == "d" else int(order), bad)
        if k == "d":
            cuts += list({tuple(sorted(set(x))) for (r, c), v in m.items() if c == int(column) or r in hold for x in v if c == int(column) or len(x) + 2 <= int(strict)})
            for r, c in sorted(m) if int(show) else ():
                if r in hold:
                    print("     would marry F", r, "with", c, [x for x in m[r, c] if len(x) < 4])
            m = {(r, c): v for (r, c), v in m.items() if c != int(column) and r not in hold}
        mass.append({rc: [x for x in v if len(x) + 2 <= int(order)] for rc, v in m.items()})
        if all_:
            must |= {(q, c) for c in range(len(st.o.p.F["~" + k]))}
    gone = {c for c in cuts if len(c) == 1}
    print("string", n, "H_u", column, "five-plets free", sorted(hold), "| fields that must stay off", len(gone), "| columns of d that can still marry", sorted({c for (r, c), v in mass[1].items() if any(not any(set(g) <= set(x) for g in cuts) for x in v)}), round(time.time() - t0), "s", flush=True)
    for g in need.split("/") if need != "-" else ():
        mass.append({(0, 0): [tuple(int(x) for x in a.split(",")) for a in g.split(";")]})
        must.add((len(mass) - 1, 0))
    names = [k for k, _ in want]
    force = [(names.index(x.split(":")[0]), [int(y) for y in x.split(":")[1].split(",")]) for x in extra.split("/")] if extra != "-" else []
    cuts = [c for c in cuts if not any(d != c and set(d) < set(c) for d in cuts if len(d) < len(c))]
    k = 0
    while time.time() - t0 < float(seconds):
        k += 1
        status, on, u, got, bound = V.program(st, mass, must, cuts, limit=float(clock), size=.01 * (1 + 4 * rng.random(len(st.neutral))), force=force)
        if on is None:
            print("no set, status", status, "(2 = none exists, 1 = clock) | rounds", k, round(time.time() - t0), "s", flush=True)
            return
        new = {tuple(sorted(set(x))) for x, _ in K3.terms(st, on, 6)}
        if new:
            cuts += [c for c in new if not any(set(d) < set(c) for d in new if d != c)]
            continue
        light, res, made = V.pattern(st, on, mass=np.zeros(len(st.o.p.F["d"])))
        got = [x for x in got if x[0] < 3]
        print("married", len(got), "bound", round(bound, 1), "fields", len(on), ",".join(map(str, on)), "| sizes", [round(x, 2) for x in u], "| (fields, antifields)", light, "|", {a: res[a][0][0] for a in ("up", "down", "lepton") if a in res}, "| down and top-bottom with one H_d:", {a[1]: (b[0][0] if a[0] == "down" else [x[1][0] for x in b]) for a, b in res.items() if a[0] in ("down", "top-bottom") and len(a) == 2 and a[1] in [f"H_d {h}" for h in hold] + ["H_d mixture"]}, "| light d", {i: w for i, w in enumerate(made["d"]) if w > .02}, "H_u", [i for i, w in enumerate(made["H_u"]) if w > .02], "| round", k, round(time.time() - t0), "s", flush=True)
        cuts.append(tuple(on))
    print("rounds", k, "clock")


def charge(n, off, want):
    """with the neutral fields OFF at zero: can each field of WANT be on with D = 0 (linear, nothing else asked)?  If not, a charge X with X . p >= 0 on every other neutral field and > 0 on it"""
    from scipy.optimize import linprog
    st, off = V.Str(int(n)), {int(x) for x in off.split(",")} if off != "-" else set()
    N = [int(a) for a in st.neutral if int(a) not in off]
    P = st.p[N]
    U, s, B = np.linalg.svd(st.p[st.neutral], full_matrices=False)
    B = B[s > 1e-9]                                                       # Cartan directions that the neutral fields feel
    for w in (int(x) for x in want.split(",")):
        k = N.index(w)
        r = linprog(np.zeros(len(N)), A_eq=(P @ B.T).T, b_eq=np.zeros(len(B)), bounds=[(1 if i == k else 0, None) for i in range(len(N))], method="highs")
        if r.status == 0:
            print("     field", w, st.born(st.box[w], st.z[w]), st.rep(st.p[w]), "can be on, with", [N[i] for i in np.flatnonzero(r.x > 1e-9)])
            continue
        d = len(B)                                                        # X = x . B; few non-zero values: least sum of X . p
        q = linprog(np.ones(len(N)) @ P @ B.T, A_ub=-(P @ B.T), b_ub=np.zeros(len(N)), A_eq=(P[k] @ B.T)[None], b_eq=[1], bounds=[(None, None)] * d, method="highs")
        X = q.x @ B
        v = np.round(P @ X, 4) + 0.
        print("     field", w, st.born(st.box[w], st.z[w]), st.rep(st.p[w]), "cannot be on: X . p =", dict(sorted(C(v.tolist()).items())), "| positive", [(N[i], float(v[i])) for i in np.flatnonzero(v > 1e-6)][:30], "| on the fields put to zero", {a: round(float(st.p[a] @ X), 4) for a in sorted(off)})


def why(n, off, base, want):
    """for each W of WANT: with the fields BASE and W on and OFF at zero, which neutral fields are still allowed by the forbidden pairs, and then the same question as charge()"""
    st = V.Str(int(n))
    off, base = {int(x) for x in off.split(",")}, {int(x) for x in base.split(",")}
    bad = [set(c) for c in K3.twins(st, st.neutral) + K3.small(st, st.neutral)]
    F = st.o.p.F
    print("Q pairs married by", K3.options(st, "Q", 3, {frozenset(b) for b in bad}), "| u has", len(F["~u"]), "pairs")
    for w in (int(x) for x in want.split(",")):
        on = base | {w}
        hit = [b for b in bad if b <= on]
        out = off | {a for b in bad for a in b - on if len(b - on) == 1}
        print("  with", sorted(on), "already forbidden:" if hit else "", hit or "", "| fields put to zero", len(out))
        if not hit:
            charge(n, ",".join(map(str, sorted(out))), ",".join(map(str, sorted(on))))


if __name__ == "__main__":
    {"six70": six70, "pairs": pairs, "same": same, "charge": charge, "why": why, "show": lambda n, on, seeds="3", top="7": V.powers(n, on, top, seeds, " " + ",".join(f"{.001 * (i + 1):.3f}" for i in range(len(V.Str(int(n)).o.p.F["d"]))))}[sys.argv[1]](*sys.argv[2:])
