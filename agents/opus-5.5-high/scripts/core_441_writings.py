# ruff: noqa: E501
r"""CORE-28, second part: the parents of one string  (R11240-R11259).

N* = all left momenta of the string, N0 = the left momenta of its own currents.  N*/N0 = Z2^2 x Z3^3, with labels (a, c, beta): class g^a, glue c of E6, beta = 6 p.V mod 6; p^2 mod 2 is a quadratic form on it.
A PARENT (the string before dividing by g) is an isotropic line of the order-3 part times one of the order-2 part.  Z3^3 has 4 isotropic lines, Z2^2 has 2: (1,1,2)/6 on E6 for the first, (1,2,3)/6 for the second (core-check, R11003).
The right movers do not tell the 4 lines apart (48 maps of the 27 classes keep every right state, data/core_check_turns.txt), so the 4 parents are writings of the same string with the same right turn.
    python core_441_writings.py run W.pkl; single OUT.pkl W.pkl; three THREE.pkl W.pkl RUN.pkl; table W.pkl RUN.pkl THREE.pkl; why W.pkl; cubic W.pkl; lines W.pkl THREE.pkl; heavy THREE.pkl; best THREE.pkl n ...
RUN.pkl comes from core_441.py run.  About one hour in all, twenty minutes of it in `three`.
"""
import itertools
import pickle
import sys
import time
from collections import Counter

import numpy as np
from core_441 import ROOTS, ROWS, depth, fr, good, string
from core_families import comps, group, whole

T3 = [t for t in itertools.product(range(3), repeat=3) if any(t)]
key = lambda p: tuple(np.round(36 * p).astype(int).tolist())   # noqa: E731


def form(S):
    """p^2 mod 2 as a function of (a, c, beta), beta = 6 p.V mod 6."""
    return lambda a, c, b: (a * b / 3 - a * a * S.V2 + 4 * c * c / 3) % 2


def isotropic(S):
    """Isotropic lines: order-3 vectors (up to sign) and order-2 vectors, as labels (a, c, beta) in Z6 x Z3 x Z6."""
    Q = form(S)
    zero = lambda x: min(x % 2, -x % 2) < 1e-6   # noqa: E731
    up = lambda t: (4 * t[0] % 6, t[1], 4 * t[2] % 6)   # noqa: E731
    l3 = [up(t) for t in T3 if zero(Q(*up(t))) and next(x for x in t if x) == 1]
    l2 = [t for t in ((0, 0, 3), (3, 0, 0), (3, 0, 3)) if zero(Q(*t))]
    return l3, l2


def pair(S, L, t):
    """Scalar product mod 1 of every row of L (labels) with the label t."""
    Q = form(S)
    s = np.array([Q((a + t[0]) % 6, (c + t[1]) % 3, (b + t[2]) % 6) - Q(a, c, b) - Q(*t) for a, c, b in L]) / 2
    return s % 1


def momenta(S):
    """Every left momentum with norm up to 2, with its label."""
    P, L = [], []
    for a in range(6):
        for c in range(3):
            p = S.points(a, c, 2, exact=False)
            b = np.round(6 * p @ S.v)
            assert np.abs(6 * p @ S.v - b).max(initial=0) < 1e-5
            P.append(p)
            L += [(a, c, int(x) % 6) for x in b]
    P, L = np.concatenate(P), np.array(L)
    assert len({(x[0], key(p)) for p, x in zip(P, L.tolist(), strict=True)}) == len(P), "a momentum in two glue classes"
    n2 = (P * P).sum(1)
    Q = form(S)
    q = np.array([Q(*x) for x in L.tolist()])
    d = (n2 - q) % 2
    assert np.minimum(d, 2 - d).max() < 1e-5, "form"
    return P, L, n2


class Frames:
    """The 8 parents of a string.  self.F: list of {turn, stored, line, currents (roots R), floors f}, self.cl[k]: class 0-3 of every momentum."""

    def __init__(self, S):
        self.S = S
        self.P, self.L, self.n2 = P, L, n2 = momenta(S)
        self.at = {(x[0], key(p)): i for i, (p, x) in enumerate(zip(P, L.tolist(), strict=True))}
        l3, l2 = isotropic(S)
        assert (len(l3), len(l2)) == (4, 2), (l3, l2)
        U, inv = np.unique(L, axis=0, return_inverse=True)
        inv = inv.ravel()
        self.F, self.cl = [], []
        for t2, t3 in itertools.product(l2, l3):
            x3, x2 = np.round(3 * pair(S, U, t3)).astype(int) % 3, np.round(2 * pair(S, U, t2)).astype(int) % 2  # class of g: mod 3, mod 2
            cl = (x3 * 4 + x2 * 3)[inv] % 6
            line = {tuple((np.array(t3) * i + np.array(t2) * j) % (6, 3, 6)) for i in range(3) for j in range(2)}
            inside = np.array([tuple(u) in line for u in U.tolist()])[inv]
            cl = np.minimum(cl, 6 - cl)                                            # opposite charges: classes a and -a
            self.cl.append(cl)
            R = np.unique(np.round(P[inside & (np.abs(n2 - 2) < 1e-6)], 9) + 0., axis=0)
            self.F.append({"turn": "(1,1,2)/6" if t2 == (0, 0, 3) else "(1,2,3)/6", "stored": t3 == (0, 0, 4) and t2 == (0, 0, 3), "line": (t2, t3), "R": R, "currents": group(R),
                           "f": {a: 1 - n2[cl == a].min(initial=2) / 2 for a in range(4)}})

    def pays(self, k, i):
        """(class, depth of its floor, largest quantum of one parent force) of momentum number i in parent k."""
        F, c = self.F[k], int(self.cl[k][i])
        return c, F["f"][c], float((F["R"] @ self.P[i]).max() - 1)


def parents(S):
    """One record for every parent: kind of turn, currents, floors of the classes 0-3, net states that obey the rule, how."""
    Z, out = Frames(S), []
    net = [(Z.at[int(a), key(p)], abs(int(n)) / 2) for p, n, a in zip(S.P, S.n, S.s, strict=True)]
    for k, F in enumerate(Z.F):
        how, s = Counter(), Counter()
        for i, w in net:
            c, f, q = Z.pays(k, i)
            how[c, fr(f), fr(max(q, 0))] += w
            s["net"] += w
            s["turned"] += w * (c > 0)
            s["pass"] += w * good(f, q)
            s["pass turned"] += w * (c > 0 and good(f, q))
        out.append({x: F[x] for x in ("turn", "stored", "line", "currents")} | dict(s) | {"floors": tuple(fr(-F["f"][a]) for a in range(4)), "how": how} | {x: s[x] for x in ("pass", "turned", "pass turned")})
    return out


def finger(S):
    """Fingerprint of the massless net charges, the same for every writing: for each net weight, the histogram of its products with all the others."""
    G = np.round(36 * S.P @ S.P.T).astype(int)
    w = Counter()
    for g, n in zip(G, S.n, strict=True):
        w[tuple(sorted((x, y) for x, y in Counter(zip(g.tolist(), (S.n * np.sign(n)).tolist(), strict=True)).items())), abs(int(n))] += 1
    return hash(tuple(sorted(w.items()))), group(S.roots()), len(comps(S.roots()))


def run(out, *rows):
    R = {}
    for n in map(int, rows) if rows else [None, *range(len(ROWS))]:
        t0, S = time.time(), string(None if n == -1 else n)
        if not len(S.P):
            continue
        R[n] = {"finger": finger(S), "parents": parents(S)}
        print(n, R[n]["finger"][:2], f"{time.time() - t0:.1f} s", flush=True)
        for q in R[n]["parents"]:
            print("    ", "*" if q["stored"] else " ", q["turn"], q["currents"], "| floors", " ".join(q["floors"]), f"| pass {q['pass']:.0f} of {q['net']:.0f}; turned classes {q['pass turned']:.0f} of {q['turned']:.0f}", flush=True)
    pickle.dump(R, open(out, "wb"))


# ---------------------------------------------------------------- readings with three net families: what the known fields pay
KNOWN = "Q u d e L H Qb ub db eb".split()


def reading(P, pay, A, B, W):
    """({field: Counter of pay codes}, neutral fields that join the copies of colour and weak force, all irreps); one colour and weak component of every field, mirrors end in b (the mirror of L is H)."""
    from core_families_states import irreps, sm_labels
    from core_level2_scan import components
    lab = sm_labels(P, A, B, W)
    r = irreps(lab)
    g = 1 if r.get((0, 1, 1, 1), 0) > r.get((1, 0, 1, -1), 0) else -1
    c = components(lab, g)
    N = P[[z == (0, 0, 0, 0) for z in lab]]
    locks = tuple(int((np.abs(N @ X).max(1) > .5).sum()) if len(N) else 0 for X in ([A[0].T] if len(A) > 1 else []) + ([B[0][:, None]] if len(B) > 1 else []))
    return {f: Counter(pay[i] for i in c[f]) for f in KNOWN}, locks, r


class Costs:
    """Test B, state by state: (class (a, b), depth of its floor, largest quantum of one force of E8 x E8 x E6)."""

    def __init__(self, S):
        self.S, self.f = S, {}

    def __call__(self, a, p):
        z = [p - a * self.S.v - k * self.S.U.ravel() for k in range(3)]
        b = next(k for k in range(3) if whole(ROOTS @ np.r_[z[k][:16], np.zeros(8)]).all() and whole(ROOTS @ np.r_[np.zeros(16), z[k][16:]]).all())
        if (a, b) not in self.f:
            self.f[a, b] = depth(a * self.S.V + b * self.S.U)
        return (a, b), fr(self.f[a, b]), fr(max(0, (ROOTS @ p).max() - 1))


def three(out, wpkl, runpkl):
    """One row for every fingerprint (the one with most states that pass test B): every reading with three net families at levels 1 or 2, different ones only.  Pays: the 8 parents, then test B."""
    from core_families import FAMILY, readings, residue
    from core_families_states import chirals
    fam, seen, R = {k: 3 * n for k, n in FAMILY.items()}, set(), []
    full = {r["n"]: r["B"] for r in pickle.load(open(runpkl, "rb"))}
    for n, d in sorted(((n, d) for n, d in pickle.load(open(wpkl, "rb")).items() if n is not None), key=lambda x: (-full[x[0]], x[0])):
        if d["finger"][:2] in seen:
            continue
        seen.add(d["finger"][:2])
        t0, S = time.time(), string(n)
        S.fac = comps(S.roots())
        r = readings(S)
        rec = {"n": n, "group": d["finger"][1], "families": {str(z): sorted(x[0] for x in c if len(set(x[:5])) == 1 and x[0] and not x[5]) for z, c in r.items()}, "kinds": [], "three": len(S.three)}
        if S.three:
            ch, Z = chirals(S), Frames(S)
            P, at = np.array([c[1] for c in ch]), [Z.at[int(c[0]), key(c[1])] for c in ch]
            tb = Costs(S)
            pay = [tuple((c, fr(f), fr(max(q, 0))) for c, f, q in (Z.pays(k, i) for k in range(8))) + (tb(c[0], c[1]),) for i, c in zip(at, ch, strict=True)]
            code = {x: i for i, x in enumerate(sorted(set(pay)))}
            code = np.array([code[x] for x in pay])
            done = Counter()
            for k3, k2, kY, A, B, W in S.three:
                X = np.c_[sum(np.round(P @ x.T) for x in A), sum(np.round(P @ y) for y in B), np.round(P @ W)].astype(int)
                N = (np.abs(X) < .5).all(1)
                near = [int((np.abs(P[N] @ x[0].reshape(-1, 24).T).max(1, initial=0) > .5).sum()) for x in (A, B)]
                h = min(np.sort(np.c_[s * X, code] @ [10**6, 10**4 * 31, 7919, 104729, 1]).tobytes() for s in (1, -1)), k3, k2, *near
                done[h] += 1
                if done[h] > 1:
                    continue
                f, locks, q = reading(P, pay, A, B, W)
                rec["kinds"].append({"levels": (k3, k2, kY), "exact": residue(S, A, B, W) in (fam, {k: -m for k, m in fam.items()}), "locks": locks, "fields": f, "irreps": q, "read": (A, B, W), "h": h})
            for k in rec["kinds"]:
                k["times"] = done[k.pop("h")]
        R.append(rec)
        print(n, rec["group"], rec["families"], "| three:", rec["three"], "kinds", len(rec["kinds"]), f"| {time.time() - t0:.1f} s", flush=True)
        pickle.dump(R, open(out, "wb"))


# ---------------------------------------------------------------- strings with one operation only
def simple(R):
    """Simple roots of one component, ordered by the Dynkin diagram: list of all orderings that give the same Cartan matrix as `like`."""
    f = R @ np.random.default_rng(5).normal(size=R.shape[1])
    P = R[f > 0]
    k = {key(x) for x in P}
    return np.array([x for x in P if not any(key(x - y) in k for y in P)])


def orderings(A, B):
    """Every permutation s with A[s][:, s] = B (Cartan matrices)."""
    out = [()]
    for i in range(len(B)):
        out = [(*s, j) for s in out for j in range(len(A)) if j not in s and all(A[j, s[k]] == B[i, k] for k in range(i))]
    return [list(s) for s in out]


def single(out, wpkl, *rows):
    """Strings with a parent E8 x E8 x E6: find the shift V of that parent, build E8 x E8 x E6 / g with nothing else and compare the net spectra."""
    from core_families import ROOT6, ROOT8, Net, right
    R0, base, res = right()[0], (simple(ROOT8), simple(ROOT8), simple(ROOT6)), {}
    D, seen = pickle.load(open(wpkl, "rb")), set()
    for n, d in D.items():
        if d["finger"][:2] in seen or rows and str(n) not in rows or n is None:
            continue
        seen.add(d["finger"][:2])
        Z = None
        for k, q in enumerate(d["parents"][:4]):
            if q["currents"] != "E8 x E8 x E6 x U(1)^0":
                continue
            Z = Z or Frames(string(n))
            F, hit = Z.F[k], None
            C = comps(F["R"])
            sm = []
            for c, b in zip(C, base, strict=True):
                s = simple(c)
                sm.append(s[orderings(np.round(s @ s.T).astype(int), np.round(b @ b.T).astype(int))[0]])
            for i in np.flatnonzero(Z.cl[k] == 1):
                V = np.array([np.linalg.lstsq(b, s @ Z.P[i], rcond=None)[0] for s, b in zip(sm, base, strict=True)])
                try:
                    S = Net(V).net(R0)
                except AssertionError:
                    continue
                if finger(S)[:2] == d["finger"][:2]:
                    hit = V
                    break
            res[n, k] = hit
            print(n, d["finger"][1], "| parent", k, "floors", q["floors"], "| one shift gives the same net spectrum:", hit is not None, "| V^2 by block x 36:", None if hit is None else np.round(36 * (hit * hit).sum(1), 3).tolist(), "| 6 V in E8, E8, E6 (products with simple roots):", None if hit is None else [np.round(6 * b @ v).astype(int).tolist() for v, b in zip(hit, base, strict=True)], flush=True)
            pickle.dump(res, open(out, "wb"))


def why(wpkl):
    """Net states that fail test A in the best parent.  Taking a force of the parent away never changes the glue class of the parent lattice: 'other glue' = the floor of the class g^a is not in the glue class of the state."""
    seen = set()
    for n, d in pickle.load(open(wpkl, "rb")).items():
        if d["finger"][:2] in seen or n is None:
            continue
        seen.add(d["finger"][:2])
        q = d["parents"][:4]
        k = max(range(4), key=lambda i: q[i]["pass"])
        S = string(n)
        Z, c = Frames(S), Counter()
        t2, t3 = Z.F[k]["line"]
        own = [min(tuple(int(x) for x in (np.array(u) + np.array(t3) * i + np.array(t2) * j) % (6, 3, 6)) for i in range(3) for j in range(2)) for u in map(tuple, Z.L.tolist())]
        low = {}
        for g, x in zip(own, Z.n2, strict=True):
            low[g] = min(low.get(g, 2.), x)
        for p, m, a in zip(S.P, S.n, S.s, strict=True):
            i = Z.at[int(a), key(p)]
            cl, f, x = Z.pays(k, i)
            c["pass" if good(f, x) else "class floor at 0" if f < 1e-6 else "other glue" if 1 - low[own[i]] / 2 < f - 1e-6 else "same glue, more than one force"] += abs(int(m)) / 2
        print(n, d["finger"][1], "| best parent", q[k]["currents"], q[k]["floors"], dict(c), flush=True)


def best(threepkl, *rows):
    """Readings with three net families of the given strings: first-order terms H Q u and L Q d, what their fields pay (test B), light masses with every neutral field on (upper bound), and D = 0, F = 0 at cubic order."""
    from core_families_states import chirals, nice, sm_labels
    from core_level2_orders import load
    from core_level2_scan import components, components_L, light, tables
    from core_level2_signs import Signed
    from sixth_susy_engine import cubics
    assert chirals
    for r in pickle.load(open(threepkl, "rb")):
        if str(r["n"]) not in rows:
            continue
        S, ch, M = load(ROWS[r["n"]])
        Z = Signed(S, M, cubics(ch))
        T, tb = M.P.sum(0), Costs(S)
        pay = [tb(int(a), p) for a, p in zip(M.a, M.P, strict=True)]
        t = tables(ch, Z.cu)
        print("==", r["n"], r["group"], "fields", len(ch), "cubic terms", len(Z.cu), "| E_root W = 0:", Z.check(), "| anomalous U(1):", bool(np.abs(T).max() > 1e-6), flush=True)
        done = Counter()
        for k in r["kinds"]:
            lv = k["levels"][:2]
            if not k["exact"] or lv not in ((1, 1), (2, 2)) or not all(k["locks"]):
                continue
            A, B, W = k["read"]
            lab = sm_labels(M.P, A, B, W)
            g = 1 if k["irreps"].get((0, 1, 1, 1), 0) > k["irreps"].get((1, 0, 1, -1), 0) else -1
            c = components(lab, g)
            H = c["H"]
            down = [i for i, z in enumerate(lab) if z == tuple(int(a) for a in components_L(g))]
            up = [(a, b, x) for a in c["Q"] for b in c["u"] for x, _ in t.get((a, b), []) if x in H]
            dn = [(a, b, x) for a in c["Q"] for b in c["d"] for x, _ in t.get((a, b), []) if x in down]
            q, u, w = light(ch, Z.cu, lab, g, coef=Z.sign)
            row = {"levels": lv, "fields": nice(k["irreps"]) if g > 0 else nice({(b, a, z, -y): m for (a, b, z, y), m in k["irreps"].items()}), "H Q u": len(up), "L Q d": len(dn), "pay of H, Q, u": Counter(tuple(pay[i][2] for i in (x, a, b)) for a, b, x in up), "pairs heavy at most": q, "up, down": (u, w)}
            tag = str(row)
            done[tag] += 1
            if done[tag] > 1:
                continue
            zero = [i for i, z in enumerate(lab) if z == (0, 0, 0, 0)]
            z, V = Z.solve(zero, Z.singlets(A, B, zero), [zero], tries=6, T=T)
            row["D, F violation"] = f"{V:.1e}"
            if V < 1e-12:
                q, u, w = light(ch, Z.cu, lab, g, coef=Z.sign, v=z)
                row |= {"there: pairs (fields, mirrors, heavy)": q, "there: up, down": (u, w), "broken, forces left": Z.broken(z)}
            print("  ", row, flush=True)


def heavy(threepkl):
    """The weaker form: do the three fields of a first-order up mass H Q u obey the rule?  Every string with three net families, readings at levels (1, 1) and joined (2, 2); parents 0-3 (test A) and test B."""
    from core_families_states import sm_labels
    from core_level2_orders import load
    from core_level2_scan import components, tables
    from sixth_susy_engine import cubics
    ok = lambda x: x[1] == x[2] != "0"   # noqa: E731
    for r in pickle.load(open(threepkl, "rb")):
        K = [k for k in r["kinds"] if k["exact"] and k["levels"][:2] in ((1, 1), (2, 2)) and all(k["locks"])]
        if not K:
            continue
        S, ch, M = load(ROWS[r["n"]])
        Z, tb, t = Frames(S), Costs(S), tables(ch, cubics(ch))
        at = [Z.at[int(a), key(p)] for a, p in zip(M.a, M.P, strict=True)]
        pay = [[tuple((c, fr(f), fr(max(q, 0)))) for c, f, q in (Z.pays(j, i) for j in range(4))] + [tb(int(a), p)] for i, a, p in zip(at, M.a, M.P, strict=True)]
        out = Counter()
        for k in K:
            lab = sm_labels(M.P, *k["read"])
            g = 1 if k["irreps"].get((0, 1, 1, 1), 0) > k["irreps"].get((1, 0, 1, -1), 0) else -1
            c = components(lab, g)
            up = [(x, a, b) for a in c["Q"] for b in c["u"] for x, _ in t.get((a, b), []) if x in c["H"]]
            lv = "level 1" if k["levels"][0] == 1 else "level 2, joined"
            out[lv, "readings"] += 1
            if not up:
                continue
            out[lv, "with H Q u"] += 1
            A = [j for j in range(4) if any(all(ok(pay[i][j]) for i in y) for y in up)]
            out[lv, "H, Q, u of one term obey in some parent (A)"] += bool(A)
            out[lv, "in all four parents"] += len(A) == 4
            out[lv, "obey in B"] += any(all(ok(pay[i][4]) for i in y) for y in up)
            if lv != "level 1":
                for y in up:
                    print("     ", r["n"], "H, Q, u: (class, floor, quantum) in the four parents and in B:", [[pay[i][j] for i in y] for j in range(5)])
        print(r["n"], r["group"], {f"{a}: {b}": n for (a, b), n in out.items() if n}, flush=True)


def cubic(wpkl):
    """Every first-order term of every string: do its three fields obey the rule together in some of the four parents?  Control: three chiral fields of the string taken at random, 20000 draws, fixed seed."""
    from core_families_states import chirals
    from sixth_susy_engine import cubics
    seen, tot, pat, rng = set(), Counter(), Counter(), np.random.default_rng(1)
    for n, d in pickle.load(open(wpkl, "rb")).items():
        if d["finger"][:2] in seen or n is None:
            continue
        seen.add(d["finger"][:2])
        S = string(n)
        ch, Z, tb = chirals(S), Frames(S), Costs(S)
        cu = np.array(cubics(ch), int).reshape(-1, 3)
        x = [[Z.pays(k, Z.at[int(c[0]), key(c[1])]) for k in range(4)] for c in ch]
        ok = np.array([[good(f, q) for _, f, q in y] for y in x])
        b = np.array([(lambda z: z[1] == z[2] != "0")(tb(int(c[0]), c[1])) for c in ch])
        t = ok[cu].all(1)
        r = ok[rng.integers(len(ch), size=(20000, 3))].all(1).any(1).mean()
        tot["terms"] += len(cu)
        tot["some parent"] += int(t.any(1).sum())
        tot["one given parent"] += int(t.sum()) / 4
        tot["B"] += int(b[cu].all(1).sum())
        tot["strings"] += 1
        tot["strings with every term in some parent"] += bool(t.any(1).all())
        tot["control x terms"] += r * len(cu)
        for i, j in zip(*np.nonzero(t), strict=True):
            pat[tuple(sorted((x[a][j][0], fr(x[a][j][2])) for a in cu[i]))] += 1
        print(n, d["finger"][1], "| terms", len(cu), "in some parent", int(t.any(1).sum()), "in B", int(b[cu].all(1).sum()), f"| control {r:.2f}", flush=True)
    print(dict(tot))
    for p, m in pat.most_common(12):
        print("   (class, quantum) of the three fields", p, m)


def lines(wpkl, threepkl):
    """p^2 = 2 forces the order-3 label of every massless field to be isotropic: zero or on ONE of the four lines; the order-2 label likewise.  Checks: every field is a force of one of the 8 parents (class 0, quantum 1);
    the three fields of every first-order term lie on one line.  Then the lines of the fields of the known kinds, for the readings that join both copies (one of each kind) and the string itself."""
    from core_families_states import chirals
    from sixth_susy_engine import cubics
    K = {r["n"]: r for r in pickle.load(open(threepkl, "rb"))}
    tot, first = Counter(), {}
    for n, d in pickle.load(open(wpkl, "rb")).items():
        if n is not None:
            first.setdefault(d["finger"][:2], []).append(n)
    for ns in first.values():
        n = next(x for x in ns if x in K)
        S = string(n)
        ch, Z = chirals(S), Frames(S)
        l3, _ = isotropic(S)
        mod3 = [{tuple((i * np.array(t)) % 3) for i in (1, 2)} for t in l3]
        lab = np.array([Z.L[Z.at[int(c[0]), key(c[1])]] for c in ch])
        on = []
        for t in lab % 3:
            w = [j for j, m in enumerate(mod3) if tuple(t) in m]
            assert len(w) == 1 or not t.any(), "a massless field off the four lines"
            on.append(w[0] if w else -1)
        on = np.array(on)
        for c, j in zip(ch, on, strict=True):
            i = Z.at[int(c[0]), key(c[1])]
            assert any(Z.pays(k, i)[0] == 0 and abs(Z.pays(k, i)[2] - 1) < 1e-6 for k in range(8) if j < 0 or k % 4 == j), "no parent in which it is a force"
        cu = np.array(cubics(ch), int).reshape(-1, 3)
        for t in cu:
            assert len({x for x in on[t] if x >= 0}) <= 1, "a term with two lines"
        tot["strings"] += 1
        tot["fields"] += len(ch)
        tot["terms"] += len(cu)
        tot["fields with order-3 label 0"] += int((on < 0).sum())
        r, out = K[n], Counter()
        P = np.array([c[1] for c in ch])
        from core_families_states import sm_labels
        from core_level2_scan import components
        for k in r["kinds"]:
            if k["exact"]:
                g = 1 if k["irreps"].get((0, 1, 1, 1), 0) > k["irreps"].get((1, 0, 1, -1), 0) else -1
                c = components(sm_labels(P, *k["read"]), g)
                q = {f: "".join(str(x) for x, m in sorted(Counter(on[c[f]].tolist()).items()) for _ in range(m)) for f in ("Q", "Qb", "u", "ub", "d")}
                out[k["levels"][:2], all(k["locks"]), str(q)] += 1
                tot["readings"] += 1
                x = Counter(on[c["Q"]].tolist())
                x.subtract(Counter(on[c["Qb"]].tolist()))
                tot["net Q by line", tuple(sorted(x[j] for j in range(4)))] += 1
        print(n, r["group"], "| fields by line", [int((on == j).sum()) for j in range(4)], "terms by line", [int(sum(j in on[t] for t in cu)) for j in range(4)], flush=True)
        if n in (271, 342, 366, 354, 375, 410):
            for a, m in out.most_common(4) if n not in (271,) else [(a, m) for a, m in out.items() if a[0] == (2, 2) and a[1]]:
                print("     ", a, m)
    print({str(a): b for a, b in tot.items()})


def table(wpkl, runpkl, threepkl):
    """One line for every different string (fingerprint of the net charges), and the counts of the report."""
    B, T = {r["n"]: r for r in pickle.load(open(runpkl, "rb"))}, {r["n"]: r for r in pickle.load(open(threepkl, "rb"))}
    W, G, law = pickle.load(open(wpkl, "rb")), {}, ("-1", "-1/6", "-1/3", "-1/2")
    for n, r in W.items():
        if n is not None:
            G.setdefault(r["finger"][:2], []).append(n)
    c, hist = Counter(), {x: Counter() for x in ("stored parent", "best of four parents", "from E8 x E8 x E6")}
    print("rows with net matter", sum(map(len, G.values())), "of", len(ROWS), "| different strings, at least", len(G))
    for ns in sorted(G.values()):
        t, P = next(T[n] for n in ns if n in T), W[ns[0]]["parents"][:4]
        net, b = P[0]["net"], max(ns, key=lambda n: B[n]["B"])
        three = Counter(k["levels"][:2] for k in t["kinds"] if k["exact"])
        joined = Counter(k["levels"][:2] for k in t["kinds"] if k["exact"] and all(k["locks"]))
        a, e8, lw = max(q["pass"] for q in P), sum(q["currents"].startswith("E8 x E8 x E6") for q in P), sum(q["floors"] == law for q in P)
        for x, y in (("stored parent", max(B[n]["A"] for n in ns)), ("best of four parents", a), ("from E8 x E8 x E6", B[b]["B"])):
            hist[x][min(int(10 * y / net + 1e-9), 10)] += 1
        c["three families"] += bool(three)
        c["A full"] += a == net
        c["A full and three"] += a == net and bool(three)
        c["B full"] += B[b]["B"] == net
        c["B full and three"] += B[b]["B"] == net and bool(three)
        c["three and a parent E8 x E8 x E6"] += bool(three) and e8 > 0
        c["a parent with floors -1, -1/6, -1/3, -1/2"] += lw > 0
        c["three and such a parent"] += lw > 0 and bool(three)
        print(ns[0], f"({len(ns)} rows)", t["group"], f"| net {net:.0f} | A in the four parents", [int(q["pass"]) for q in P], f"| B {B[b]['B']:.0f} (row {b}) | parents E8 x E8 x E6: {e8}, with the floors of the law: {lw} | families", {k[1:5]: v for k, v in t["families"].items()}, "| kinds of readings with three:", dict(three), "with light joiners (all levels > 1):", dict(joined))
    print({k: int(v) for k, v in c.items()})
    for x, h in hist.items():
        print("strings by tenths of the net states that obey,", x, dict(sorted(h.items())))


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
