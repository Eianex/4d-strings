# ruff: noqa: E501, E741
r"""CORE-63: do the 3 and the 2 of step three make the families?  (report core-two-one.md, R11940 to R11959)

  hand           the three right ground states of the class of g^2: signs of g, products of three, symmetry of the pair
  right          the same from the engine: copies of every massless right state by class, class of L*/L and phase
  count DIR OUT  the stored strings of core_direct.json (n = 1, three families, k_Y = 5/3): where Q, u, d, L, e live and how the net 3 is made, first-order up terms by copies.  DIR holds the lists NAME.one.v, .one.zero, .one.s of core_direct.py (reduce and scan): they carry the hypercharges, which the json does not keep
  table OUT      the tables of the report from OUT
  m56            M56: least number of neutral values in each entry of the up table, single values only or any
A copy: two fields of one hand with the same 22 left charges.  This does not depend on how the string is written.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_two_one.py hand | right | count DIR OUT | table OUT | m56
"""
import itertools
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parents[1] / "data"


# ---------------------------------------------------------------- by hand
def hand():
    """States |0>, |1>, |2>: X moves the point, Z gives it a cube root of one, g is x -> -x."""
    w = np.exp(2j * np.pi / 3)
    X, Z, g = np.roll(np.eye(3), 1, 0), np.diag([1, w, w * w]), np.eye(3)[[0, 2, 1]]
    assert np.allclose(g @ X @ g, X.T) and np.allclose(g @ Z @ g, Z.conj())
    print("g on the three states: eigenvalues", np.linalg.eigvalsh(g).round(9).tolist(), "trace", np.trace(g))
    F = [np.eye(3), X, Z, X @ Z, X @ X @ Z]
    k3 = lambda m: np.kron(np.kron(m, m), m)                              # noqa: E731
    A = np.vstack([k3(m) - np.eye(27) for m in F])
    N = np.linalg.svd(A)[2][np.linalg.matrix_rank(A):].conj()              # what three states of one class leave invariant under X and Z
    G = N.conj() @ k3(g) @ N.T
    e, U = np.linalg.eigh((G + G.conj().T) / 2)
    print("products of three states invariant under X, Z:", len(N), "; under g", e.round(9).tolist())
    odd = (U[:, e < 0].T @ N).reshape(-1, 3, 3, 3)
    eps = np.zeros((3, 3, 3))
    for p in itertools.permutations(range(3)):
        eps[p] = np.linalg.det(np.eye(3)[list(p)])
    assert len(odd) == 1 and np.allclose(odd[0] / odd[0][0, 1, 2], eps)
    print("the only odd one is the determinant: three different points, sign of the order")
    S = np.array([[0, 1, -1]]) / 2**.5
    P = np.array([[1, 0, 0], [0, 2**-.5, 2**-.5]])
    for n, t in {"SSS": (S, S, S), "SSP": (S, S, P), "SPP": (S, P, P), "PPP": (P, P, P)}.items():
        print("  ", n, "size", np.linalg.norm(np.einsum("abc,ia,jb,kc->ijk", eps, *t)).round(6))
    for p in (3, 5, 7):
        print(f"   {p} points on a circle, x -> -x: {(p + 1) // 2} even + {(p - 1) // 2} odd")
    r = np.random.default_rng(1)
    h = r.normal(size=3)
    print("only the third (no g): masses for a generic Higgs", np.linalg.svd(eps @ h, compute_uv=False).round(4).tolist())


def right():
    import core_direct as D
    rn, R = D.right()
    t = defaultdict(Counter)
    for a, c, ph, _, _ in R:
        t[a, c][round(float(ph) % 1, 4)] += 1
    for k, v in sorted(t.items()):
        print(f"class g^{k[0]}", "| momentum class", k[1], "| {phase: copies}", dict(sorted(v.items())))
    print("copies ever seen by class:", {a: sorted({n for (b, _), v in t.items() if b == a for n in v.values()}) for a in range(6)})


# ---------------------------------------------------------------- the stored strings
WHAT = {"Q": ("Q+", "~Q-"), "u": ("u", "~u"), "d": ("d", "~d"), "L": ("L+", "Hu-"), "e": ("e", "~e")}


def shape(M, idx, hid, conj=False):
    """Fields of one kind -> list of multiplets [class, copies, hidden dimension, representative field]: copies = equal left charges, hidden dimension = states joined by roots of the unbroken hidden forces."""
    d = defaultdict(list)
    for i in idx:
        d[(int(M.K[i]), *np.round(M.P[i] * 5040).astype(int).tolist())].append(int(i))
    F = [(k[0], v) for k, v in d.items()]
    P = np.array([M.P[v[0]] for _, v in F]).reshape(len(F), M.P.shape[1])
    left, out = set(range(len(F))), []
    while left:
        comp, new = set(), {min(left)}
        while new:
            comp |= new
            left -= new
            nxt = set()
            for i in new:
                for j in left:
                    if F[i][0] == F[j][0] and len(hid) and np.abs(hid - (P[i] - P[j])).sum(1).min() < 1e-5:
                        nxt.add(j)
            new = nxt
        i = min(comp)
        out.append([F[i][0], len(F[i][1]), len(comp), F[i][1][0]])
    return sorted(out)


def reading(L, x_i, al, pos, Y):
    import core_direct as D
    M = D.model(L, x_i, al, *pos, Y)
    sm = np.vstack([M.c, M.w])
    hid = M.g[np.abs(M.g @ sm.T).max(1) < 1e-6]
    r = {n: [shape(M, M.at[k], hid) for k in ks] for n, ks in WHAT.items()}
    n = Counter(tuple(np.round(p * 5040).astype(int).tolist()) for p in M.P)
    by = defaultdict(set)
    for a, p in zip(M.K, M.P, strict=True):
        by[tuple(np.round(p * 5040).astype(int).tolist())].add(int(a))
    r["most copies"] = max(n.values())
    r["charges in two classes"] = sum(len(v) > 1 for v in by.values())
    cop = {i: n[tuple(np.round(M.P[i] * 5040).astype(int).tolist())] for i in range(len(M.P))}
    f = lambda i: ("P" if cop[int(i)] == 2 else "S") + str(int(M.K[i]))   # noqa: E731
    for w, (A, B, H) in {"up": ("Q+", "u", "Hu-"), "down": ("Q-", "d", "L+")}.items():
        a, b, h = M.at[A], M.at[B], M.at[H]
        T = M.cubic(a, b, h)
        r[w] = sorted(Counter(f"{f(a[i])} {f(b[j])} {f(h[k])}" for i, j, k in T).items())
        X = np.zeros((len(a), len(b)))
        rng = np.random.default_rng(0)
        v = rng.normal(size=len(h))
        for i, j, k in T:
            X[i, j] += rng.choice([-1, 1]) * v[k]
        r[w + " rank"] = int(np.linalg.matrix_rank(X)) if X.size else 0
        r[w + " Q"] = sorted({(f(a[i]), next(s[2] for s in r["Q"][0] if s[0] == int(M.K[a[i]]) and same(M, s[3], a[i], hid)) if w == "up" else 0) for i, _, _ in T})
    return r


def same(M, i, j, hid):
    """Same left charges, or joined through hidden roots (tested by the length and by the charges the hidden forces do not move)."""
    d = M.P[i] - M.P[j]
    if np.abs(d).max() < 1e-6:
        return True
    if not len(hid):
        return False
    c = np.linalg.lstsq(hid.T, d, rcond=None)[0]
    return bool(np.abs(hid.T @ c - d).max() < 1e-6)


def count(DIR, path):
    import core_direct as D
    from nosusy_z3_class import algebra
    DIR, src = Path(DIR), json.loads((DATA / "core_direct.json").read_text())
    keep = ("Qb", "xu", "xd", "xe", "L", "Hu", "N", "up", "up1", "down", "down1", "lep", "lep1", "frac", "loose")
    out = []
    for tag, e in src.items():
        R = (e.get("one") or {}).get("readings", [])
        if not R:
            continue
        L, st = D.Lattice(tag), DIR / (tag.replace(" ", "_") + ".one")
        lab = {t: {l: k for k, (l, _) in enumerate(x)} for t, x in L.lab.items()}
        sol = defaultdict(list)
        for l in open(f"{st}.s"):
            f = [x.split() for x in l.split("|")]
            sol[tuple(map(int, f[0]))].append(f)
        small = {str(V): tuple(map(int, l.split())) for V, l in zip(json.load(open(f"{st}.zero"))["V"], open(f"{st}.v"), strict=True)}
        basis = [D.frame(t)[1] for t in L.T]
        for V in dict.fromkeys(str(r["V"]) for r in R):
            rows = [r for r in R if str(r["V"]) == V]
            i = [lab[t][tuple(z)] for t, z in zip(L.T, json.loads(V), strict=True)]
            x = np.concatenate([D.flat(t, L.C[j].lift(L.lab[t][k][0]))[0] for j, (t, k) in enumerate(zip(L.T, i, strict=True))])
            al = algebra(D.gauge(L, x))
            for f in sorted(sol[small[V]], key=lambda f: int(f[4][1]) // 10):
                nums = dict(zip(keep, map(int, f[5] + f[6] + f[7]), strict=True))
                r = next((r for r in rows if all(r[k] == nums[k] for k in r if k in nums)), None)
                if r is None or r.get("done"):
                    continue
                r["done"] = True
                y, k, Y, pos = np.array(f[9], float), 0, [], []
                for s in basis:
                    Y.append(y[k:k + len(s)] @ s)
                    k += len(s)
                Y = np.concatenate(Y)
                assert abs(2 * float(Y @ Y) - 5 / 3) < 1e-3
                for q in (f[1], f[2]):
                    j, u = int(q[0]), int(q[1])
                    k0 = sum(b.shape[1] for b in basis[:j])
                    rt = D.frame(L.T[j])[0]
                    xs = x[k0:k0 + rt.shape[1]]
                    z = algebra(rt[np.abs(rt @ xs - np.round(rt @ xs)) < 1e-6])[u][1]
                    z = np.pad(z, ((0, 0), (k0, len(x) - k0 - z.shape[1])))
                    pos.append(next(i for i, (_, s) in enumerate(al) if len(s) == len(z) and np.abs(z @ np.linalg.pinv(s) @ s - z).max() < 1e-6))
                out.append({"lattice": tag, "V": json.loads(V)} | nums | reading(L, i, al, pos, Y))
            assert all(r.pop("done", False) for r in rows), (tag, V)
        print(tag, len(out), flush=True)
    Path(path).write_text(json.dumps(out, separators=(",", ":"), default=float))


def sh(v):
    """[class, copies, hidden dimension, field] -> P2 = a pair of class g^2, S0 = a single one of the unturned class, S0x3 = three single ones joined by a hidden force."""
    return "+".join(f"{'P' if c == 2 else 'S'}{a}" + (f"x{h}" if h > 1 else "") for a, c, h, _ in v) or "-"


def table(path):
    R = json.loads(Path(path).read_text())
    key = lambda r: (r["lattice"], str(r["V"]))                          # noqa: E731
    n = lambda f: (sum(map(f, R)), len({key(r) for r in R if f(r)}))      # noqa: E731
    print("readings, strings:", n(lambda r: True), "| most copies of equal charges", max(r["most copies"] for r in R), "| equal charges in two classes", sum(r["charges in two classes"] > 0 for r in R))
    size = lambda v: sum(c * h for _, c, h, _ in v)                       # noqa: E731
    odd = lambda v: sum(h for _, c, h, _ in v if c == 1)                  # noqa: E731
    for k in "QudLe":
        a = Counter()
        for r in R:
            p, m = r[k]
            assert size(p) - size(m) == (3 if k != "L" else size(p) - size(m)), k
            a["without mirrors"] += not m
            a["at least one single field or single mirror"] += odd(p) + odd(m) > 0
            a["without mirrors: pair + single"] += not m and sorted((c, h) for _, c, h, _ in p) == [(1, 1), (2, 1)]
            a["without mirrors: pair + single, all in g^2"] += not m and sh(p) == "S2+P2"
            a["without mirrors: hidden doublet + single"] += not m and sorted((c, h) for _, c, h, _ in p) == [(1, 1), (1, 2)]
            a["without mirrors: three different single ones"] += not m and [(c, h) for _, c, h, _ in p] == [(1, 1)] * 3
            a["a hidden multiplet of three or more single ones"] += any(c == 1 and h > 2 for _, c, h, _ in p)
        print(k, dict(a))
    print("Q | mirrors : readings, strings, with one heavy up")
    for x, _ in Counter((sh(r["Q"][0]), sh(r["Q"][1])) for r in R).most_common():
        f = lambda r, x=x: (sh(r["Q"][0]), sh(r["Q"][1])) == x             # noqa: E731
        print("   ", *x, ":", *n(f), n(lambda r, f=f: f(r) and r["up1"] == 1))
    print("classes of the fields (positive - mirrors, readings):")
    for k in "QudLe":
        c = Counter()
        for r in R:
            for s, v in zip((1, -1), r[k], strict=True):
                for a, m, h, _ in v:
                    c[a] += s * m * h
        print("   ", k, {a: round(c[a] / len(R), 2) for a in range(4)}, "mean net number by class")
    print("Q, u and e all S2+P2:", n(lambda r: all(sh(r[k][0]) == "S2+P2" and not r[k][1] for k in "Que")))
    two = lambda r: not r["Q"][1] and sorted((c, h) for _, c, h, _ in r["Q"][0]) == [(1, 1), (2, 1)]       # noqa: E731
    ing2 = lambda r: two(r) and sh(r["Q"][0]) == "S2+P2"                 # noqa: E731
    for name, f in (("Q pair + single", two), ("Q pair + single, all in g^2", ing2)):
        t = {(a, b): n(lambda r, a=a, b=b, f=f: f(r) == a and (r["up1"] == 1) == b) for a in (True, False) for b in (True, False)}
        print(name, "| (it, one heavy up): readings, strings", t)
        print("    share with one heavy up:", *[f"{t[a, True][0] / (t[a, True][0] + t[a, False][0]):.3f}" for a in (True, False)], "| with it given one heavy up", f"{t[True, True][0] / (t[True, True][0] + t[False, True][0]):.3f}", "in all", f"{n(f)[0] / len(R):.3f}")
        from scipy.stats import fisher_exact
        print("    by strings, chance of so uneven a table if independent (Fisher, two sides; the strings are not a random sample):", f"{fisher_exact([[t[a, b][1] for b in (True, False)] for a in (True, False)])[1]:.2f}")
    print("first-order up terms by copies and class, readings with it:", Counter(p for r in R for p, _ in r["up"]).most_common())
    print("the same, down:", Counter(p for r in R for p, _ in r["down"]).most_common())
    heavy = lambda r: {p.split()[0][0] for p, _ in r["up"]}               # noqa: E731
    one = [r for r in R if r["up1"] == 1]
    print("one heavy up:", len(one), "readings; Q of the terms:", Counter("".join(sorted(heavy(r))) for r in one), "; of those with pair + single:", Counter("".join(sorted(heavy(r))) for r in one if two(r)))
    print("   ranks (engine of the lists, here):", Counter((r["up1"], r["up"] and r["up rank"]) for r in one))
    t = Counter()
    for r in R:
        if r["up"]:
            k = {("".join(q[0] for q in p.split())) for p, _ in r["up"]}
            t[" ".join(sorted(k)), r["up rank"]] += 1
    print("copies of Q u H in the first-order terms, rank:", t.most_common())


def m56(top=6):
    """Up table of M56 in blocks of copies, with the Higgs pair of the first-order mass: least number of values, all massless neutral scalars allowed on; a term needs an even number of paired fields."""
    from core_pairs import Copies
    from guarded_build_sets import Fields
    from m33_orders import Terms
    from one_heavy_children_screen import build
    from sixth_lattices_tests import model
    from sixth_susy_parity import parities
    D = json.loads((DATA / "m43_shift.json").read_text())
    p, r = D["parent"], next(r for r in D["daughters"] if r["content"] == 51)
    M0 = model("d4", p | {"y": np.array(p["y"]), "V": tuple(p["V"])})
    M = build(M0.L, tuple(p["V"]), np.array(r["l"]), r["k"], M0.c, M0.w, np.array(r["Y"]))
    c, a = Copies(M.P, M.K), M.at
    for k in ("Q+", "u", "d", "e", "Hu-", "L+", "~Q-", "~u", "~e", "~d"):
        print("  ", k, [c(i) for i in a[k]])
    first = [(a["Q+"][i], a["u"][j], a["Hu-"][l]) for i, j, l in M.cubic(a["Q+"], a["u"], a["Hu-"])]
    print("first-order up:", [tuple(c(i) for i in t) for t in first])
    H = sorted({int(t[2]) for t in first})
    X, S51 = parities(M)[1], json.loads((DATA / "core_forces_51.json").read_text())["sets"]
    N = a["N"]
    print("neutral scalars", len(N), "of them paired", int((c.n[N] == 2).sum()))
    from core_direct import level
    d4 = M.al[next(i for i, (n, _) in enumerate(M.al) if n == "D4")][1]
    i = 25
    print("field 25: products with the simple roots of the hidden SO(8)", np.abs(d4 @ M.P[i]).round(6).max(), "; with those of the other hidden forces", {n: float(np.abs(x @ M.P[i]).max().round(3)) for n, x in M.al if n != "D4" and np.abs(x @ M.c.T).max() < 1e-6 and np.abs(x @ M.w.T).max() < 1e-6})
    for q in S51:
        o = (X @ np.array(q["z"]) % 2).astype(bool)
        E = np.array([n for n in N if not o[n] and np.abs(d4 @ M.P[n]).max() < 1e-6])
        on = level(M.P[E], M.P.sum(0))
        print("   parity", "".join(map(str, q["z"])), "even, SO(8) neutral", len(E), "allowed on with D = 0 by charges", int(on.sum()), "field 25 among them", bool(on[E == i].any())) if q["deg"] == 3 else None
    runs, seen = [("every neutral scalar", N, np.zeros(len(M.P), bool))], set()
    for n, q in enumerate(S51):
        o = (X @ np.array(q["z"]) % 2).astype(bool)
        if not seen:                                                    # the others give the same numbers
            seen.add(o[N].tobytes())
            runs.append((f"set {n}: every even neutral scalar of its parity", N[~o[N]], o))
        if q["deg"] == 4 and q["X"]:
            runs.append((f"set {n}: its values only", np.array(sorted(map(int, q["X"]))), o))
    for tag, on, o in runs:
        print(tag, len(on), "paired", int((c.n[on] == 2).sum()), "| Higgs pair even", [not o[h] for h in H], "Q, u odd", bool(o[a["Q+"]].all() and o[a["u"]].all()))
        n = top if len(on) < 60 else 5
        T, res, drop, low = Terms(Fields(M, o), on, n), defaultdict(list), 0, set()
        for i in a["Q+"]:
            for j in a["u"]:
                for h in H:
                    for m, t in sorted(T.coupled((int(i), int(j), h)).items()):
                        for x in t:
                            k = sum(c.n[z] == 2 for z in x)
                            if (k + sum(c.n[z] == 2 for z in (i, j, h))) % 2:
                                drop += 1
                                continue
                            d = "PS"[int(c.n[i] == 1)] + "PS"[int(c.n[j] == 1)]
                            res[d, m, "single" if not k else "with paired"].append(1)
                            if m == 1:
                                low.add((c(i), c(j), c(h), c(x[0])))
        print("     {block Q u: {(values, kind): terms}} up to", n, {b: {(m, k): len(v) for (d, m, k), v in sorted(res.items()) if d == b} for b in ("SP", "PS", "PP", "SS")}, "| dropped by the even rule", drop, "| one value:", sorted(low), flush=True)


if __name__ == "__main__":
    {"hand": hand, "right": right, "count": count, "table": table, "m56": m56}[sys.argv[1]](*sys.argv[2:])
