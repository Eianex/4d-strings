# ruff: noqa: E501, E741
r"""build-wr: neutrinos and extra fields of N153  (report build-wr.md)

Every state has a label s = 0, 1: the sector of the division by s = (-1)^F exp 2 pi i d.p.  The labels add modulo 2 in every amplitude, at every order (dual symmetry of the division), and all the massless
scalars have s = 0.  So a mass can only join fermions with the same s, whatever scalars are on: the net number under colour x weak x Y has to be read for s = 0 and s = 1 apart.

neutrinos       : first-order partners of the right-handed neutrinos of N153, and the least number of extra neutral scalars for the others
extra           : first-order masses of the extra fields of N153 (upper bound: free coefficients)
index           : net fields of N153 for s = 0 and s = 1, with their hidden charges
lists           : the same split for the strings in hand: the 23 contents of build_lr10, the 9 of build_notachyon, the 18 of build_nosusytop; more with rule.pkl: the 11 of build_n138
every           : all the clean spectra of build_lr10, one by one
price           : tachyons against the net doublets of s = 1 for the three phases
forces          : the meeting of the forces with those fields light; where the hidden forces grow
Run: NOSUSY13=<scratch> PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/build_wr.py <command>
"""
import collections
import json
import sys
from pathlib import Path

import numpy as np
from build_n138 import SCR, B, D, G, Y, algebra, content, zero
from build_nosusytop import NAMES, NoSusy, Terms, net

C = collections.Counter
DATA = Path(__file__).resolve().parents[1] / "data"


def read(name):
    f = DATA / name
    if f.exists():
        return json.load(open(f))
    import subprocess
    return json.loads(subprocess.check_output(["git", "show", f"HEAD:agents/opus-5.5-high/data/{name}"]))


def string(r, tor=0):
    return NoSusy(*[[np.array(x) for x in r[k]] for k in ("V1_18", "V2_18")], tor, [np.array(x) for x in r["d_quarters"]])


def n153():
    return string(next(r for r in read("build_lr10.json") if r["number"][0] == 153))


def split(st, D=D):
    """net colour x weak x Y content for s = 0 and s = 1"""
    return [net(content(st.f, D, st.f.s == s)) for s in (0, 1)]


def show(n):
    return {str(k): v for k, v in n.items()}


def index():
    st = n153()
    f = st.f
    H = [(n, x) for n, x in algebra(st.roots) if n == "A2" and np.abs(x @ B.T).max() < 1e-6]
    H3 = np.vstack([x for _, x in H])
    W, h, rows = np.round(f.X @ D.T).astype(int), np.round(f.X @ H3.T).astype(int), (C(), C())
    for i in range(len(f.nm)):
        if min(W[i][:3]) >= 0 and min(h[i]) >= 0:
            rows[int(f.s[i])][tuple(W[i].tolist()), tuple(h[i].tolist())] += int(f.m[i])
    bar = lambda k: ((k[0][1], k[0][0], k[0][2], -k[0][3]), tuple(x for a in (0, 2, 4) for x in (k[1][a + 1], k[1][a])))      # noqa: E731
    seen = set()
    print("(field; hidden SU(3) x SU(3) x SU(3)): net for s = 0, net for s = 1")
    for k in sorted(set(rows[0]) | set(rows[1])):
        if k in seen or k == bar(k):
            continue
        seen |= {k, bar(k)}
        n = [rows[s][k] - rows[s][bar(k)] for s in (0, 1)]
        if any(n):
            print("  ", NAMES.get(k[0], k[0]), k[1], n)
    print("colour x weak x Y alone: s = 0", show(split(st)[0]), "| s = 1", show(split(st)[1]))
    print("scalars: labels s", dict(C(st.b.s.tolist())))


def lists():
    def line(tag, L):
        c = C()
        for name, st, DD in L:
            a, b = split(st, DD)
            c["label 1 is balanced" if not b else "label 1 is chiral"] += 1
            print("  ", tag, name, "| s = 1:", show(b))
        print(tag, dict(c), flush=True)
    line("lr10", ((r["number"], string(r, r["number"][1]), D) for r in read("build_lr10.json")))
    line("notachyon", ((r["number"], string(r, eval(r["key"])[1]), D) for r in read("build_notachyon.json")))
    line("nosusytop", ((i, string(r, r["phase"]), np.array(r["colour_colour_2T3_6Y"])) for i, r in enumerate(read("build_nosusytop.json"))))
    if (SCR / "rule.pkl").exists():
        from build_n138 import get
        line("n138", ((i, get("28", i), D) for i in (606, 609, 759, 972, 1157, 1172, 1401, 1417, 1601, 1674, 1952)))


def price():
    """the 23 contents of build_lr10 with the three phases: tachyons against net doublets with s = 1"""
    c = C()
    for r in read("build_lr10.json"):
        L = [string(r, t) for t in range(3)]
        row = [(len(st.tachyons), sum(st.f.m[(st.f.s == 1) & (st.f.X @ D[2] > .5)] * np.sign(np.round(6 * st.f.X @ Y).astype(int))[(st.f.s == 1) & (st.f.X @ D[2] > .5)])) for st in L]
        c[tuple((a, int(b)) for a, b in row)] += 1
        print("  ", r["number"], "(tachyons, net s = 1 doublets of hypercharge +) for the phases 0, 1, 2:", [(a, int(b)) for a, b in row])
    print(dict(c))


def every():
    """all the clean spectra of build_lr10 (keep.pkl and lr10.pkl of build_lr10 room, spectra): tachyons, net doublets with s = 1"""
    import pickle

    from build_lr10 import make
    from build_n138 import CLEAN
    c = C()
    for k, r in pickle.load(open(SCR / "lr10.pkl", "rb")).items():
        if r[1] == CLEAN:
            st = make(*k)
            c["tachyons", r[0], "net s = 1 doublets", split(st)[1].get((0, 0, 1, -1), 0) - split(st)[1].get((0, 0, 1, 1), 0)] += 1
    for k, v in sorted(c.items()):
        print("  ", v, *k)


def forces():
    """one loop with the 2 + 2 hidden-coloured families of N153 left light, M_R the only free scale; and where the hidden forces grow"""
    from build_nosusy13 import A0, BSM
    k = 12 * 2 / 3 * np.array([2 / 36 + 16 / 36 + 4 / 36, .5, 0])           # 4 families x 3 hidden colours
    lo, up = BSM + k, np.array([0, -22 / 3, -11]) - 11 / 3 * np.array([2, 0, 0]) + np.array([20 / 3, 4, 4]) + 2 * np.array([1 / 6, 1 / 6, 0]) + np.array([1 / 3, 0, 0]) + k
    M = np.array([[lo[0] - 5 / 3 * lo[1], up[0] - 5 / 3 * up[1]], [lo[1] - lo[2], up[1] - up[2]]])
    x, z = np.linalg.solve(M, [A0[0] - 5 / 3 * A0[1], A0[1] - A0[2]])
    print("extra b", k.round(2).tolist(), f": M_R {91.2 * np.exp(2 * np.pi * x):.1e}, the three meet at {91.2 * np.exp(2 * np.pi * (x + z)):.1e} GeV, 1/a {(A0 - lo * x - up * z)[1]:.1f}")
    for tag, a, b in (("first SU(3), its three chiral families", 47., 11 - 2 / 3 * 6), ("the three SU(3) joined in one, 2 + 2 families", 141., 11 - 2 / 3 * 8), ("one SU(3) without matter", 47., 11.)):
        print(f"   {tag}: b {b:.1f}, grows at {2.7e17 * np.exp(-2 * np.pi * a / b):.1e} GeV")


def setup():
    st = n153()
    f, b, T = st.f, st.b, Terms(st)
    R = next(r for r in st.roots if r @ Y > 1e-6)                             # the root of the right-handed weak force
    W = np.vstack([G, R])
    see = lambda o: zero(o.X, G) & (np.abs(o.X @ R) > 1e-6)                   # noqa: E731
    return st, f, b, T, np.flatnonzero(see(f)), np.flatnonzero(see(b)), np.flatnonzero(zero(f.X, W)), np.flatnonzero(zero(b.X, W))


def turn(o, i, fermion):
    """charges under a turn of each of the three right-moving planes, units 1/6 (for fermions the superpartner's minus 1/2)"""
    if o.nm[i] == "G":
        return np.array([3, 3, 3])
    q = 6 * np.eye(3, dtype=int)[o.ph[i][1]] if o.nm[i] == "U" else np.array([2, 2, 2])
    assert o.nm[i] in "Ut"
    return q - 3 * fermion


def neutrinos():
    st, f, b, T, nu, br, S, N = setup()
    for i in nu:
        P = [(int(j), f.nm[j], [("breaker" if c in br else "neutral scalar " + b.nm[c]) for c in T.mass(i, j)]) for j in [*S, *nu] if T.mass(i, j)]
        print("right-handed neutrino", int(i), f.nm[i], "label", int(f.s[i]), "2 T3R", round(float(f.X[i] @ next(r for r in st.roots if r @ Y > 1e-6))), "| first-order partners", P)
    one, two = collections.defaultdict(list), collections.defaultdict(list)
    I = [(z * b.raw[c].ravel(), z * b.sec[c], z * turn(b, c, 0), (int(c), z)) for c in N for z in (1, -1)]
    for a, x in enumerate(I):
        one[tuple(x[0])].append(x[1:3])
        for y in I[a:]:
            if x[3][0] != y[3][0] or x[3] == y[3]:
                two[tuple(x[0] + y[0])].append((x[1] + y[1], x[2] + y[2]))

    def least(F, L):
        v, sec, q = (sum(f.raw[i].ravel() for i in F) + sum(z * b.raw[c].ravel() for c, z in L), sum(f.sec[i] for i in F) + sum(z * b.sec[c] for c, z in L), sum(turn(f, i, 1) for i in F) + sum(z * turn(b, c, 0) for c, z in L))
        ok = lambda s, r: not ((sec + s) % 3).any() and not ((q + r) % 18).any()                        # noqa: E731
        if not v.any() and ok(0, 0):
            return 0
        if any(ok(*x) for x in one.get(tuple(-v), [])):
            return 1
        if any(ok(*x) for x in two.get(tuple(-v), [])):
            return 2
        return 3 if any(ok(x[1] + y[0], x[2] + y[1]) for x in I for y in two.get(tuple(-v - x[0]), [])) else None
    use = [j for j in S if f.nm[j] in "UtG" and f.s[j] == 0]
    for i in nu:
        c = C(least([i, j], [(p, -1)]) for j in use for p in br)
        print("   ", int(i), "x conjugate breaker x neutral fermion x k more neutral scalars (conjugates allowed), least k: number", dict(c))
    first = [j for j in use for i in nu if any(c in br for c in T.mass(i, j))]
    print("own mass of the first-order partners", first, ": least number of neutral scalars", {(int(i), int(j)): least([i, j], []) for i in first for j in first if j >= i})


def extra():
    st, f, b, T, nu, br, S, N = setup()
    H3 = np.vstack([x for n, x in algebra(st.roots) if n == "A2" and np.abs(x @ B.T).max() < 1e-6])
    n, off = len(f.nm), np.r_[0, np.cumsum(f.m)]
    P = [(i, j, T.mass(i, j)) for i in range(n) for j in range(i, n)]
    W, lab = np.round(f.X @ D.T).astype(int), np.repeat(np.arange(n), f.m)
    keep = [c for c in N if zero(b.X[c][None], H3)[0]]
    for tag, on in (("neutral scalars that keep the hidden SU(3)", keep), ("the same and the breaker", [*keep, *br]), ("every neutral scalar and the breaker", [*N, *br])):
        rng, on, M = np.random.default_rng(1), set(map(int, on)), np.zeros((off[-1],) * 2)
        for i, j, cs in P:
            if any(c in on for c in cs):
                z = rng.normal(size=(f.m[i], f.m[j]))
                M[off[i]:off[i + 1], off[j]:off[j + 1]] += z
                if i != j:
                    M[off[j]:off[j + 1], off[i]:off[i + 1]] += z.T
        out = {}
        for k in sorted({tuple(w) for w in W.tolist() if min(w[:3]) >= 0}):
            I = [a for a in range(off[-1]) if tuple(W[lab[a]].tolist()) == k]
            out[str(NAMES.get(k, k))] = f"{len(I) - np.linalg.matrix_rank(M[I], tol=1e-8)} of {len(I)}"
        print(tag, len(on), "| left without first-order mass, at least:", out)


if __name__ == "__main__":
    {k: v for k, v in globals().items() if callable(v)}[sys.argv[1]](*sys.argv[2:])
