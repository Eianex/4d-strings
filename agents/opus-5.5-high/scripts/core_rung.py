# ruff: noqa: E501, E741
r"""CORE-62: is the left state at -1/6 tied to k_Y = 5/3?  (report core-rung.md, R11920 to R11939)

Left lattice L = N minus an A2, one shift V, turn (1, 1, 2)/6 of the right side only.  A left state p in L* + aV has a class (a, b): b/6 = p.V - a V^2/2 mod 1; j = its class in L*/L.  p^2 = 2 - s/3: s steps of 1/6 below zero.

forms          : every weight-one form that pairs with the left side.  Each gives a rule  sum_p w(p) [(p.v)^2 - v^2/12] = w_0 v^2/12  for every direction v (sum over left states with p^2 <= 2, w_0 = coefficient of p = 0)
tables DIR     : tables and hypercharges of the three-family shifts stored in core_direct.json (needs DIR/scan built from sixth_lattices_scan.cpp)
states DIR OUT : for every stored reading: left states below zero with their charges, all rules, the two readable ones; writes OUT (json)
tally OUT      : the table of the report
named          : M43 and M56 as strings of one shift: states below zero, rules
rates DIR      : among the full lists with one step below zero (DIR/NAME.one.v, .s with k_Y up to 6), share of three-family shifts that reach 5/3
bounds         : least left length asked by the charges of the known particles
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts CORE_DATA=<data folder> python core_rung.py <command>
"""
import json
import os
import subprocess
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Q
from pathlib import Path

import numpy as np

DATA = Path(os.environ.get("CORE_DATA", Path(__file__).resolve().parent.parent / "data"))
CLASSES = [(j, a, b) for j in range(3) for a in range(6) for b in range(6)]


# ---------------------------------------------------------------- weight-one forms
def norm(g):
    """p^2 / 2 mod 1 of the class."""
    return (Q(2 * g[0]**2, 3) + Q(g[1] * g[2], 6)) % 1


def pair(g, h):
    return Q(4 * g[0] * h[0], 3) + Q(g[1] * h[2] + g[2] * h[1], 6)


def phase(x):
    return np.exp(2j * np.pi * float(x % 1))


def eisenstein(a, b, top):
    """Weight-one Eisenstein series of level 6: coefficients of q^(n/6), n = 0 .. top; E_(a,b)(-1/t) = t E_(b,-a)(t)."""
    z, c = np.exp(2j * np.pi / 6), np.zeros(top + 1, complex)
    c[0] = .5 - a / 6 if a else .5 * (1 + z**b) / (1 - z**b)
    for r in range(1, top + 1):
        for k in range(1, top // r + 1):
            c[r * k] += (r % 6 == a) * z**(b * k) - (r % 6 == -a % 6) * z**(-b * k)
    return c


def forms(show=False):
    """Basis (reduced rows) of the forms f_g, g a class: coefficients at q^(s/6), s = 0 .. 6, which multiply the left states with p^2 = 2 - s/3."""
    at = [(a, b) for a in range(6) for b in range(6) if (a, b) != (0, 0)]
    pos, rng, res = {v: i for i, v in enumerate(at)}, np.random.default_rng(0), {}
    P = [np.zeros((35, 35)) for _ in range(2)]
    for (a, b), i in pos.items():
        P[0][i, pos[b, -a % 6]] = P[1][i, pos[a, (a + b) % 6]] = 1
    E = np.array([eisenstein(*v, 6) for v in at])
    iso = [i for i, g in enumerate(CLASSES) if norm(g) == 0]
    for sign in (1, -1):                                                # 1: partners of the left side; -1: forms of the left type itself, which obstruct
        S = np.array([[phase(sign * pair(g, h)) for h in CLASSES] for g in CLASSES]) / 108**.5 * -1j * sign
        T = np.diag([phase(-sign * norm(g)) for g in CLASSES])
        gen = [(np.array([[0, -1], [1, 0]]), P[0], S), (np.array([[1, 1], [0, 1]]), P[1], T)]
        G = {(1, 0, 0, 1): (np.eye(35), np.eye(108, dtype=complex))}
        new = list(G)
        while new:
            old, new = new, []
            for k in old:
                for m, p, r in gen:
                    n = tuple(int(x) for x in (np.array(k).reshape(2, 2) @ m % 6).ravel())
                    if n not in G:
                        G[n] = G[k][0] @ p, G[k][1] @ r
                        new.append(n)
        worst = max(np.abs(G[tuple(int(x) for x in (np.array(k).reshape(2, 2) @ m % 6).ravel())][1] - G[k][1] @ r).max() for k in G for m, _, r in gen)
        assert len(G) == 144 and worst < 1e-10
        F = []
        for _ in range(16):
            M = rng.normal(size=(108, 35))
            F.append(sum(r.conj().T @ (M @ p) for p, r in G.values()) @ E)
        res[sign] = np.array(F)
    keys = [(i, s) for i, g in enumerate(CLASSES) for s in range(7) if (Q(s, 6) + norm(g)) % 1 == 0]
    X = np.array([[f[k] for k in keys] for f in res[1]])
    _, sv, v = np.linalg.svd(X)
    d = int((sv > 1e-8 * sv[0]).sum())
    M, r = v[:d].copy(), 0
    for c in range(M.shape[1]):
        k = r + int(np.abs(M[r:, c]).argmax()) if r < d else 0
        if r < d and abs(M[k, c]) > 1e-8:
            M[[r, k]] = M[[k, r]]
            M[r] /= M[r, c]
            for i in range(d):
                if i != r:
                    M[i] -= M[i, c] * M[r]
            r += 1
    assert np.abs(M.imag).max() < 1e-9
    M, K = M.real, {(CLASSES[i], s): n for n, (i, s) in enumerate(keys)}
    if show:
        con = [np.linalg.matrix_rank(res[z][:, iso, 0], tol=1e-7) for z in (1, -1)]
        print("isotropic classes up to sign:", len({min(i, CLASSES.index(tuple(-x % n for x, n in zip(CLASSES[i], (3, 6, 6), strict=True)))) for i in iso}))
        print("partner forms:", d, "; ranks of the constant terms: partners", con[0], ", obstructions", con[1], "; pairing of both", float(np.abs(res[1][:, iso, 0] @ res[-1][:, iso, 0].T).max() / np.abs(res[1]).max() / np.abs(res[-1]).max()))
        mothers = []                                                    # an isotropic subgroup of order 6 gives another left lattice of the same string; its form is the theta series of A2
        for u in ((0, 3, 0), (0, 0, 3)):
            for t in ((0, 2, 0), (0, 0, 2), (1, 2, 4), (1, 4, 2)):
                H = {tuple((x * m + y * n) % z for x, y, z in zip(u, t, (3, 6, 6), strict=True)) for m in range(6) for n in range(6)}
                H = [h for h in H if norm(h) == 0]
                assert len(H) == 6, H
                f = np.zeros(len(keys))
                for g in CLASSES:
                    if all(pair(g, h) % 1 == 0 for h in H):
                        for s in (0, 6) if g in H else (2,):
                            f[K[g, s]] = {0: 1, 6: 6, 2: 3}[s]
                mothers.append(f)
        extra = np.array([weight(*g[1:], s) for (g, s) in K], float)
        rank = lambda *a: int(np.linalg.matrix_rank(np.vstack([M, *a]), tol=1e-7))        # noqa: E731
        print("rank of the forms", rank(), "with the eight other left lattices", rank(*mothers), "with the ninth of the report", rank(extra), "; the eight and the ninth alone", int(np.linalg.matrix_rank(np.vstack([*mothers, extra]), tol=1e-7)))
    return M, K


def weight(a, b, s):
    """The ninth rule: weight of a state with p^2 = 2 - s/3 in class (a, b)."""
    two, three = bool(a % 2 or b % 2), bool(a % 3 or b % 3)
    return {0: {(0, 0): 2, (1, 0): -2, (0, 1): -1, (1, 1): 1}[two, three], 1: 6, 2: 0, 3: 6 if three else -12, 4: 6 if two else -6}.get(s, 0)


def rules(P, I, Y, F):
    """Largest relative residual of all rules (generic directions), and the two readable rules for Y."""
    M, K = F
    n = (P * P).sum(1)
    pr = np.linalg.pinv(P, 1e-9) @ P
    rng, best = np.random.default_rng(1), 9.
    for sg in (1, -1):                                                  # sign of the class j: convention of the list of words
        W = np.array([M[:, K[(int(sg * j % 3), int(a), int(b)), int(s)]] for a, b, s, j in I])
        e = 0.
        for _ in range(3):
            v = rng.normal(size=P.shape[1]) @ pr
            t = (P @ v)**2 - v @ v / 12
            e = max(e, float(np.abs(W.T @ t).max() / (np.abs(W).T @ np.abs(t)).max()))
        best = min(best, e)
    a, b, s = I[:, 0], I[:, 1], I[:, 2]
    w, y, ok = np.array([weight(*z) for z in I[:, :3]]), (P @ Y)**2, n > 1e-9
    f = lambda c: float(y[c & ok].sum())                                # noqa: E731
    low = (a % 2 == 0) & (a > 0) & (s == 2)
    k = (2 * f((a == 0) & (b == 3) & (s == 0)) + f((a % 2 == 0) & (a > 0) & (s == 0)) - f((a == 0) & (b % 3 > 0) & (s == 0)) + 6 * f(low)) / (6 + int(low.sum()))
    m = ok & (s == 0)
    return best, {"rungs": int((ok & (s == 1)).sum()), "total weight": int(w[ok].sum()), "massless w Y^2": round(float((w * y)[m].sum()), 4), "rungs 6 Y^2": round(6 * f(s == 1), 4), "all w Y^2": round(float((w * y)[ok].sum()), 4), "k_Y from the rule of g^2": round(k, 5)}


# ---------------------------------------------------------------- strings
def states(L, V):
    """All left states with p^2 <= 2: vectors and rows (a, b, s, j)."""
    import core_direct as C
    X = [C.comp(t).lift(tuple(l)) for t, l in zip(L.T, V, strict=True)]
    x = np.concatenate([C.flat(t, y)[0] for t, y in zip(L.T, X, strict=True)])
    out, rows = [], []
    for a in range(6):
        memo = {}
        for w, j in L.star:
            P, n = np.zeros((1, 0)), np.zeros(1)
            for i, g in enumerate(w):
                if (i, g) not in memo:
                    y = C.vectors(L.T[i], a * X[i], g, 2.00001)
                    y = C.flat(L.T[i], y) if len(y) else np.zeros((0, C.flat(L.T[i], X[i]).shape[1]))
                    memo[i, g] = y, (y * y).sum(1)
                y, m = memo[i, g]
                k, l = np.nonzero(n[:, None] + m[None] < 2.00001)
                P, n = np.c_[P[k], y[l]], n[k] + m[l]
            b, s = 6 * (P @ x - a * (x @ x) / 2), 6 - 3 * n
            assert max(np.abs(b - np.round(b)).max(initial=0), np.abs(s - np.round(s)).max(initial=0)) < 1e-5
            out.append(P)
            rows.append(np.c_[np.full(len(P), a), np.round(b).astype(int) % 6, np.round(s).astype(int), np.full(len(P), j)])
    return x, np.vstack(out), np.vstack(rows)


def readings(tag, one, DIR):
    """Every hypercharge written by the scan, on its string."""
    import core_direct as C
    from nosusy_z3_class import algebra
    L, st = C.Lattice(tag), DIR / (tag.replace(" ", "_") + one)
    d, sol = json.load(open(f"{st}.zero")), defaultdict(list)
    for l in open(f"{st}.s"):
        f = [y.split() for y in l.split("|")]
        sol[tuple(map(int, f[0]))].append(f)
    basis = [C.frame(t)[1] for t in L.T]
    for V, v in zip(d["V"], d["small"], strict=True):
        assert tuple(v) in sol, (tag, v)
        x, P, I = states(L, V)
        n = (P * P).sum(1)
        al = algebra(P[(I[:, 0] == 0) & (I[:, 1] == 0) & (I[:, 2] == 0) & (I[:, 3] == 0) & (n > 1)])
        for f in sol[tuple(v)]:
            y, k, Y, pos = np.array(f[9], float), 0, [], []
            for s in basis:
                Y.append(y[k:k + len(s)] @ s)
                k += len(s)
            for q in (f[1], f[2]):
                j, u = int(q[0]), int(q[1])
                k0, rt = sum(b.shape[1] for b in basis[:j]), C.frame(L.T[j])[0]
                xs = x[k0:k0 + rt.shape[1]]
                z = algebra(rt[np.abs(rt @ xs - np.round(rt @ xs)) < 1e-6])[u][1]
                z = np.pad(z, ((0, 0), (k0, len(x) - k0 - z.shape[1])))
                pos.append(next(s for _, s in al if len(s) == len(z) and np.abs(z @ np.linalg.pinv(s) @ s - z).max() < 1e-6))
            num = dict(zip(("Qb", "xu", "xd", "xe", "L", "Hu", "N", "up", "up1", "down", "down1", "lep", "lep1", "frac", "loose"), map(int, f[5] + f[6] + f[7]), strict=True))
            yield L, V, v, P, I, pos, np.concatenate(Y), num


def charges(P, I, c, w, Y):
    """{class of the turn: states below zero with (steps, colour?, weak?, |6Y|)}, conjugate classes not repeated."""
    n, out = (P * P).sum(1), {}
    A, B, y = np.abs(np.round(P @ c.T)).any(1), np.abs(np.round(P @ w[:1].T)).any(1), np.abs(np.round(6 * P @ Y, 2)) + 0.
    for a in (1, 2, 3):
        m = (I[:, 0] == a) & (I[:, 2] > 0) & (n > 1e-9)
        if m.any():
            out[str(a)] = [[int(s), bool(p), bool(q), float(z), k] for (s, p, q, z), k in sorted(Counter(zip(I[m, 2].tolist(), A[m].tolist(), B[m].tolist(), y[m].tolist(), strict=True)).items())]
    return out


def tables(DIR):
    import core_direct as C
    for tag, e in json.loads((DATA / "core_direct.json").read_text()).items():
        for w, one in (("zero", ""), ("one", ".one")):
            if not e.get(w) or not e[w].get("readings"):
                continue
            L, st, Vs = C.Lattice(tag), DIR / (tag.replace(" ", "_") + one), []
            for r in e[w]["readings"]:
                Vs += [r["V"]] * (r["V"] not in Vs)
            lab = {t: {tuple(l): k for k, (l, _) in enumerate(x)} for t, x in L.lab.items()}
            W = C.dump(L, [tuple(lab[t][tuple(q)] for t, q in zip(L.T, V, strict=True)) for V in Vs], f"{st}.tab")
            Path(f"{st}.zero").write_text(json.dumps({"lattice": tag, "h": L.h, "V": Vs, "small": W}))
            Path(f"{st}.v").write_text("".join(" ".join(map(str, v)) + "\n" for v in W))
            with open(f"{st}.v") as f, open(f"{st}.s", "w") as g:
                subprocess.run([str(DIR / "scan"), f"{st}.tab", "1.6667" if one else "6", "2000000", "free", str(len(L.T)), "x"], stdin=f, stdout=g, check=True)
            print(st.name, len(W), flush=True)


def run(DIR, path):
    F, out = forms(), []
    for f in sorted(DIR.glob("*.zero")):
        one = ".one" if f.stem.endswith(".one") else ""
        tag, seen = json.loads(f.read_text())["lattice"], set()
        for L, V, v, P, I, (c, w), Y, num in readings(tag, one, DIR):
            k = 2 * float(Y @ Y)
            key = (tuple(v), round(k, 3), *num.values())
            if key in seen:
                continue
            seen.add(key)
            res, r = rules(P, I, Y, F)
            n = (P * P).sum(1)
            low = Counter(tuple(int(z) for z in t[:3]) for t, m in zip(I, n, strict=True) if t[2] > 0 and m > 1e-9)
            out.append({"lattice": tag, "h": L.h, "n": len(one) // 4, "V": V, "small": v, "k_Y": round(k, 5), "numbers": num, "below zero (a, b, steps, states)": [[*t, z] for t, z in sorted(low.items())],
                        "charges by class (steps, colour, weak, |6Y|, states)": charges(P, I, c, w, Y), "residual": res, "rules": r, "Y": [round(float(z), 7) for z in Y]})
        print(f.stem, len(seen), "largest residual", max(r["residual"] for r in out if r["lattice"] == tag), flush=True)
    Path(path).write_text(json.dumps(out, separators=(",", ":")))


def tally(path):
    A = json.loads(Path(path).read_text())
    print("readings", len(A), "largest relative residual of the nine rules", max(r["residual"] for r in A))
    ch, by = "charges by class (steps, colour, weak, |6Y|, states)", defaultdict(list)
    print("total weight - 12 x states at -1/6 in all classes:", dict(Counter((r["n"], r["rules"]["total weight"] - 12 * r["rules"]["rungs"]) for r in A)))
    print("all w Y^2 - rungs k_Y / 2, largest:", max(abs(r["rules"]["all w Y^2"] - r["rules"]["total weight"] * r["k_Y"] / 24) for r in A), "; k_Y from the rule of g^2, largest difference:", max(abs(r["rules"]["k_Y from the rule of g^2"] - r["k_Y"]) for r in A))
    for r in A:
        if r["n"]:
            by[r["lattice"], tuple(r["small"])].append(r)
    deep = lambda r: tuple(max([s for a, _, s, _ in r["below zero (a, b, steps, states)"] if a == m], default=0) for m in (1, 2, 3))   # noqa: E731
    T = {"all": lambda r: True, "one heavy up": lambda r: r["numbers"]["up1"] == 1, "one heavy up, fractions bound": lambda r: r["numbers"]["up1"] == 1 and not r["numbers"]["loose"]}
    for n, f in T.items():
        c = Counter(deep(v[0]) for v in by.values() if any(f(r) for r in v))
        print("one step,", n, sum(c.values()), "shifts; steps below zero in the classes V, 2V, 3V (3V with right momentum included):", dict(c))
    for m in ("1", "2"):
        c, pat = Counter(), Counter()
        R = [r for r in A if r["n"] and m in r[ch]]
        for r in R:
            for s, a, b, y, k in r[ch][m]:
                c[s, a, b, y] += k
            pat["colour or weak" if any(a or b for _, a, b, _, _ in r[ch][m]) else "only Y = 0" if all(y == 0 for *_, y, _ in r[ch][m]) else "singlets, some with Y"] += 1
        print("class", m, "readings", len(R), dict(pat), "\n   states (steps, colour, weak, |6Y|):", {str(k): v for k, v in c.most_common(9)})
    r = next(r for r in A if r["lattice"] == "A11 D7 E6-E6" and r["small"] == [5, 4, 6, 8])
    print("M58", {k: v for k, v in r.items() if k not in ("Y", "V")})
    r = next(r for r in A if r["lattice"] == "E6^4-E6" and abs(r["k_Y"] - 7 / 3) < 1e-3)
    print("M54", {k: v for k, v in r.items() if k not in ("Y", "V")})


def named():
    from one_heavy_shifts import UNIT, Child, near
    from sixth_lattices_tests import model
    d, F = json.loads((DATA / "m43_shift.json").read_text()), forms()
    p = d["parent"]
    M = model(p["tag"], p | {"y": np.array(p["y"]), "V": tuple(p["V"])})
    r = next(r for r in d["daughters"] if r["content"] == 51)
    for name, S, Y in (("M43", Child(M.L, tuple(p["V"])), M.Y), ("M56", Child(M.L, tuple(p["V"]), np.array(r["l"]) / 3, 3, r["k"]), np.array(r["Y"]))):
        L, out, rows = S.L, [], []
        for a in range(6):
            for w, j in L.star:
                for m in range(S.n):
                    s, P, n = a * S.v + m * S.d, np.zeros((1, 0)), np.zeros(1)
                    for c, (t, g) in enumerate(zip(L.types, w, strict=True)):
                        x, q = near(t, g, tuple(np.round(UNIT * s[L.off[c]:L.off[c + 1]]).astype(int).tolist()))
                        i, k = np.nonzero(n[:, None] + q[None] < 2 + 1e-6)
                        P, n = np.hstack([P[i], x[k]]), n[i] + q[k]
                    if S.n > 1:                                         # the shift of order 3 only changes the left lattice
                        q = P @ S.d - a * (S.v @ S.d)
                        ok = np.abs(q - np.round(q)) < 1e-5
                        P, n = P[ok], n[ok]
                    b, z = 6 * (P @ S.v - a * (S.v @ S.v) / 2), 6 - 3 * n
                    assert max(np.abs(b - np.round(b)).max(initial=0), np.abs(z - np.round(z)).max(initial=0)) < 1e-5
                    out.append(P)
                    rows.append(np.c_[np.full(len(P), a), np.round(b).astype(int) % 6, np.round(z).astype(int), np.full(len(P), j)])
        P, I = np.vstack(out), np.vstack(rows)
        res, z = rules(P, I, Y, F)
        n = (P * P).sum(1)
        print(name, "k_Y", round(2 * float(Y @ Y), 5), "Coxeter number of the left lattice", int(((I[:, 0] == 0) & (I[:, 2] == 2)).sum()) // 2 + 3, "forces", 22 + int(((I[:, 0] == 0) & (I[:, 1] == 0) & (I[:, 2] == 0) & (n > 1)).sum()), "residual", res, z)
        print("   charges by class (steps, colour, weak, |6Y|, states):", charges(P, I, M.c, M.w, Y))


def rates(DIR):
    for f in sorted(DIR.glob("*.one.s")):
        best, n = defaultdict(lambda: 9.), sum(1 for _ in open(str(f)[:-1] + "v"))
        for l in open(f):
            x = l.split("|")
            best[x[0].strip()] = min(best[x[0].strip()], float(x[4].split()[0]))
        k = np.array(list(best.values()))
        print(f.stem, "shifts", n, "with three families and k_Y <= 6:", len(k), "; smallest k_Y 5/3:", int((k < 1.67).sum()), "; below 7/3:", int((k < 2.333).sum()))


def bounds():
    print("least left length p^2 asked by colour, weak force and hypercharge: 2/3 + 1/2 + 2 Y^2 / k_Y; the rest up to 2 is hidden")
    P = {"Q": (Q(7, 6), Q(1, 6)), "u": (Q(2, 3), Q(2, 3)), "d": (Q(2, 3), Q(1, 3)), "L, H": (Q(1, 2), Q(1, 2)), "e": (Q(0), Q(1)), "(3,2) of Y = 5/6": (Q(7, 6), Q(5, 6)), "charge 1/2": (Q(0), Q(1, 2))}
    for k in (Q(5, 3), Q(7, 3), Q(17, 3)):
        print("  k_Y =", k, {n: str(a + 2 * y * y / k) for n, (a, y) in P.items()})


if __name__ == "__main__":
    a = sys.argv[2:]
    {"forms": lambda: forms(True), "tables": lambda: tables(Path(a[0])), "states": lambda: run(Path(a[0]), a[1]), "tally": lambda: tally(a[0]), "named": named, "rates": lambda: rates(Path(a[0])), "bounds": bounds}[sys.argv[1]]()
