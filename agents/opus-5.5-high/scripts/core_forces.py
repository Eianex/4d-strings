# ruff: noqa: E501, E741
r"""CORE-52: only our forces, in the strings of version B  (report core-forces.md, R11720 to R11739)

table OUT     : M30, M33, M36, M37, M38, M43, M44, M46, M47, M54: commuting charges on ordinary matter left by the massless neutral scalars, in four readings:
                  C  every neutral scalar on, charges only (the reading of core_m53.left_over);      D  the same with D = 0 for the WHOLE group (every root) at a generic point;
                  CP, DP  the same with the fields even under the stored matter parity only
daughters OUT : the same for the strings of one heavy up of m43_shift.json
classes       : which powers of the turn carry the scalars that switch the extra forces off
point         : the stored 15-value set of M43 (few_values.json): D = 0 for every generator, cubic F, forces left
partner       : law A, every stored reading that obeys Zero: forces left if each neutral massless fermion also had its scalar partner
length        : least left length squared of a state that feels B - L and nothing of ours, in M53
support       : daughters of M43, stored parity: the fields that D = 0 allows to be on, and what they leave
window        : necessary condition of the forces in M43 and three daughters, every extra mass free
lean OUT      : sets with few values in daughters 51, 110, 164, with the stored parity
oddd OUT      : daughter 51 with the parities that make its three extra d pairs odd: forces left, D = 0, sets with few values
look FILE     : least orders, proton terms and forces of the sets of `oddd`
Coefficients of the raising operators: every field has p^2 = 2, so all its representations are minuscule and all simple roots can have +1; the other roots are commutators.
Run: PYTHONPATH=../../../src:. CORE_DATA=<folder with the stored data> python core_forces.py <command> [file]
"""
import json
import os
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

DATA = Path(os.environ.get("CORE_DATA", Path(__file__).resolve().parent.parent / "data"))
key = lambda x: tuple(np.round(np.asarray(x) * 720).astype(int).tolist())   # noqa: E731
load = lambda f: json.loads((DATA / f).read_text())   # noqa: E731


def strings():
    """(name, model, list of parities z)"""
    from sixth_lattices_tests import model
    from sixth_susy_yukawa import Model
    s = load("sixth_susy.json")["strings"][0]
    yield "M30", Model("e6", tuple(s["V"]), s["c"], s["w"], s["Y"]), [s["z"]]
    get = lambda tag, r: model(tag, r | {"y": np.array(r["y"]), "V": tuple(r["V"])})   # noqa: E731
    r = load("sixth_lattices.json")["finalists"][0]
    yield "M33", get("d4", r), [r["z"]]
    F = {tuple(r["V"]): r for r in load("forces_filter.json")["pass both"] if r["list"] == "d4"}
    for n, V in (("M36", (17, 0, 9, 54, 26, 1)), ("M37", (17, 0, 33, 25, 24, 3)), ("M38", (18, 0, 37, 63, 110, 3))):
        yield n, get("d4", F[V]), [m["z"] for m in F[V]["models"]]
    G = {tuple(r["V"]): r for r in load("guarded_build_lists.json")["rows"]}
    Z = defaultdict(list)
    for b in load("guarded_build_results.json")["best sets, with proton"]:
        if b["z"] not in Z[tuple(b["V"])]:
            Z[tuple(b["V"])].append(b["z"])
    for n, V in (("M43", (18, 0, 52, 34, 51, 2)), ("M44", (17, 0, 43, 23, 72, 3))):
        yield n, get("d4", G[V]), Z[V]
    L = load("one_heavy_lists.json")["one alone, near misses"]
    for n, V in (("M46", [7, 2, 88, 125, 105, 5]), ("M47", [7, 4, 196, 38, 97, 6])):
        R = [r for r in L if r["V"] == V]
        yield n, get("a4", R[0]), [r["z"] for r in R if r["y"] == R[0]["y"]]
    r = load("core_depths.json")["best"]["row"]
    yield "M54", Model("e6", tuple(r["V"]), *factors("e6", r)), []


def factors(tag, r):
    """(index of colour, of weak, Y) of a row of the lattice scans, for Model"""
    from sixth_lattices_tests import model
    M = model(tag, r | {"y": np.array(r["y"]), "V": tuple(r["V"])})
    return M.ic, M.iw, M.Y


def null(A, tol=1e-7):
    _, s, v = np.linalg.svd(np.atleast_2d(A))
    return v[int((s > tol).sum()):]


class Group:
    """All generators on all massless fields; D = 0 on the fields `on`."""

    def __init__(self, M):
        from nosusy_z3_class import algebra
        self.M, P = M, M.P
        s = np.linalg.svd(np.vstack([P, M.g]), full_matrices=False)
        self.U = s[2][s[1] > 1e-6]                                       # Cartan directions
        self.roots = M.g
        X = np.c_[P, M.k, M.h]
        self.at = {key(x): i for i, x in enumerate(X)}
        assert len(self.at) == len(X) and np.abs((P * P).sum(1) - 2).max() < 1e-6 and np.abs(P @ M.g.T).max() < 1 + 1e-6
        self.simple = [a for _, x in algebra(M.g) for a in x]
        E = {key(a): self.step(a) for a in self.simple}
        have, todo = {key(a) for a in M.g}, list(E)
        while todo:
            x = todo.pop()
            for a in self.simple:
                y = tuple(p + q for p, q in zip(x, key(a), strict=True))
                if y in have and y not in E:
                    A = E[key(a)]
                    E[y] = A @ E[x] - E[x] @ A
                    todo.append(y)
        self.E = E
        assert 2 * len(E) == len(M.g), (len(E), len(M.g))
        self.dim = len(self.U) + 2 * len(E)
        self.anom = P.sum(0)

    def step(self, a):
        M, n = self.M, len(self.M.P)
        m = np.zeros((n, n))
        for i in range(n):
            j = self.at.get(key(np.r_[M.P[i] + a, M.k[i], M.h[i]]))
            if j is not None:
                m[j, i] = 1
        return m

    def solve(self, on, tries=6, seed=0):
        """generic point with D = 0 for every generator (sum |z|^2 p = -A/12 in units of X), or None; returns (violation, z)"""
        P, r = self.M.P[on], len(on)
        T = np.array([q for m in self.E.values() if (q := m[np.ix_(on, on)]).any()]).reshape(-1, r, r)
        H, want = self.U @ P.T, -self.U @ self.anom / 12

        def res(x):
            z = x[:r] + 1j * x[r:]
            d = (T @ z) @ z.conj()
            return np.r_[H @ np.abs(z)**2 - want, d.real, d.imag]

        def jac(x):
            z = x[:r] + 1j * x[r:]
            a, b = np.einsum("tij,i->tj", T, z.conj()), T @ z            # d = zbar T z:  a.dz + b.dzbar
            A, B = a + b, 1j * (a - b)
            return np.r_[np.c_[2 * H * z.real, 2 * H * z.imag], np.c_[A.real, B.real], np.c_[A.imag, B.imag]]
        g, best = np.random.default_rng(seed), None
        for _ in range(tries):
            q = least_squares(res, jac=jac, x0=g.normal(size=2 * r), xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=500)
            z = q.x[:r] + 1j * q.x[r:]
            v = 2 * q.cost / max((np.abs(z)**2).sum(), 1e-9)**2
            if best is None or v < best[0]:
                best = v, z
            if v < 1e-24 and (np.abs(z)**2).sum() > .1:
                break
        full = np.zeros(len(self.M.P), complex)
        full[on] = best[1]
        return best[0], full

    def left(self, z):
        """dimension of the group left by z, and how much of what is left besides ours acts on the known matter"""
        cols, gen = [], []
        for u in self.U:
            gen.append(np.diag(self.M.P @ u))
        for m in self.E.values():
            gen += [m, m.T]
        cols = np.array([m @ z for m in gen]).T
        K = null(cols, 1e-6)    # complex combinations: the group left at a D = 0 point is the compact form of this one
        return len(K), K.conj() if len(K) else K, gen


def b_minus_l(M, K):
    """charges of the net copies of Q, u, d, L, e under the rows of K; is B - L (up to Y) among them?"""
    rows, val, acts = [], [], ""
    for n, bl in (("Q+", 1 / 3), ("u", -1 / 3), ("d", -1 / 3), ("L+", -1), ("e", 1)):
        a, b = M.at[n], M.at["Hu+" if n == "L+" else "~Q-" if n == "Q+" else "~" + n]
        if n == "L+":                                                     # L and H_d look alike: only as many as the anti-doublets do not cancel
            b = M.at["Hu-"]
        c = Counter(tuple(x) for x in np.round(M.P[a] @ K.T, 4) + 0.)
        c.subtract(Counter(tuple(x) for x in np.round(-M.P[b] @ K.T, 4) + 0.))
        ch = np.array([x for x, m in c.items() if m]).reshape(-1, len(K))
        acts += n[0] * bool(len(ch) and np.abs(ch).max() > 1e-4)
        y = 6 * (M.P[a[0]] @ M.Y)
        rows.append(np.c_[ch, np.full(len(ch), y)])
        val.append(np.full(len(ch), bl))
    A, v = np.concatenate(rows), np.concatenate(val)
    return acts, bool(np.abs(A @ np.linalg.lstsq(A, v, rcond=None)[0] - v).max() < 1e-3)


def charges(M, on):
    """reading C: commuting charges besides Y that every field of `on` leaves whole, hidden non-abelian ones apart"""
    sm = np.vstack([M.c, M.w, M.Y[None]])
    hid = M.g[(np.abs(M.g @ np.vstack([sm, M.P[on]]).T) < 1e-6).all(1)]     # hidden roots that no `on` field feels
    s = np.linalg.svd(np.vstack([M.P, M.g]), full_matrices=False)
    B = s[2][s[1] > 1e-6]
    K = null(np.vstack([M.P[on], sm, hid]) @ B.T, 1e-6) @ B
    if not len(K):
        return K
    k = known_matter(M)                                                  # only the part that the known matter feels, apart from ours
    q = M.P[k] - M.P[k] @ np.linalg.pinv(sm) @ sm
    _, s, v = np.linalg.svd(q @ K.T)
    return v[:int((s > 1e-6).sum())] @ K


def acting(M, G, L, gen):
    """independent generators that move the known matter: ours, and ours together with those left"""
    known, sm = known_matter(M), np.vstack([M.c, M.w, M.Y[None]])
    smg = [sum(c * x for c, x in zip(G.U @ q, gen, strict=False)) for q in sm]
    smg += [m for x, e in G.E.items() if np.abs((a := np.array(x) / 720) @ M.Y) < 1e-6 and in_sm(M, a) for m in (e, e.T)]
    act = np.array([sum(c * m for c, m in zip(k, gen, strict=True) if abs(c) > 1e-9)[:, known].ravel() for k in L])
    base = np.array([m[:, known].ravel() for m in smg])
    return int(np.linalg.matrix_rank(base, tol=1e-6)), int(np.linalg.matrix_rank(np.vstack([act, base]), tol=1e-6))


def study(name, M, Z, whole=()):
    """Z: parities;  whole: for each of them, None or the index in M.al of a hidden group kept whole (only its singlets are on)"""
    from sixth_susy_parity import parities
    whole = [None, *(whole or [None] * len(Z))]
    G, N, out = Group(M), M.at["N"], []
    sm = np.vstack([M.c, M.w, M.Y[None]])
    N = np.flatnonzero((np.abs(M.P @ sm.T) < 1e-6).all(1))
    assert not any(np.abs(m[:, N]).any() for x, m in G.E.items() if np.abs(sm @ (np.array(x)[:M.P.shape[1]] / 720)).max() > 1e-6 and np.abs(sm[:-1] @ (np.array(x)[:M.P.shape[1]] / 720)).max() > 1.5)
    odd = [np.zeros(len(M.P), bool)]
    if Z:
        X = parities(M)[1]
        odd += [(X @ np.array(z) % 2).astype(bool) for z in Z]
        assert all(int(o[M.at[a]].sum()) - int(o[M.at["~" + a]].sum()) == 3 for o in odd[1:] for a in ("u", "d", "e"))
    for o, tag, w in zip(odd, ["all", *["parity"] * len(Z)], whole, strict=True):
        on = N[~o[N]]
        if w is not None:
            on, tag = on[np.abs(M.P[on] @ M.al[w][1].T).max(1) < 1e-6], f"parity, {M.al[w][0]} whole"
        K = charges(M, on)
        r = {"fields": len(M.P), "neutral on": len(on), "k_Y": round(float(2 * M.Y @ M.Y), 4), "C": len(K), "C acts on, B - L": b_minus_l(M, K) if len(K) else None, "anomalous": bool(np.abs(G.anom).max() > 1e-6)}
        v, z = G.solve(on)
        r["D violation"] = float(v)
        if v < 1e-20:
            n, L, gen = G.left(z)
            r["group left"], r["of"] = n, G.dim
            # what is left besides ours: does it act on the known matter?
            r["ours"], r["left acting on ordinary matter"] = acting(M, G, L, gen)
        out.append({"reading": tag} | r)
        print(name, tag, r, flush=True)
    return out


def known_matter(M):
    """all components, of any colour and weak charge, with the numbers of Q, u, d, L, e"""
    c2, w2 = ((M.P @ np.linalg.pinv(x) @ x)**2 for x in (M.c, M.w))
    lab = np.round(np.c_[c2.sum(1), w2.sum(1), 6 * M.P @ M.Y], 3)
    tri = np.round(M.P @ M.c.T).astype(int) @ [1, 2] % 3     # 1: triplet, 2: antitriplet
    want = [(.667, .5, 1, 1), (.667, 0, -4, 2), (.667, 0, 2, 2), (0, .5, -3, 0), (0, 0, 6, 0)]
    return np.flatnonzero([any(abs(a - x) + abs(b - y) + abs(q - z) < .01 and t == u for x, y, z, u in want) for (a, b, q), t in zip(lab, tri, strict=True)])


def in_sm(M, a):
    q = np.linalg.pinv(np.vstack([M.c, M.w])) @ np.vstack([M.c, M.w])
    return np.abs(a @ q - a).max() < 1e-6


def table(path):
    json.dump({n: study(n, M, Z) for n, M, Z in strings()}, open(path, "w"), indent=0)


def daughters(path):
    """the 21 stored daughters of M43 (m43_shift.json) and C1, daughter of M46: D = 0 for the whole group, asked since integration 58"""
    from one_heavy_children_screen import build
    from sixth_lattices_tests import model
    out = {}
    for name, tag, p, rows in (("M43", "d4", load("m43_shift.json")["parent"], load("m43_shift.json")["daughters"]), ("M46", "a4", load("m46_children.json")["parents"][0], [load("m46_children.json")["C1"]])):
        M = model(tag, p | {"y": np.array(p["y"]), "V": tuple(p["V"])})
        for r in rows:
            Z, W = [(r.get("model") or r["models"][0])["z"]], [None]
            for g in r.get("hidden groups") or []:
                if g.get("best") and not g["best"]["never massive"] and not g["best"]["hidden never massive"]:
                    Z.append(g["best"]["z"])
                    W.append(int(g["factor"].split(":")[1]))
            n = f"{name} daughter {r.get('content', 'C1')}"
            out[n] = study(n, build(M.L, tuple(p["V"]), np.array(r["l"]), r["k"], M.c, M.w, np.array(r["Y"])), Z, W)
    json.dump(out, open(path, "w"), indent=0)


def support():
    """daughters of M43 with their stored parity: only the fields that can be on together with D = 0 for the Cartan part (linear programme, exact for the set of fields), and the charges they leave"""
    from one_heavy_children_screen import build
    from scipy.optimize import linprog
    from sixth_lattices_tests import model
    from sixth_susy_parity import parities
    D = load("m43_shift.json")
    p = D["parent"]
    M0 = model("d4", p | {"y": np.array(p["y"]), "V": tuple(p["V"])})
    for r in D["daughters"]:
        M = build(M0.L, tuple(p["V"]), np.array(r["l"]), r["k"], M0.c, M0.w, np.array(r["Y"]))
        G, N = Group(M), M.at["N"]
        on = N[~(parities(M)[1] @ np.array(r["model"]["z"] if r.get("model") else r["models"][0]["z"]) % 2).astype(bool)[N]]
        A, b, n = G.U @ M.P[on].T, -G.U @ G.anom / 12, len(on)
        # t = scale of the anomalous term, u <= x, u <= 1: the largest sum of u counts the fields that can be on
        z = linprog(np.r_[np.zeros(n + 1), -np.ones(n)], A_eq=np.c_[A, -b, np.zeros((len(A), n))], b_eq=np.zeros(len(A)), A_ub=np.c_[-np.eye(n), np.zeros(n), np.eye(n)], b_ub=np.zeros(n), bounds=[(0, None)] * n + [(1, None)] + [(0, 1)] * n)
        if z.status:
            print(r["content"], "no D = 0 for the Cartan part", z.status, flush=True)
            continue
        s = on[z.x[n + 1:] > .5]
        K = charges(M, s)
        print(r["content"], "even neutral fields", n, "; can be on with D = 0:", len(s), "; extra charges left on ordinary matter", len(K), "(acts on, B - L)", b_minus_l(M, K) if len(K) else None, flush=True)
        if r["content"] in (72, 122, 128, 164, 172, 203, 205):
            for seed in range(1, 7):
                v, x = G.solve(on, seed=seed, tries=3)
                g = G.left(x) if v < 1e-20 else None
                print("     start", seed, "violation of D", f"{v:.1e}", "; group left", g and g[0], "; ours, and all that act on ordinary matter", g and acting(M, G, *g[1:]), flush=True)


def point():
    """the stored set of M43 with one free scale (few_values.json)"""
    from sixth_susy_engine import cubics
    M = next(m for n, m, _ in strings() if n == "M43")
    G = Group(M)
    r = load("few_values.json")["M43 one free scale, after swaps (few_values_swap.py, stopped after 381 tries)"][0]
    on = sorted(map(int, r["X"]))
    x = np.array([r["X"][str(i)] for i in on])
    P = M.P[on]
    x = x + np.linalg.lstsq(G.U @ P.T, -G.U @ G.anom / 12 - G.U @ P.T @ x, rcond=None)[0]    # X is stored with four decimals
    z = np.zeros(len(M.P))
    z[on] = np.sqrt(x)
    print("least X", x.min().round(4), "D of the Cartan part", np.abs(G.U @ (M.P.T @ z**2) + G.U @ G.anom / 12).max(), "D of the roots", max(abs(z @ m @ z) for m in G.E.values()))
    print("forces left", G.left(z)[0], "of", G.dim, "; charges left on ordinary matter", len(charges(M, np.array(on))))
    T, s, N = cubics(M.ch), set(on), set(M.at["N"].tolist())
    print("cubic terms", len(T), "; of neutral fields only", sum(set(t) <= N for t in T), "; of these with two or three fields on", sum(set(t) <= N and sum(i in s for i in t) > 1 for t in T))


def window():
    """M43 and its daughters 164, 110, 51: necessary condition of the forces with every extra pair free between m_S and the string scale (one loop, no thresholds, 0.5 in each 1/alpha)"""
    import forces_filter_rule as R
    from one_heavy_children_screen import build
    from sixth_lattices_tests import model
    from sixth_susy_parity import species
    D = load("m43_shift.json")
    p, bare = D["parent"], R.bare
    M = model("d4", p | {"y": np.array(p["y"]), "V": tuple(p["V"])})
    L = [("M43", M)] + [(str(r["content"]), build(M.L, tuple(p["V"]), np.array(r["l"]), r["k"], M.c, M.w, np.array(r["Y"]))) for r in D["daughters"] if r["content"] in (164, 110, 51)]
    for n, m in L:
        c = {(a, y): min(len(I), len(J)) - ((a, y) == ("(1,2)", 3.)) for a, y, I, J in species(m)}
        P = m.P[(np.abs(m.P @ m.c.T) < .1).all(1) & (np.abs(m.P @ m.Y) < 1e-3)]
        c["(1,2)", 0.] = int((np.round(P @ m.w[0]) == 1).sum()) / 2
        c = {k: v for k, v in c.items() if v}
        V, k = [R.index(*q) for q in c], 2 * m.Y @ m.Y
        out = {}
        for tag, light in (("every superpartner at m_S", 0), ("gauginos and higgsinos at 3 TeV", 3e3)):
            R.bare = lambda x, ms, light=light: bare(x, ms) - (np.log(ms / light) / 2 / np.pi * np.array([2 / 3, 2, 2]) if light else 0)
            z = R.largest(V, list(c.values()), k)
            out[tag] = f"largest m_S {z:.1e}" if z else None, {f"{ms:.0e}": [float(R.X[f].min()), float(R.X[f].max())] if (f := R.feasible(V, list(c.values()), k, ms)[0]).any() else None for ms in (1e9, 1e10, 1e11)}
        R.bare = bare
        print(n, "extra pairs (kind, 6Y): number", {f"{a} {y:g}": v for (a, y), v in c.items()}, "help", round(float(sum(R.helps(np.array(v)) * x for v, x in zip(V, c.values(), strict=True))), 2))
        for t in out.items():
            print("    ", *t)


def lean(path):
    """daughters 164, 110, 51 of M43 with the SO(8) whole: a set of values with D = 0 for the whole group, no charge left on ordinary matter and no cubic F equation of one term alone (few_values_ilp.py)"""
    from few_values_ilp import Few
    from guarded_build_sets import Fields
    from one_heavy_children_screen import build
    from sixth_lattices_tests import model
    from sixth_susy_engine import cubics
    from sixth_susy_parity import parities
    D, out = load("m43_shift.json"), {}
    p = D["parent"]
    M0 = model("d4", p | {"y": np.array(p["y"]), "V": tuple(p["V"])})
    for r in D["daughters"]:
        if r["content"] not in (164, 110, 51):
            continue
        M = build(M0.L, tuple(p["V"]), np.array(r["l"]), r["k"], M0.c, M0.w, np.array(r["Y"]))
        G = Group(M)
        g = next(x for x in r["hidden groups"] if x["factor"].startswith("D4") and x["best"])
        odd = (parities(M)[1] @ np.array(g["best"]["z"]) % 2).astype(bool)
        E = Fields(M, odd)
        assert np.abs(E.X - np.c_[72 * M.P, 72 * M.k, 72 * M.h]).max() < 1e-3
        for deg in (3, 4):
            z = Few(M, E, odd, (int(g["factor"].split(":")[1]),), deg=deg).least(cost={0: 0.}, limit=60, steps=40)          # any set will do: the number of values is not minimised
            if z["X"]:
                on = sorted(z["X"])
                v = np.zeros(len(M.P))
                v[on] = np.sqrt([z["X"][i] for i in on])
                N = set(M.at["N"].tolist())
                z |= {"D": max(np.abs(G.U @ (M.P.T @ v**2) + G.U @ G.anom / 12).max(), *(abs(v @ m @ v) for m in G.E.values())), "forces left": G.left(v)[0], "charges left on ordinary matter": len(charges(M, np.array(on))),
                      "neutral cubic terms with two or three on": sum(set(t) <= N and sum(i in z["X"] for i in t) > 1 for t in cubics(M.ch))}
            out[f"{r['content']}, W to {deg} fields"] = z
            print(r["content"], "W to", deg, "fields", z, flush=True)
            json.dump(out, open(path, "w"), indent=0, default=float)


def oddd(path):
    """daughter 51 of M43: the matter parities under which all three extra d pairs are odd, so that no d pair can couple to Q Q, Q L or u e"""
    from few_values_ilp import Few
    from guarded_build_sets import Fields
    from low_ky_pass import left
    from m43_shift_hidden import hidden_lost
    from m43_shift_screen import rule, tops
    from one_heavy_children_screen import build
    from sixth_lattices_parity import neutral_doublets, neutrinos
    from sixth_lattices_tests import model
    from sixth_susy_parity import Even, pairs, parities
    D = load("m43_shift.json")
    p, r = D["parent"], next(r for r in D["daughters"] if r["content"] == 51)
    M0 = model("d4", p | {"y": np.array(p["y"]), "V": tuple(p["V"])})
    M = build(M0.L, tuple(p["V"]), np.array(r["l"]), r["k"], M0.c, M0.w, np.array(r["Y"]))
    _, X, Z = parities(M)
    G, N, seen, tot, best = Group(M), M.at["N"], {}, Counter(), []
    d4 = next(i for i, (n, _) in enumerate(M.al) if n == "D4")
    known = np.concatenate([M.at[k] for k in ("Q+", "u", "d", "L+", "e", "Hu-")])
    for z in Z:
        o = (X @ z % 2).astype(bool)
        if o[M.at["d"]].all() and o[M.at["~d"]].all():
            seen.setdefault((o[N].tobytes(), o[known].tobytes()), (o, z))
    print("parities with every d odd, different on neutral fields and matter:", len(seen))
    for whole in ([], [f"D4:{d4}"]):
        tot = Counter()
        for o, z in seen.values():
            t = tops(M, o)
            v = Even(M, o, whole)
            if not len(v.p) or not v.solvable():
                tot["no D = 0 by charges"] += 1
                continue
            v = v.prepare()
            on = np.array([i for k in v.i for i in v.kinds[k]])
            lost = float(sum(x[3] for x in pairs(v, o) + neutral_doublets(v, o)))
            q = (len(t) and rule(M, o), left(v)[1], neutrinos(v, o) > 1, lost, hidden_lost(v, o, M.al[d4][1]) if whole else 0)
            tot["heavy up rule, U(1) on matter by charges, Majorana, pairs never massive, SO(8) fields never massive", q] += 1
            if q[0] == "one" and not q[1] and not lost and not q[4]:
                e, x = G.solve(on, tries=4)
                n = G.left(x)[0] if e < 1e-20 else None
                tot["of the good ones: forces left with D = 0 for the whole group", n] += 1
                if n:
                    best.append((n, len(on), whole, o, z.tolist(), {h: a for h, a in t.items()}, on))
        print("SO(8) whole" if whole else "nothing kept whole", *tot.items(), sep="\n    ")
    best.sort(key=lambda b: (not b[2], b[0], -b[1]))
    out, done, tried = [], set(), Counter()
    for _n, _, whole, o, z, t, on in best:
        k = bool(whole), tuple(sorted(on.tolist()))
        if k in done or tried[k[0]] == 24:
            continue
        done.add(k)
        tried[k[0]] += 1
        for deg in (3, 4):
            W = Few(M, Fields(M, o), o, [d4] if whole else [], deg=deg)
            W.directions = lambda x: charges(M, np.array(x))             # only the charges that ordinary matter feels
            s = W.least(cost={0: 0.}, limit=30, steps=40)
            f = None
            if s["X"]:
                v = np.zeros(len(M.P))
                v[list(s["X"])] = np.sqrt(list(s["X"].values()))
                f = G.left(v)[0], float(max(abs(v @ a @ v) for a in G.E.values())), len(charges(M, np.array(sorted(s["X"]))))
            print("parity", z, "whole", whole, "W to", deg, "fields: values", s.get("values"), "free", s.get("free"), "status", s.get("status"), "; forces left, D of the roots, charges left on matter", f, "tops", t, flush=True)
            out.append({"z": z, "whole": whole, "deg": deg, "tops": t} | s)
            if not s["X"]:
                break
    json.dump(out, open(path, "w"), indent=0, default=lambda x: x.item() if hasattr(x, "item") else str(x))


def look(path):
    """the sets of `oddd` with the SO(8) whole and W to four fields: least number of values (to four) in the masses and in the terms that break the proton; forces with those orders (guarded_build_window: largest masses, slack 3)"""
    import itertools

    import guarded_build_window as GW
    from guarded_build_sets import Fields
    from m33_orders import Terms
    from one_heavy_children_screen import build
    from one_heavy_screen import exponents
    from sixth_lattices_tests import model
    from sixth_susy_parity import parities
    D = load("m43_shift.json")
    p, r = D["parent"], next(r for r in D["daughters"] if r["content"] == 51)
    M0 = model("d4", p | {"y": np.array(p["y"]), "V": tuple(p["V"])})
    M = build(M0.L, tuple(p["V"]), np.array(r["l"]), r["k"], M0.c, M0.w, np.array(r["Y"]))
    X, old = parities(M)[1], GW.bare
    light = lambda x, ms: old(x, ms) - np.log(ms / 3e3) / 2 / np.pi * np.array([2 / 3, 2, 2])   # noqa: E731
    m43, z = next((m, z[0]) for n, m, z in strings() if n == "M43")
    on = sorted(map(int, load("few_values.json")["M43 one free scale, after swaps (few_values_swap.py, stopped after 381 tries)"][0]["X"]))
    N = GW.order_list(m43, (parities(m43)[1] @ np.array(z) % 2).astype(bool), on, light=GW.partner(m43, 169), top_=4)      # 169: its only up Higgs with a cubic top
    print("control, stored 15-value set of M43, superpartners at m_S:", {f"{ms:.0e}": GW.window(N, 5 / 3, ms) for ms in (1e9, 1e10, 1e11)})
    for q in json.loads(Path(path).read_text()):
        if q["deg"] != 4 or not q["whole"] or not q["X"]:
            continue
        o, on, a = (X @ np.array(q["z"]) % 2).astype(bool), sorted(map(int, q["X"])), M.at
        T = Terms(Fields(M, o), on, 4)
        f = lambda k, w, o=o, a=a: [int(i) for i in a[k] if o[i] == w]        # noqa: E731
        two = itertools.combinations_with_replacement
        low = lambda F, T=T: min((n for t in F if (n := T.least(t, True)) is not None), default=None)   # noqa: E731
        res = {"QQQL": low([(*t, l) for t in two(f("Q+", 1), 3) if len(set(t)) > 1 for l in f("L-", 1)]), "uude": low([(*t, i, j) for t in itertools.combinations(f("u", 1), 2) for i in f("d", 1) for j in f("e", 1)]),
               "Q Q ~d and Q L d with a d pair (all odd: must be none)": (low([(*t, x) for t in two(f("Q+", 1), 2) for x in f("~d", 1)]), low([(i, l, x) for i in f("Q+", 1) for l in f("L-", 1) for x in f("d", 1)]))}
        for nm, A, B, H in (("up", "Q+", "u", "Hu-"), ("down", "Q-", "d", "L+"), ("lepton", "L-", "e", "L+")):
            res[nm] = {}
            for h in f(H, 0):
                t = np.array([[9 if (n := T.least((i, j, h), lo=0)) is None else n for j in f(B, 1)] for i in f(A, 1)])
                if t.min() < 9:
                    res[nm][h] = exponents(t)
        res["mass of the top doublets with the other even ones"] = {h: [T.least((h, l)) for l in f("L+", 0)] for h in map(int, q["tops"])}
        N = GW.order_list(M, o, on, light=GW.partner(M, int(next(iter(q["tops"])))), top_=4)
        res["orders of the extra pairs (5: none to 4)"] = {f"{k[0]} {k[1]:g}": v for k, v in N.items()}
        for tag, b in (("superpartners at m_S", old), ("gauginos and higgsinos at 3 TeV", light)):
            GW.bare = b
            res[f"least miss, {tag}"] = {f"{ms:.0e}": GW.window(N, r["kY"], ms) for ms in (1e9, 1e10, 1e11)}
        GW.bare = old
        print("z", q["z"], len(on), "values, free scales", q["free"], flush=True)
        for k, v in res.items():
            print("    ", k, v, flush=True)


def classes():
    """which classes g^k hold the neutral fields that switch the extra forces off: charges left on ordinary matter with the fields of some classes only (chiral fields sit in k = 0 to 4)"""
    for n, M, _ in strings():
        sm = np.vstack([M.c, M.w, M.Y[None]])
        N = np.flatnonzero((np.abs(M.P @ sm.T) < 1e-6).all(1))
        k = np.round(M.K[N]).astype(int) % 6
        r = {}
        for nm, S in (("unturned", (0,)), ("g", (1, 5)), ("g^2", (2, 4)), ("g^3", (3,)), ("all but g", (0, 2, 3, 4)), ("all but g^2", (0, 1, 3, 5)), ("all but g^3", (0, 1, 2, 4, 5)), ("none", ())):
            r[nm] = len(charges(M, N[np.isin(k, S)]))
        print(n, "neutral fields by class", dict(sorted(Counter(k.tolist()).items())), "; extra charges left with the fields of", r, flush=True)


def partner():
    """law A, no supercharge: the same count with and without one scalar for every neutral massless fermion"""
    import core_m53 as C
    tot, seen = Counter(), defaultdict(set)
    for n, k, vec, fer, sca, fr in C.readings():
        a, b = C.left_over(vec, fer, sca, *fr), C.left_over(vec, fer, [*sca, *fer], *fr)
        q = k, a[2] or "none", b[2] or "none", a[3], b[3], b[4]
        tot[q] += 1
        seen[q].add(n)
    for q, m in sorted(tot.items()):
        l = sorted(seen[q])
        print("k_Y", q[0], ": extra force on every net copy of", q[1], "(B - L among them)" * q[3], "with the scalars there are; of", q[2], "(B - L among them)" * q[4], "(some anomalous)" * q[5], "if every neutral fermion had its scalar:", m, "readings,", len(l), "classes", l if len(l) < 25 else "")


def length():
    """least p^2 of a left momentum with (B - L)' = 1 and no colour, weak force or Y"""
    from fractions import Fraction as Q
    b = [Q(x, 12) for x in (6, -6, 2, 2, 2, 6, -6, -6, 6, -6, -6, -6, -6, -6, 6, -6)]        # core-m53.md, section 4
    bb, by, yy = sum(x * x for x in b), Q(2, 3), Q(5, 6)
    print("M53: b.b", bb, "b.Y", by, "Y.Y", yy, "-> least p^2 =", 1 / (bb - by * by / yy), "; in SO(10)", 1 / (Q(4, 3) - by * by / yy), "; allowed at the fixed points of law A: 4/3 or less, against 2 in version B")


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
