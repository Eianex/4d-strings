# ruff: noqa: E501, E731, E741, N803, N806
"""build-thirteen: string 13:3 with exact one-loop masses (report build-thirteen.md)
Exact masses first: build_loop20.py masses 13 3.  Needs build_noright.py (branch build-noexo) on the path.

run MODULE ORDER K:NUM ... : an order of build_noright, build_eleven or build_whofirst read at the place of build_noright (three families, lock, no right-handed force)
mesh K NUM N1            : masses on two meshes side by side
close K:NUM SECONDS KINDS : steepest group of each kind, closed
group K:NUM I,J,.. SIZE    : full potential along one group, and what it leaves
after K:NUM               : the points of the descent
exact K:NUM              : exact against rule, division multiplets, negative fields by charge
"""
import importlib
import pickle
import sys

import numpy as np


def place():
    import build_choose as B
    from build_noright import where
    B.place = lambda k, num: where(f"{k}:{num}")


def run(module, order, *a):
    place()
    m = importlib.import_module(module)
    if hasattr(m, "place"):
        import build_choose as B
        m.place = B.place
    getattr(m, order)(*a)


def mesh(k="13", num="3", n1="12"):
    a, b = ({z["i"]: z for z in pickle.load(open(f"local/loop20/masses_{k}_{num}_{n}_0.pkl", "rb"))} for n in (8, n1))
    d = [(i, round(a[i]["m2"], 5), round(b[i]["m2"], 5)) for i in b if i in a]
    print("fields", len(d), "| largest difference", max(abs(x - y) for _, x, y in d).round(5), d)


def exact(nm="13:3"):
    from scipy.sparse.csgraph import connected_components
    place()
    import build_choose as B
    from build_noright import kind
    k, num = nm.split(":")
    s, pl = B.place(k, num)
    Q = B.Rule(s)
    _, comp = connected_components(Q.root)
    S, hid = np.round(2 * Q.p @ np.array(pl.S).T).astype(int), np.abs(Q.p @ B.strong(s).T).max(1) > 1e-6
    rows = []
    for z in pickle.load(open(f"local/loop20/masses_{k}_{num}_8_0.pkl", "rb")):
        i = z["i"]
        v = np.flatnonzero(comp == comp[i])
        rows.append((round(z["m2"], 5), round(float(Q.mass(i)[0]), 5), "division" if Q.hand[i] == 0 else "ordinary", "/".join(sorted({kind(S[x], hid[x]) for x in v})), len(v), int(i), int(Q.sec[i][0]), z["name"]))
    e = np.array([(r[0], r[1]) for r in rows])
    print(nm, "multiplets", len(rows), "| exact - rule: mean", (e[:, 0] - e[:, 1]).mean().round(4), "spread", (e[:, 0] - e[:, 1]).std().round(4), "largest", np.abs(e[:, 0] - e[:, 1]).max().round(4), "| same sign", int((np.sign(np.round(e[:, 0], 3)) == np.sign(np.round(e[:, 1], 3))).sum()))
    for r in sorted(rows, key=lambda r: (r[2], r[0])):
        print("  ", r)


def close(nm="13:3", limit="50", which="anything,colour,electric,weak,neutral"):
    """steepest group closed by an integer program: shares u >= 0 of the ordinary fields, sum 1, all charges zero, no two fields of a product of three or joined by a root; at least a fifth of the kind asked"""
    import time

    from scipy.optimize import Bounds, LinearConstraint, milp
    place()
    from build_noright import kind, load
    V, Q, m, ex = load(nm)
    n, g = len(V.F), Q.conj[V.F]
    bad = (Q.N[np.ix_(g, g)] > 0) | Q.root[np.ix_(g, g)]
    k = np.array([kind(V.S[i], V.hid[i]) for i in range(n)])
    I, J = np.nonzero(np.triu(bad, 1))
    E = np.zeros((len(I), 2 * n))
    E[np.arange(len(I)), n + I] = E[np.arange(len(I)), n + J] = 1
    u, s, vt = np.linalg.svd(V.P, full_matrices=False)
    P = V.P @ vt[:(s > 1e-8).sum()].T
    has = lambda w: np.array([w in x for x in k])
    need = dict(anything=None, colour=has("colour"), electric=V.S.any(1) & ~has("colour") & ~has("weak"), weak=has("weak"), neutral=None)
    for w in which.split(","):
        t0, up = time.time(), np.ones(2 * n)
        if w == "neutral":
            up[:n][k != "neutral"] = 0
        con = [LinearConstraint(np.c_[P.T, 0 * P.T], 0, 0), LinearConstraint(np.r_[np.ones(n), np.zeros(n)][None], 1, 1), LinearConstraint(np.c_[np.eye(n), -np.eye(n)], -np.inf, 0), LinearConstraint(E, -np.inf, 1)]
        if need[w] is not None:
            con.append(LinearConstraint(np.r_[need[w].astype(float), np.zeros(n)][None], .2, np.inf))
        r = milp(np.r_[V.mu, np.zeros(n)], constraints=con, integrality=np.r_[np.zeros(n), np.ones(n)], bounds=Bounds(0, up), options=dict(time_limit=float(limit)))
        if r.x is None:
            print(nm, w, "none", r.message, flush=True)
            continue
        on = np.flatnonzero(r.x[:n] > 1e-6)
        print(nm, "masses", "exact" if ex else "by the rule", "|", w, "value", round(float(r.fun), 5), "bound", round(float(r.mip_dual_bound), 5), "|", [(str(k[i]), int(g[i]), round(float(r.x[i]), 3), round(float(V.mu[i]), 4)) for i in on], round(time.time() - t0), "s", flush=True)


def group(nm="13:3", on="107,224,248,246", size=".2"):
    """full fourth-order potential along one group with equal shares; what each field is; generators the group leaves untouched; products of three of its fields with one neutral"""
    place()
    from build_eleven import labels
    from build_noright import kind, load
    from build_whofirst import left
    V, Q, m, ex = load(nm)
    at = {int(i): a for a, i in enumerate(Q.conj[V.F])}
    v, x = np.array([at[int(i)] for i in on.split(",")]), float(size)
    f = np.zeros(len(V.F), complex)
    f[v] = np.sqrt(x / len(v))
    E, g = V.value(f, True)
    print(nm, "size", x, "V/g^2", round(float(E), 6), "masses alone", round(float(x * V.mu[v].mean()), 6), "| steepest slope of the fields that are off", round(float(np.abs(np.delete(g, v)).max()), 6), "| charges left", np.abs(V.P[v].sum(0)).max().round(8))
    S = np.array(V.p.S)
    a, b, y, c = S
    col = (2 * a + b) / 3, (a + 2 * b) / 3
    hyp = y - (y @ a) * col[0] - (y @ b) * col[1] - (y @ c) * c / 2
    for i in v:
        print("   field", int(Q.conj[V.F][i]), kind(V.S[i], V.hid[i]), "colour weights", V.S[i][:2].tolist(), "weak", int(V.S[i][3]), "6Y", round(6 * float(V.P[i] @ hyp), 3), "mass^2", round(float(V.mu[i]), 4), "| with a neutral field and a third one:", sorted({(kind(V.S[q], V.hid[q])) for t in V.three if i in t for p in t for q in t if p != i and q != i and p != q and V.neutral[p]}))
    lf = left(V, labels(V), v, np.ones(len(v)) * x / len(v))
    print("   generators untouched", {k: f"{p}/{q}" for k, (p, q) in lf.items()})


def after(nm="13:3", charged="107", sizes="0.05,0.2,0.4"):
    """the points of build_eleven follow: fields that are on, and least second derivatives of the charged and coloured fields that are off"""
    place()
    from build_eleven import anyfull
    from build_noright import kind
    from build_whofirst import bends
    k, num = nm.split(":")
    V, Q, m, _ = anyfull(k, num)
    kd = np.array([kind(V.S[i], V.hid[i]) for i in range(len(V.F))])
    e = int(np.flatnonzero(Q.conj[V.F] == int(charged))[0])
    for size in sizes.split(","):
        for what in ("neutral", "everything"):
            f, t, z = pickle.load(open(f"local/eleven/follow_{k}_{num}_{float(size)}_{what}.pkl", "rb"))
            K = np.array([Q.contact(i, Q.conj[V.F]) for i in z])
            u, grad = np.abs(f)**2, lambda h, add=t @ K: V.value(h, True)[1] + add * h
            print(nm, size, what, "| on:", {str(x): round(float(u[kd == x].sum()), 4) for x in sorted(set(kd)) if u[kd == x].sum() > 1e-4}, f"field {charged}:", round(float(u[e]), 4), "| largest", [(int(Q.conj[V.F][i]), round(float(u[i]), 3)) for i in np.argsort(-u)[:5]], "|", bends(V, kd, f, grad), flush=True)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
