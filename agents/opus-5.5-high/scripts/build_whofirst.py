# ruff: noqa: E501, E731, E741, N803, N806
"""build-whofirst: which fields a string without superpartners turns on first, all fields included (report build-whofirst.md)

table K:NUM ...  : steepest group of ordinary fields with total charge zero, D = F = 0, that gives at least one fifth to each kind of field; division scalars apart
after K:NUM SIZES ... : second derivatives of the fields that stay off at the lowest point of the neutral descent
breaker K:NUM ... : does a lone breaker of the right-handed force keep colour, and which product of it with a sextet would
along K:NUM SIZES ... : second derivatives along the steepest D = F = 0 group that holds the breaker
forces K:NUM ... : pairs of fermions and how far our three forces are from meeting
rest K:NUM : the steepest groups one after another
"""
import collections
import pickle
import sys

import numpy as np
from build_eleven import anyfull, labels, moved
from scipy.optimize import linprog

C = collections.Counter
U = 1 / (48 * np.pi**2)


def kinds(V, Q):
    """kind of every ordinary field by its whole multiplet, and mask of the components without our charges"""
    from scipy.sparse.csgraph import connected_components
    _, comp = connected_components(Q.root)
    c = comp[Q.conj[V.F]]
    out = {}
    for k in set(c):
        v = np.flatnonzero(c == k)
        out[k] = kind(V.S[v], V.hid[v].any())
    return np.array([out[k] for k in c]), c


def kind(S, hid):
    col, weak, right = S[:, :2].any(), S[:, 3].any(), S[:, 2].any()
    six = col and not (S == 0).all(1).any()
    if hid:
        return "hidden eight, weak" if weak else "hidden eight, charged" if right else "hidden"
    if col:
        return "(4,2,1)" if weak else "sextet" if six and len({tuple(x) for x in S[:, :2].tolist()}) == 6 else "(4,1,2)"
    return "Higgs" if weak else "electric" if right else "neutral"


def steepest(V, bad, mu, allow, need=None, share=.2, most=300):
    """least mean mass^2 with charges zero, no two fields of bad together, at least SHARE in NEED"""
    best, todo, seen = None, [np.flatnonzero(allow)], 0
    while todo and seen < most:
        a = todo.pop()
        seen += 1
        kw = {}
        if need is not None:
            kw = dict(A_ub=-need[a][None].astype(float), b_ub=[-share])
        if not len(a):
            continue
        r = linprog(mu[a], A_eq=np.vstack([V.P[a].T, np.ones(len(a))]), b_eq=np.r_[np.zeros(33), 1], method="highs", **kw)
        if r.x is None or (best is not None and r.fun >= best[0] - 1e-7):
            continue
        on = a[r.x > 1e-9]
        b = np.argwhere(bad[np.ix_(on, on)])
        if not len(b):
            best = r.fun, on, r.x[r.x > 1e-9]
            continue
        i, j = on[b[0]]
        todo += [a[a != j], a[a != i]]
    return best, bool(todo)


def left(V, lab, on, u):
    f = np.zeros(len(V.F), complex)
    f[on] = np.sqrt(u)
    out = {}
    for nm, (y, x) in lab.items():
        if nm.startswith("A7"):
            continue
        T = moved(V, f, y, np.linalg.qr(x.T)[0].T)
        out[nm] = len(T) - int((np.linalg.svd(T, compute_uv=False) > 1e-4).sum()), 2 * len(y) + len(x)
    return out


def table(*names):
    for name in names:
        V, Q, m, exact = anyfull(*name.split(":"))
        k, _ = kinds(V, Q)
        lab, n = labels(V), len(V.F)
        g = Q.conj[V.F]
        bad = (Q.N[np.ix_(g, g)] > 0) | Q.root[np.ix_(g, g)]
        print("STRING", name, "masses", "exact" if exact else "by the rule", "| ordinary", n, dict(C(k.tolist())))
        ok = np.ones(n, bool)
        zero = V.neutral & (k == "(4,1,2)")
        rows = [("neutral only", k == "neutral", None), ("breaker (neutral part) with neutral", (k == "neutral") | zero, zero), ("(4,1,2), any part", ok, k == "(4,1,2)"), ("sextet", ok, k == "sextet"), ("(4,2,1)", ok, k == "(4,2,1)"), ("Higgs", ok, k == "Higgs"), ("electric", ok, k == "electric"), ("half charge", ok, np.char.startswith(k.astype(str), "hidden eight")), ("hidden", ok, k == "hidden"), ("ANYTHING", ok, None)]
        for nm, al, need in rows:
            if need is not None and not need.any():
                continue
            b, cut = steepest(V, bad, V.mu, al, need)
            if b is None:
                print(f"   {nm:36s} none", "(search cut)" if cut else "")
                continue
            lf = left(V, lab, b[1], b[2])
            print(f"   {nm:36s} {b[0]:+.4f}", "(search cut)" if cut else "", "| fields", len(b[1]), dict(C(k[b[1]].tolist())), "| sum of masses^2", round(float(V.mu[b[1]].sum()), 3), "| forces broken", {a: f"{x}/{y}" for a, (x, y) in lf.items() if x < y})
        z = np.flatnonzero(Q.hand == 0)
        from scipy.sparse.csgraph import connected_components
        _, comp = connected_components(Q.root)
        from build_choose import strong
        st, seen = strong(V.s), C()
        for c in {comp[i] for i in z}:
            v = np.flatnonzero(comp == c)
            if comp[Q.conj[v[0]]] < c:
                continue
            S = np.round(2 * Q.p[v] @ np.array(V.p.S).T).astype(int)
            seen[kind(S, np.abs(Q.p[v] @ st.T).max() > 1e-6), round(float(m[v[0]]), 4)] += 1
        print("   DIVISION multiplets:", sorted(seen.items(), key=lambda x: x[0][1]), flush=True)


def after(name, *sizes):
    """second derivatives of all fields that stay off, at the lowest point of the neutral descent of build_eleven follow (ordinary and division scalars)"""
    k, num = name.split(":")
    V, Q, m, _ = anyfull(k, num)
    kd, g = kinds(V, Q)[0], Q.conj[V.F]
    print("STRING", name)
    for size in sizes:
        for what in ("neutral", "neutral+division"):
            f, t, z = pickle.load(open(f"local/eleven/follow_{k}_{num}_{size}_{what}.pkl", "rb"))
            K = np.array([Q.contact(i, g) for i in z])
            add, u = t @ K, np.abs(f)**2

            def grad(h, add=add):
                return V.value(h, True)[1] + add * h
            # what one more unit of size gains along the fields that are on
            lam = float(np.real(np.vdot(f, grad(f))) / max(u.sum(), 1e-12)) if u.sum() > 1e-6 else float("nan")
            out = bends(V, kd, f, grad)
            print(f"  size {size} {what:16s} on: ordinary {u.sum():.3f} breaker {u[kd == '(4,1,2)'].sum():.4f} division {t.sum():.3f} | slope of the fields that are on {lam:+.4f} |", out, flush=True)


def breaker(*names, top=12):
    """one or two colours: quartic of a lone (4,1,2), and the least product breaker breaker sextet neutrals"""
    from build_eleven import Right
    from scipy.optimize import Bounds, LinearConstraint, milp
    R = Right()
    for name in names:
        V, Q, m, _ = anyfull(*name.split(":"))
        kd, comp = kinds(V, Q)
        g, n = Q.conj[V.F], len(V.F)
        one = [x for x in sorted(set(comp)) if kd[comp == x][0] == "(4,1,2)"]
        sx, N = np.flatnonzero(kd == "sextet"), np.flatnonzero(kd == "neutral")
        # neutral fields with equal gauge charges count once for the charges
        W, back = np.unique(V.w[N], axis=0, return_index=True)
        print("STRING", name)
        for a, b in [(x, y) for i, x in enumerate(one) for y in one[i:]]:
            v, u = np.flatnonzero(comp == a), np.flatnonzero(comp == b)
            i = v[0]
            j = next(j for j in u if not Q.root[g[i], g[j]] and (V.S[i] + V.S[j])[2:].any() == 0 and abs(V.S[i] + V.S[j]).any() and sum(V.S[i][:2] != V.S[j][:2]))
            quart = []
            for q in ([i], [i, j]):
                f = np.zeros(n, complex)
                f[q] = 1 / np.sqrt(len(q))
                quart.append(V.value(f, True)[0] - float(V.mu[q].mean()))
            best = None
            for s in sx:
                t = -(V.w[i] + V.w[j] + V.w[s])
                r = milp(np.ones(len(W)), constraints=LinearConstraint(W.T.astype(float), t, t), integrality=np.ones(len(W)), bounds=Bounds(0, top))
                if r.x is None or r.x.sum() > top - 3 + .5:
                    continue
                k = np.round(r.x).astype(int)
                o = 3 + int(k.sum())
                good = R.ok(V.R[i] + V.R[j] + V.R[s] + k @ V.R[N[back]], o)
                if best is None or (o, not good) < best[:2]:
                    best = o, not good, {int(N[back][x]): int(k[x]) for x in np.flatnonzero(k)}, round(float(V.mu[s]), 4)
            print(f"   breakers {a} ({V.mu[v[0]]:+.4f}) {b} ({V.mu[u[0]]:+.4f}): quartic/g^2 one field {quart[0]:.3f}, two colours and both right signs {quart[1]:.3f} | least product with a sextet:", "none by charges" if best is None else f"order {best[0]}, right labels {'allow' if not best[1] else 'forbid'} it, neutrals {best[2]}, sextet mass^2 {best[3]}", flush=True)


def bends(V, kd, f, grad, keep=False):
    """least second derivative of each kind of field that is not neutral, at f"""
    out = {}
    for nm in sorted(set(kd.tolist()) - {"neutral"}):
        v = np.flatnonzero((kd == nm) & ~V.neutral)
        H, e = np.zeros((2 * len(v), 2 * len(v))), 1e-4
        for a, i in enumerate(v):
            for b, w in enumerate((1, 1j)):
                h, l = f.copy(), f.copy()
                h[i] += e * w
                l[i] -= e * w
                d = (grad(h) - grad(l))[v] / (2 * e)
                H[a + b * len(v)] = np.r_[d.real, d.imag]
        x = np.linalg.eigvalsh((H + H.T) / 2)
        out[nm] = x if keep else f"{x[0]:+.4f} ({int((x < -1e-4).sum() / 2)} of {len(v)} negative)"
    return out


def along(name, *sizes):
    """second derivatives along the steepest D = F = 0 group that holds a neutral breaker"""
    V, Q, m, _ = anyfull(*name.split(":"))
    kd, comp = kinds(V, Q)
    g = Q.conj[V.F]
    bad = (Q.N[np.ix_(g, g)] > 0) | Q.root[np.ix_(g, g)]
    zero = V.neutral & (kd == "(4,1,2)")
    print("STRING", name)
    for share in (.2, .4, .6):
        b, cut = steepest(V, bad, V.mu, (kd == "neutral") | zero, zero, share)
        if b is None:
            print("  share", share, "none")
            continue
        print(f"  share {share} mean mass^2 {b[0]:+.4f}", "(search cut)" if cut else "", "| on:", [(kd[i], int(comp[i]), round(float(x), 3), round(float(V.mu[i]), 4)) for i, x in zip(b[1], b[2], strict=True)])
        for size in map(float, sizes):
            f = np.zeros(len(V.F), complex)
            f[b[1]] = np.sqrt(size * b[2])
            print(f"    size {size}:", bends(V, kd, f, lambda h: V.value(h, True)[1]), flush=True)


def miss(n, heavy=3e17, mix=1.0):
    """one loop, k_Y = 5/3 (method of build-nofall): least largest difference of 1/alpha at the string scale with every pair of free mass, 1 TeV or more.  n: (colour, weak, 6|Y|) -> pairs; the right-handed force broken at the string scale"""
    T, W = {1: 0, 3: .5, 6: 2.5, 8: 3}, {1: 0, 2: .5, 3: 2}
    sp = [(k, v) for k, v in sorted(n.items()) if v and k != (1, 1, 0)]
    b = np.array([[4 / 3 * (y / 6)**2 * c * w * .6, 4 / 3 * c * W[w], 4 / 3 * T[c] * w] for (c, w, y), _ in sp]).T
    up = np.array([.6 * 127.95 * (1 - .2312), 127.95 * .2312, 1 / .118]) - np.array([41 / 10, -19 / 6, -7]) * np.log(heavy / 91.19) / 2 / np.pi
    lg, k = np.log(heavy / 1e3) / 2 / np.pi, len(sp)
    A = np.vstack([np.c_[-b, -np.ones(3), -np.ones(3)], np.c_[b, np.ones(3), -np.ones(3)]])
    r = linprog(np.r_[np.zeros(k + 1), 1.], A_ub=A, b_ub=np.r_[-up, up], bounds=[(0, v * lg * mix) for _, v in sp] + [(4, None), (0, None)], method="highs")
    return round(float(r.fun), 2), round(float(r.x[k]), 1), {q: round(float(x / lg), 2) for (q, _), x in zip(sp, r.x, strict=False) if x > 1e-6}


def forces(*names):
    """fermions under our forces, pairs, and how far the forces are from meeting: pairs free, pairs kept within a factor 10, 100, 1000 of the string scale, none"""
    from build_choose import place
    for name in names:
        s, pl = place(*name.split(":"))
        H = np.vstack([r for _, r, w in s.G if w == 2])
        a, b, x, c = pl.S
        col = (2 * a + b) / 3, (a + 2 * b) / 3
        y = x - (x @ a) * col[0] - (x @ b) * col[1] - (x @ c) * c / 2
        l = np.round(pl.f @ np.array([a, b, c]).T).astype(int)
        d = {(0, 0): 1, (1, 0): 3, (0, 1): -3, (1, 1): 8, (2, 0): 6, (0, 2): -6}
        n = C((d[tuple(v[:2].tolist())], int(v[2]) + 1, round(6 * float(q @ y)) + 0, bool(np.abs(H @ q).max() > 1e-6)) for v, q in zip(l, pl.f, strict=True) if (v >= 0).all())
        pairs, blind, left = C(), C(), {}
        for (k, w, q, e), v in n.items():
            o = (-k if abs(k) in (3, 6) else k, w, -q, e)
            if v > n[o]:
                left[k, w, q, e] = v - n[o]
            if o >= (k, w, q, e):
                m = min(v, n[o]) / (1 if o != (k, w, q, e) else 2)
                pairs[abs(k), w, abs(q)] += m
                blind[abs(k), w, abs(q)] += 0 if e else m
        print("STRING", name, "k_Y", round(2 * float(y @ y), 4), "| left over (colour, weak, 6Y, hidden strong)", left, "| pairs", dict(pairs), "| without hidden strong force", {k: v for k, v in blind.items() if v})
        for nm, z in (("all", pairs), ("without hidden", blind)):
            if sum(z.values()):
                print("   pairs", nm, "| free", miss(z), *(f"| within {10**e} of the string scale {miss(z, mix=e * np.log(10) / np.log(3e14))}" for e in (1, 2, 3)))
        print("   no pair at work: miss", miss({(3, 1, 2): 1e-9})[:2], flush=True)


def rest(name, steps=7):
    """steepest D = F = 0 groups one after another, each time leaving out the multiplet with the lowest mass^2 of the last one"""
    V, Q, _, _ = anyfull(*name.split(":"))
    kd, comp = kinds(V, Q)
    g, off = Q.conj[V.F], []
    bad = (Q.N[np.ix_(g, g)] > 0) | Q.root[np.ix_(g, g)]
    for _ in range(int(steps)):
        b, cut = steepest(V, bad, V.mu, ~np.isin(comp, off), most=150)
        if b is None:
            return
        print("off", off, f"| least mean {b[0]:+.4f}", "(search cut)" if cut else "", [(str(kd[i]), int(comp[i]), round(float(x), 2), round(float(V.mu[i]), 4)) for i, x in zip(b[1], b[2], strict=True)], flush=True)
        off.append(int(comp[min(b[1], key=lambda i: V.mu[i])]))


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
