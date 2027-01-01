# ruff: noqa: E501, E731, E741
"""build-hold: what can hold the fields and the coupling of 9:0 (report build-hold.md).  Run from the root of the repository, needs local/nolock (build_nolock.py)

content K : b of SU(8) from the massless fields of string K, neutral scalars (radii), rank on the left, traces of the charges (anomalous U(1))
numbers   : the energy of the hidden force against one loop, the missing second loop, the size of S and x, the axion
"""
import pickle
import sys

import numpy as np


def content(k="9"):
    from build_nolock import D, Mother, NoSusy, Place, eights, readings
    _row, d, e, three, _ = pickle.load(open(D + f"good{k}.pkl", "rb"))[0]
    s = NoSusy(Mother(int(k)), d, *e).spectrum()
    p = Place(s, readings(s)[three[0]])
    f, b, v = p.f, p.b, s.out["v"][0]
    print("fermions", len(f), "real scalars", len(b), "roots", len(s.roots), [(n, len(r), w) for n, r, w in s.G])
    for nm, x in (("fermions", f), ("scalars", b)):
        print(nm, "multiplets of SU(8), by highest weight:", eights(s, x), " with no charge at all:", int((np.abs(x).max(1) < 1e-6).sum()), " smallest |p|^2:", round(float((x * x).sum(1).min()), 4))
    r = next(r for n, r, w in s.G if n == "A7" and w == 2)[0]
    Tf, Ts = ((x @ r) ** 2 for x in (f, b))                                  # index: sum over states of (p.root/2)^2 x 2/|root|^2
    Tf, Ts, Tv = Tf.sum() / 4, Ts.sum() / 4, ((s.roots @ r) ** 2).sum() / 4 if len(s.roots) else 0
    print("indices: T(vectors)", round(Tv, 3), "T(fermions)", round(Tf, 3), "T(real scalars)", round(Ts, 3))
    print("b of SU(8) with all matter =", round(11 / 3 * Tv - 2 / 3 * Tf - Ts / 6, 3))
    # rank
    q = np.vstack([f, b, v])
    print("rank of all charges", np.linalg.matrix_rank(q, tol=1e-6), "rank of the roots", np.linalg.matrix_rank(s.roots, tol=1e-6))
    t = f.sum(0)
    print("sum of the charges over the fermions: |t| =", round(float(np.sqrt(t @ t)), 4), " component along the roots", round(float(np.abs(s.roots @ t).max()), 6))
    if t @ t > 1e-6:
        h = t / np.sqrt(t @ t)
        hid = (f @ h)
        print("  Tr q T(SU8) / Tr q x 24 =", round(float((hid * (f @ r) ** 2).sum() / 4 / hid.sum() * 24), 6), " Tr q^3 / Tr q =", round(float((hid**3).sum() / hid.sum()), 6))
    return s, p


def push(k="9"):
    """linear part of the one-loop masses along the charges: the push of the anomalous U(1), against Tr q"""
    from build_pot20 import Pot
    V = Pot(int(k))
    s, P, mu = V.s, V.P, V.mu
    t = V.p.f.sum(0)
    h = t / np.sqrt(t @ t)
    u, w, _ = np.linalg.svd(np.eye(P.shape[1]) - np.linalg.pinv(s.roots) @ s.roots)
    U = u[:, w > .5]
    U = U[:, np.linalg.norm(P @ U, axis=0) > 1e-9]
    _, w, vt = np.linalg.svd(P @ U, full_matrices=False)                     # directions without force outside the roots that the fields see
    U = U @ vt[w > 1e-6].T
    Tr = float(t @ h)
    want = Tr / np.sqrt(2) / (48 * np.pi**2)                                 # M_s^2; charge Q = q / sqrt 2 has level one
    print("extra U(1):", U.shape[1], " Tr Q =", round(Tr / np.sqrt(2), 3), " FI term of a string with superpartners: xi =", round(want, 4), "M_s^2;  mass^2 = xi Q")
    f, fr = V.p.f, V.p.fr
    F = {tuple(np.round(72 * a).astype(int)) for a in f}
    same = [tuple(np.round(72 * a).astype(int)) in F for a in P]
    bar = [tuple(np.round(-72 * a).astype(int)) in F for a in P]
    print("sum of Q along the anomaly: fermions", round(float((f @ h).sum() / 2**.5), 3), " scalars of the good hand", round(float((P @ h).sum() / 2**.5), 3), " of them ordinary", round(float((P[~V.eight & 1 > 0] @ h).sum() / 2**.5), 3))
    print("scalars with the left charge of a left-handed fermion:", sum(same), " with the opposite one:", sum(bar), " of", len(P))
    n = [0, 0]
    K = f[:, None] + f[None]
    for a in P[~V.eight]:
        for z, sg in enumerate((1, -1)):
            n[z] += int((np.abs(K + sg * a).max(-1) < 1e-6).sum()) // 2
    print("products fermion fermion scalar that add to zero charge: good hand", n[0], " conjugates", n[1], fr.shape)
    X = P @ U / np.sqrt(2)
    c, *_ = np.linalg.lstsq(np.c_[np.ones(len(mu)), X], mu, rcond=None)
    for nm, q in (("scalars", X.sum(0)), ("fermions", f @ U / np.sqrt(2))):
        q = q.sum(0) if q.ndim == 2 else q
        g = q / (48 * np.pi**2)
        print(f"push along the 8 U(1) against the sum of the charges of the {nm}: cosine {c[1:] @ g / np.linalg.norm(c[1:]) / np.linalg.norm(g):+.3f}  size {np.linalg.norm(c[1:]):.4f} against {np.linalg.norm(g):.4f}")
    g = X.sum(0) / (48 * np.pi**2)
    r = mu - X @ g
    print("masses minus the push predicted by the scalars, nothing fitted: mean", round(float(r.mean()), 4), "spread", round(float(r.std()), 4), "; before: mean", round(float(mu.mean()), 4), "spread", round(float(mu.std()), 4))
    rng = np.random.default_rng(1)
    cs = []
    for _ in range(2000):                                                    # the same sum with the masses dealt again among the fields
        d, *_ = np.linalg.lstsq(np.c_[np.ones(len(mu)), X], rng.permutation(mu), rcond=None)
        cs.append(d[1:] @ g / np.linalg.norm(d[1:]) / np.linalg.norm(g))
    print("cosine with the masses dealt at random: mean", round(float(np.mean(cs)), 3), "spread", round(float(np.std(cs)), 3), "largest of 2000", round(float(np.max(cs)), 3))
    for nm, sel in (("ordinary scalars", ~V.eight), ("all", np.ones(len(mu), bool))):
        y, Z = mu[sel], P[sel] / np.sqrt(2)
        for what, D in (("anomalous direction only", Z @ h[:, None]), ("all U(1)", Z @ U)):
            A = np.c_[np.ones(len(y)), D]
            c, *_ = np.linalg.lstsq(A, y, rcond=None)
            r = y - A @ c
            xi = h[None] * c[1] if D.shape[1] == 1 else (U @ c[1:])[None]
            print(f"{nm:17s} {what:25s} constant {c[0]:+.4f}  |xi| {np.linalg.norm(xi):.4f}  along the anomaly {float((xi @ h).item()):+.4f}  spread {y.std():.4f} -> {r.std():.4f}  xi^2/2 = {float((xi**2).sum()) / 2:.5f}")
    if int(k) != 9:
        return
    i = [V.at[x] for x in ON]
    print("N30: charge Q along the anomaly", np.round(P[i] @ h / np.sqrt(2), 3).tolist(), " mean mass^2", round(float(mu[i].mean()), 4))
    j = V.at[67]
    print("S: push", round(float(X[j] @ g), 4), "of a mass^2", round(float(mu[j]), 4))
    from scipy.optimize import minimize
    for nm, m in (("masses of the table", mu[i]), ("push of the scalars + 0.0068", X[i] @ g + .0068), ("push only", X[i] @ g)):
        G = P[np.array(i)]
        fun = lambda u, m=m, G=G: (((G.T @ u) ** 2).sum() / 4 + m @ u, G @ (G.T @ u) / 2 + m)
        o = minimize(fun, np.full(len(i), .01), jac=True, bounds=[(0, None)] * len(i), options=dict(maxiter=20000, ftol=1e-16, gtol=1e-12))
        u = o.x
        up = {int(V.F[i[n]]): round(float(u[n]) ** .5, 3) for n in np.flatnonzero(u > 1e-6)}
        inside = sum(all(x in {i[n] for n in np.flatnonzero(u > 1e-6)} for x in z) for z in V.three)
        print("D + one loop on the 30 fields,", nm, ": V / g^2 =", round(float(o.fun), 5), " sum of phi^2 =", round(float(u.sum()), 4), " fields on with phi in M_s:", up, " rank", np.linalg.matrix_rank(G[u > 1e-6], tol=1e-6), " products of three inside:", inside)


ON = [int(x) for x in "12 20 21 25 38 46 47 51 52 439 539 550 551 557 562 564 568 579 580 582 595 608 609 610 649 656 659 673 679 696".split()]


def slope(clock="50"):
    """N30: least slope of the one-loop energy among D = F = 0 with sum phi^2 = 1 (all signs and off-diagonal D included)"""
    import time

    from build_pot20 import Full, settle
    t0 = time.time()
    V = Full(9)
    a, rng, n = np.array([V.at[i] for i in ON]), np.random.default_rng(11), len(ON)
    from scipy.optimize import linprog
    o = linprog(V.mu[a], A_eq=np.vstack([V.P[a].T, np.ones(n)]), b_eq=np.r_[np.zeros(V.P.shape[1]), 1.], bounds=(0, None))
    print("least slope with the diagonal D only:", o.status, round(float(o.fun), 4), {ON[i]: round(float(o.x[i]), 3) for i in np.flatnonzero(o.x > 1e-6)})
    h = np.zeros(len(V.F), complex)
    h[a] = np.sqrt(np.maximum(o.x, 0))
    V.use = 0 * V.mu
    print("   tree energy of that direction at equal phases:", f"{V.value(h):.2e}")
    res, k = [], 0
    while time.time() - t0 < float(clock):
        x = np.r_[h[a].real, h[a].imag] + rng.normal(size=2 * n) * .05 if k % 2 == 0 else rng.normal(size=2 * n) * .2
        k += 1
        for big in (1, 30, 1000):
            V.use = V.mu / big
            f, _ = settle(V, a, x, total=1.)
            x = np.r_[f[a].real, f[a].imag]
        V.use = 0 * V.mu
        u = np.abs(f)**2
        res.append((float(V.mu @ u / u.sum()), float(V.value(f) / u.sum()**2), {int(V.F[i]): round(float(u[i] / u.sum()), 3) for i in np.flatnonzero(u > 1e-3)}))
    res.sort(key=lambda z: z[0])
    print("searches", k, "seconds", round(time.time() - t0), "slopes", [(round(z[0], 4), f"{z[1]:.0e}") for z in res])
    for z in res[:2]:
        print("   ", round(z[0], 5), f"tree part / t^2 {z[1]:.1e}", len(z[2]), z[2], "rank", np.linalg.matrix_rank(V.P[[V.at[i] for i in z[2]]], tol=1e-6))


SIX = (46, 52, 595, 610, 673, 679)


def lift(most="7"):
    """products allowed in W (charges; right labels with n - 3 picture changes of one hand) made of n - 1 or n fields of the direction SIX, and the size they give"""
    import itertools

    from build_nolock import changes
    from build_pot20 import ONE, Pot
    V = Pot(9)
    a = [V.at[i] for i in SIX]
    w, R = V.w, V.R
    print("names", {int(V.F[i]): V.name(i) for i in a}, "mass^2", np.round(V.mu[a], 5).tolist(), "sum of the six charges", np.abs(w[a].sum(0)).max())
    ch = changes()
    ch = {tuple(c) for c in ch if c[6:].sum() == 6} if (ONE[6:].sum() == 18) else None
    P = [{(0,) * 9}]
    for _ in range(int(most) - 3):
        P.append({tuple(np.add(x, c)) for x in P[-1] for c in ch})
    print("picture changes of one hand", len(ch), "sums", [len(x) for x in P])
    at = {}
    for i in range(len(w)):
        at.setdefault(tuple(-w[i]), []).append(i)
    for n in range(3, int(most) + 1):
        hit, seen = [], 0
        for c in itertools.combinations_with_replacement(a, n - 1):
            for j in at.get(tuple(w[list(c)].sum(0)), []):
                seen += 1
                d = tuple(R[list(c)].sum(0) + R[j] - ONE)
                if d in P[n - 3]:
                    hit.append((tuple(int(V.F[i]) for i in c), int(V.F[j]), V.name(j)))
        print("n =", n, "| zero total charge:", seen, "| allowed by the right labels too:", len(hit), hit[:8])
    for n in range(4, 9):
        for mu in (.0035, .002, .001):
            # V = mu_total a^2 - ... with W = lam a^n of n equal fields: n lam^2 a^(2n-2) / u - n mu a^2
            aa = (mu * .37 / (n - 1)) ** (1 / (2 * n - 4))
            print(f"W of {n} fields, coefficient 1, slope {mu}: a = g phi = {aa:.3f}, phi = {aa / .37**.5:.3f} M_s;  coefficient 0.1 to 10: a = {aa * 10 ** (1 / (n - 2)):.3f} to {aa * .1 ** (1 / (n - 2)):.3f}")


def refine():
    """the masses of the six fields on a finer grid of z and with a higher tail (the two errors that count, build_loop20.fine); table values 8 x 16, tail 3"""
    from build_loop20 import PI, Blocks, Grid, Loop, classes, current, picture
    S = Loop(9, 0)
    S.s.spectrum()
    p, R, _, _ = classes(S)
    _, r6, cur = current()
    fr = lambda P: np.r_[P[:6] @ S.FR, P[6:]]
    for nm, n1, n2, tail, d in (("z 12 x 24", 12, 24, 3., 5e-3), ("tail 3.5", 8, 16, 3.5, 1.5e-2)):
        G = Grid(n1, n2, tail, nx=5, ny=3, NX=8, NY=6)
        G.z.reshape(-1, G.n)[:, 1:4] *= d / G.d
        G.d = d
        Bl = Blocks(S, G)
        for i in SIX:
            Bl.lt.memo.clear()
            Bl.rt.memo.clear()
            Ps, _ = picture(R[i, :6], R[i, 6:], r6, cur, S.x)
            m, c, *_ = G.total(*Bl.join(p[i] @ S.FL, [Bl.right([(fr(P), w) for P, w in Ps]), Bl.right([(fr(R[i]), 1.)])]))
            print(nm, i, "m^2 / g^2 M_s^2", round(-(m + c).real / (128 * PI**4), 5), flush=True)


def after(phi="0.55"):
    """the six fields on, all equal: masses^2 (g^2 M_s^2; tree and one loop) of everything else, by kind; which fields of N30 come next"""
    from build_pot20 import Full
    V = Full(9)
    n, names = len(V.F), np.array([V.name(i) for i in range(len(V.F))])
    six = [V.at[i] for i in SIX]
    rk = lambda s: np.linalg.matrix_rank(V.P[s], tol=1e-6)
    print("rank of the six", rk(six), " of the 30", rk([V.at[i] for i in ON]), " roots kept", int((np.abs(V.s.roots @ V.P[six].T).max(1) < 1e-6).sum()), "of", len(V.s.roots))
    for f in map(float, phi.split(",")):
        h = np.zeros(n, complex)
        h[six] = f
        w, X = np.linalg.eigh(V.hessian(h))
        part = X[:n]**2 + X[n:]**2
        own = np.array([names[part[:, q].argmax()] for q in range(2 * n)])
        print("phi", f, "| least mass^2 of each kind, before -> after:", {m: (round(float(V.mu[names == m].min()), 4), round(float(w[own == m].min()), 4)) for m in sorted(set(names))})
        for m in sorted(set(names)):
            q = np.flatnonzero((own == m) & (w < -1e-3))
            if len(q):
                print("   negative", m, "real fields", len(q), "of", int((own == m).sum()), "values", sorted({round(float(x), 3) for x in w[q]})[:10])
        neg = w < -1e-3
        on = part[:, neg].sum(1)
        print("   share of N30 fields in the negative masses:", {i: round(float(on[V.at[i]]) / 2, 2) for i in ON if on[V.at[i]] > .1})
        print("   S: diagonal mass^2", round(float(X[V.at[67]]**2 @ w), 4), " least one with S in it", round(float(w[part[V.at[67]] > .1].min()), 4))


def chain(wall="0.3", tries="6"):
    """D, F and one loop on the 30 fields of N30, each phi^2 stopped at WALL (the size where the six-field product stops the direction): how many come on behind the six"""
    from build_pot20 import Full, settle
    V = Full(9)
    a, rng = np.array([V.at[i] for i in ON]), np.random.default_rng(3)
    base = np.vstack([V.p.S, V.g.H])
    names = np.array([V.name(i) for i in range(len(V.F))])
    for wl in map(float, wall.split(",")):
        runs = sorted((settle(V, a, rng.normal(size=2 * len(a)) * .1, wall=wl) for _ in range(int(tries))), key=lambda z: z[1])
        h, v = runs[0]
        u = np.abs(h)**2
        s = np.flatnonzero(u > 1e-4)
        print("wall", wl, "V / g^2", [round(z[1], 5) for z in runs], "| fields on", len(s), {int(V.F[i]): round(float(u[i])**.5, 3) for i in s}, "| off", [i for i in ON if u[V.at[i]] <= 1e-4])
        print("   charges broken", np.linalg.matrix_rank(V.P[s], tol=1e-6), "of 10 | with ours and SU(8)", np.linalg.matrix_rank(np.vstack([base, V.P[s]]), tol=1e-6), "of 22 | roots kept", int((np.abs(V.s.roots @ V.P[s].T).max(1) < 1e-6).sum()))
        w, X = np.linalg.eigh(V.hessian(h))
        part = X[:len(u)]**2 + X[len(u):]**2
        own = np.array([names[part[:, q].argmax()] for q in range(len(w))])
        print("   least mass^2 by kind", {str(m): (round(float(w[own == m].min()), 4), int((w[own == m] < -1e-3).sum())) for m in sorted(set(names))}, " S", round(float(X[V.at[67]]**2 @ w), 4))


def numbers():
    """energies in units M_P^4 / 16, u = g^2"""
    c0 = .02468
    print("needed: eps E (1 + A / 2u) = c0 =", c0)
    for u in (.37, .41, .48):
        print(f"u = {u}: one loop -c0 u^2 = {-c0 * u * u:.5f}")
        for nm, b in (("Sp(8) alone", 55 / 3), ("SU(8) with all its matter", 17.), ("SU(8) alone", 88 / 3), ("E8 alone", 110.), ("SO(34) alone", 11 * 32 / 3), ("SO(44) alone", 154.)):
            A = 32 * np.pi**2 / b
            E = np.exp(-A / u)
            print(f"   {nm:26s} b {b:6.2f} A {A:5.2f}  Lambda/M_s {E**.25:.2e}  E {E:.1e}  E (1 + A/2u) {E * (1 + A / 2 / u):.1e}  eps needed {c0 / (E * (1 + A / 2 / u)):.1e}")
    u = .37
    print("size of eps in colour alone: b/32 x 0.077 GeV^4 / (0.24 GeV)^4 =", round(11 / 32 * .077 / .24**4, 1), "; times (8/3)^2 =", round(11 / 32 * .077 / .24**4 * 64 / 9, 1), " (0.24 GeV: taken from memory)")
    print("second loop for a minimum at u = 0.37: c1 =", round(2 * c0 / 3 / u, 4), " V there in M_P^4:", f"{-c0 * u * u / 48:.1e}", " radius of AdS in M_P^-1:", round(float(np.sqrt(3 / (c0 * u * u / 48))), 0))
    print("tree + one loop + second loop, V = 0 at u = 0.37: c1 =", round(c0 / 2 / u, 4), " t =", round(c0 * u / 2, 5), " as missing central charge 3t/4 =", round(3 * c0 * u / 8, 5))
    c1, t = c0 / 2 / u, c0 * u / 2
    for uu in (.1, .2, .3, .37, .45, .6, 1.):
        print("   V(u)", uu, f"{uu * (t - c0 * uu + c1 * uu * uu):.2e}", end="")
    print()
    for nm, b in (("SU(8) alone", 88 / 3), ("SU(8) with matter", 17.)):
        L = np.exp(-8 * np.pi**2 / b / u)
        for y in (.3, 1.):
            print(f"S from the tadpole y Lambda^3 / (2 mu g^2), {nm}, y = {y}: Lambda {L:.1e}  S = {y * L**3 / (2 * .0335 * u):.1e}")
    for S in (.03, .3):
        L = (S * 2 * .0335 * u) ** (1 / 3)
        print(f"S = {S} needs Lambda = {L:.3f} M_s, that is b = {8 * np.pi**2 / u / -np.log(L):.0f} at u = {u}")
    L4 = np.exp(-32 * np.pi**2 / (88 / 3) / u)
    print("x from the hidden force: phi = sqrt(4 |eps| (Delta b / b) Lambda^4 / (2 mu g^2)), |eps| = 57, Delta b / b = 0.4, mu = 0.008:", f"{np.sqrt(4 * 57 * .4 * L4 / (2 * .008 * u)):.1e}", "M_s")


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
