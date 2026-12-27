"""Full massless spectrum, anomalies, couplings and other hypercharges of the N = 1 models of
../data/e6_dot_three_models.json.

table MODEL    left-handed chiral multiplets (gauginos removed) as highest weights of the whole
               non-abelian group, with 6 Y and sector; every anomaly; one-loop coefficients
hyper MODEL    least k_Y' over ALL directions Y' of the Cartan orthogonal to colour and weak whose
               net content is again exactly three families (depth-first search, pruned by the norm)
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE table|hyper MODEL [seconds]
"""

import json
import sys
import time
from collections import Counter, defaultdict

import e6_dot_lattices as dl
import e6_dot_three as t3
import numpy as np

EPS = 1e-5


def load(name):
    r = json.loads((dl.DATA.parent / "e6_dot_three_models.json").read_text())[name]
    x = t3.lattice(r["lattice"])
    h = t3.shift(x, r)
    co, _, f = t3.frame(x, r)
    v = t3.vectors(x, h)
    q, n, sec = x.weyl(r["lift"], h, x.sector2(np.array(r["h3"]) @ x.b / 3),
                       x.sector3(np.array(r["h2"]) @ x.b / 2), by_sector=True)
    # exact keys: 6 q.b is an integer for every charge (b basis of I), so no weight is split
    m = 6 * (x.b @ x.ch).T
    back = np.linalg.inv(m)

    def keys(z):
        k = z @ m
        assert np.abs(k - np.round(k)).max() < 1e-3
        return np.round(k).astype(int)
    acc = defaultdict(float)
    for p, k, s in zip(keys(q), n, sec, strict=True):
        acc[int(s), tuple(p.tolist())] += k
    # one gaugino for each charged vector (N = 1); the gauginos are in theta^0
    for p in keys(v):
        assert (0, tuple(p.tolist())) in acc
        acc[0, tuple(p.tolist())] -= 1
    acc = {u: k for u, k in acc.items() if abs(k) > 1e-3}
    assert min(acc.values()) > 0
    q = np.array([u[1] for u in acc]) @ back
    v = keys(v) @ back
    sec = np.array([u[0] for u in acc])
    n = np.array(list(acc.values()))
    assert np.abs(n - np.round(n)).max() < 1e-3
    k3, k2 = r["levels"]
    y = f - (2 * co[0] + co[1]) / 3 - co[2] / 2
    return r, co, y, v, q, np.round(n).astype(int), sec, (k3, k2), keys


def factors(v, co):
    """Simple factors as arrays of roots, colour and weak first."""
    left = np.ones(len(v), bool)
    out = []
    for seed in (co[0], co[2], *v):
        on = left & (np.abs(v @ seed) > EPS)
        if not on.any():
            continue
        while True:
            new = left & (np.abs(v @ v[on].T) > EPS).any(1)
            if (new == on).all():
                break
            on = new
        out.append(v[on])
        left &= ~on
    return out


def simple(roots, co, i):
    """Simple coroots; for colour and weak the ones of the frame."""
    if i < 2:
        return np.array([co[0], co[1]]) if i == 0 else np.array([co[2]])
    d = np.random.default_rng(1).normal(size=roots.shape[1])
    pos = roots[roots @ d > 0]
    s = [r for r in pos if not any(np.abs(a + b - r).max() < 1e-4 for a in pos for b in pos)]
    return np.array([2 * r / (r @ r) for r in s])


def representations(q, n, sec, roots, sim, keys):
    """Irreducible representations [(labels, highest weight, sector, number, dimension)], from
    the character times the Weyl denominator: number(w) = sum_s sign(s) mult(w + rho - s rho).
    The neutral weights are not in the lists; they only enter the neutral singlets."""
    allco = np.vstack(sim)
    dual, half = [], []
    for x, c in zip(roots, sim, strict=True):
        pos = x[(np.linalg.lstsq(c, np.ones(len(c)), rcond=None)[0] @ x.T) > 0]
        rho = pos.sum(0) / 2
        half.append((rho, pos))
        orb = {tuple(np.round(rho, 4) + 0.): (rho, 1)}
        todo = [(rho, 1)]
        while todo:
            u, e = todo.pop()
            for cc in c:
                w = u - (u @ cc) * 2 * cc / (cc @ cc)
                if tuple(np.round(w, 4) + 0.) not in orb:
                    orb[tuple(np.round(w, 4) + 0.)] = (w, -e)
                    todo.append((w, -e))
        dual.append([(tuple(keys((rho - w)[None])[0].tolist()), e) for w, e in orb.values()])
    out = []
    for s in sorted(set(sec.tolist())):
        qs = q[sec == s]
        m = {tuple(k): int(t) for k, t in zip(keys(qs).tolist(), n[sec == s], strict=True)}
        pos = dict(zip(m, qs, strict=True))
        for d in dual:
            new = defaultdict(int)
            for k, t in m.items():
                for u, e in d:
                    new[tuple(a - b for a, b in zip(k, u, strict=True))] += e * t
            m = new
        total = 0
        for k, p in pos.items():
            lab = np.round(allco @ p).astype(int)
            if (lab >= 0).all() and m[k]:
                assert m[k] > 0, "not a representation"
                dim = 1.
                for rho, ps in half:
                    dim *= np.prod([((p + rho) @ a) / (rho @ a) for a in ps])
                out.append((lab, p, s, m[k], round(dim)))
                total += m[k] * round(dim)
        print("   sector", s, "charged states", int(n[sec == s].sum()),
              "sum of the dimensions", total, "(the difference is neutral states)")
    return out


def table(name):
    r, co, y, v, q, n, sec, (k3, k2), keys = load(name)
    roots = factors(v, co)
    sim = [simple(x, co, i) for i, x in enumerate(roots)]
    names = []
    for x, s in zip(roots, sim, strict=True):
        m = (x**2).sum(1)
        names.append(f"rank {len(s)}, {len(x)} roots, level {2 / m.max():.3g}")
    print("==", name, "levels", k3, k2, "k_Y", round(2 * y @ y, 6))
    print("factors:", names, "| abelian rank", 14 - sum(map(len, sim)))
    print("part of Y inside each factor (fraction of Y^2):", [round(float(np.linalg.norm(
        np.linalg.lstsq(s.T, y, rcond=None)[0] @ s)**2 / (y @ y)), 4) for s in sim])
    reps = representations(q, n, sec, roots, sim, keys)
    cut = np.cumsum([0, *map(len, sim)])
    group = defaultdict(Counter)
    for lab, _p, s, k, dim in reps:
        key = tuple(tuple(int(t) for t in lab[a:b]) for a, b in zip(cut, cut[1:], strict=False))
        # Y of a member of a multiplet of the hidden group is not constant: list its values
        group[key][int(s)] += k
        group[key]["dim"] = dim
    print("chiral multiplets by Dynkin labels of the factors {sector: number}, dim = dimension:")
    for key, c in sorted(group.items(), key=str):
        print("  ", *("".join(map(str, u)) for u in key), "dim", c.pop("dim"), dict(c))
    c = t3.content(q, n, (*co, y + (2 * co[0] + co[1]) / 3 + co[2] / 2))
    print("Standard Model content (l1, l2, lw, 6Y): (number, conjugates, net, by sector)")
    by = {s: t3.content(q[sec == s], n[sec == s], (*co, y + (2 * co[0] + co[1]) / 3 + co[2] / 2))
          for s in sorted(set(sec))}
    for t, k in sorted(t3.exotics(c).items(), reverse=True):
        u = (t[1], t[0], t[2], -t[3])
        print("  ", t, *k, k[0] - k[1], {int(s): (d[t], d[u]) for s, d in by.items()
                                         if d[t] or d[u]})
    print("anomalies (left-handed, trace over all multiplets):")
    yq = q @ y
    print(f"  sum Y {n @ yq:.6f}  sum Y^3 {n @ yq**3:.6f}")
    for i, s in enumerate(sim):
        lab = q @ s[0]
        cube = n @ (q @ s.sum(0))**3 if len(s) > 1 else 0.
        two = round(float(n @ (np.abs(np.abs(lab) - 1) < EPS) / 2))
        print(f"  factor {i}: G^2 Y {n @ (lab**2 * yq):.6f}, G^3 {cube:.6f}",
              f"doublets {two}" if len(s) == 1 else "")
    lin = n @ q
    cub = np.einsum("n,ni,nj,nk->ijk", n, q, q, q)
    e = np.eye(14)
    form = sum(np.einsum(z, lin, e) for z in ("i,jk->ijk", "j,ik->ijk", "k,ij->ijk")) / 12
    print(f"  the 560 cubic anomalies against (t_i g_jk + ..)/12: largest difference "
          f"{np.abs(cub - form).max():.1e}, largest component {np.abs(cub).max():.4f}, "
          f"|Tr q| {np.linalg.norm(lin):.4f}, t.Y {lin @ y:.6f}")
    # one-loop coefficients, N = 1, all chiral multiplets included
    b = {}
    for i, z in ((3, co[0]), (2, co[2])):
        b[i] = float(n @ (q @ z)**2 / 4 - 3 * i)      # T(fundamental) = 1/2
    b["Y"] = float(n @ yq**2 - 3 * (v @ y) @ (v @ y))
    print(f"  one loop, everything massless: b_3 {b[3]:.3f} b_2 {b[2]:.3f} b_Y {b['Y']:.3f}")


def hyper(name, seconds=300):
    r, co, y, v, q, n, sec, (k3, k2), keys = load(name)
    c3, c2 = np.array([co[0], co[1]]), co[2]
    p = np.linalg.qr(np.vstack([c3, c2]).T, mode="complete")[0][:, 3:]    # orthogonal directions
    # families or their conjugates: put Q in (0, 1; 1)
    if any((np.round(q @ np.array(co).T).astype(int) == (1, 0, 1)).all(1)):
        q = -q
    l1, l2, lw = (np.round(q @ z).astype(int) for z in co)
    kind = {"Q": [], "t": [], "T": [], "L": [], "e": []}
    for a, b, w, z, k in zip(l1, l2, lw, q @ p, n, strict=True):
        t = {(0, 1, 1): "Q", (1, 0, 1): "Qc", (1, 0, 0): "t", (0, 1, 0): "T", (0, 0, 1): "L",
             (0, 0, 0): "e"}.get((a, b, w))
        if t:
            kind.setdefault(t, []).extend([z] * int(k))
    print("==", name, {t: len(z) for t, z in kind.items()}, "k_Y", round(2 * y @ y, 5))
    assert "Qc" not in kind
    best = [2 * y @ y - 1e-6, None]
    t0 = time.time()
    seen = set()
    nodes = [0]
    # the orientation of the triplets: Q is (0, 1), so uc and dc are (1, 0) here
    yp = y @ p
    target = Counter({("t", -4): 3, ("t", 2): 3, ("L", -3): 3, ("e", 6): 3})

    def add(basis, val, z, c):
        """Constraint Y'.z = c on top of an orthonormal set; None if inconsistent."""
        u = z - basis.T @ (basis @ z) if len(basis) else z
        s = np.linalg.norm(u)
        rest = c - (val @ (basis @ z) if len(basis) else 0.)
        if s < 1e-4:
            return (basis, val) if abs(rest) < 1e-4 else None
        return np.vstack([basis, u / s]) if len(basis) else (u / s)[None], np.append(val, rest / s)

    def net(yv):
        c = Counter()
        for t, z in kind.items():
            for w, k in Counter(np.round(6 * np.array(z) @ yv, 3).tolist()).items():
                s = {"T": "t"}.get(t, t)
                w = -w if t == "T" else w
                k = -k if t == "T" else k
                if s in "Le" and w < 0:
                    w, k = -w, -k
                c[s, w + 0.] += k
        return c

    def fails(yv):
        """First kind of state whose net number is wrong: (kind, 6Y, wanted, found)."""
        c = net(yv)
        want = {("Q", 1.): 3, ("t", -4.): 3, ("t", 2.): 3, ("L", 3.): -3, ("e", 6.): 3}
        for u in [*want, *c]:
            if u[1] == 0 and u[0] in "Le":
                continue
            if abs(c[u] - want.get(u, 0)) > 0:
                return u, want.get(u, 0), c[u]
        return None

    def key(basis, val):
        yv = val @ basis
        return (len(val), *np.round(basis.T @ basis, 3).ravel().tolist(),
                *np.round(yv, 3).tolist())

    def go(basis, val):
        nodes[0] += 1
        if time.time() - t0 > seconds:
            raise TimeoutError
        if 2 * val @ val >= best[0]:
            return
        k = hash(key(basis, val))
        if k in seen:
            return
        seen.add(k)
        yv = val @ basis
        # which members of the families are already fixed by the constraints
        fixed = Counter()
        free = defaultdict(list)
        for t in ("t", "L", "e"):
            for z in kind[t]:
                if np.linalg.norm(z - basis.T @ (basis @ z)) < 1e-4:
                    fixed[t, round(6 * float(z @ yv), 3)] += 1
                else:
                    free[t].append(z)
        for (t, w), m in target.items():
            if fixed[t, w] < m:
                done = set()
                for z in free[t]:
                    a = tuple(np.round(z, 3))
                    if a in done:
                        continue
                    done.add(a)
                    new = add(basis, val, z, w / 6)
                    if new:
                        go(*new)
                return
        bad = fails(yv)
        if bad is None:
            best[0], best[1] = 2 * val @ val - 1e-6, yv @ p.T
            print(f"   found k_Y' = {2 * val @ val:.5f} after {time.time() - t0:.0f} s",
                  flush=True)
            return
        # some extra state is unpaired at this Y': every solution above it changes the pairing;
        # branch on the partner (or the family slot) of one free state
        (t, w), _, _ = bad
        s, sg = t, 1
        pool = kind[s] + ([-z for z in kind["T"]] if s == "t" else [])
        if s in "Le":
            pool = kind[s]
        cand = [z for z in pool if abs(abs(6 * z @ yv) - abs(w)) < 1e-2
                and np.linalg.norm(z - basis.T @ (basis @ z)) > 1e-4]
        if not cand:
            # all states of this kind are fixed: only a free state can move to this charge
            cand = [z for z in pool if np.linalg.norm(z - basis.T @ (basis @ z)) > 1e-4]
            for z in cand:
                for sg in ((1, -1) if s in "Le" else (1,)):
                    new = add(basis, val, z, sg * w / 6)
                    if new:
                        go(*new)
            return
        z = cand[0]
        # its charge must be a family charge, zero, or opposite to that of a partner
        slots = {"t": (-4, 2), "L": (-3, 3, 0), "e": (6, -6, 0), "Q": (1,)}[s]
        for c in slots:
            new = add(basis, val, z, c / 6)
            if new:
                go(*new)
        partners = pool if s in "Le" else [-u for u in kind["T"]] + kind["t"]
        done = set()
        for u in partners:
            d = z + u if s in "Le" else z - u
            a = tuple(np.round(d, 3))
            if np.linalg.norm(d) < 1e-4 or a in done:
                continue
            done.add(a)
            new = add(basis, val, d, 0.)
            if new and len(new[1]) > len(val):
                go(*new)

    basis, val = np.zeros((0, 11)), np.zeros(0)
    for z in kind["Q"]:
        basis, val = add(basis, val, z, 1 / 6)
    print("  bound from the three Q alone: k_Y' >= %.5f" % (2 * val @ val),
          "| check: Y itself satisfies everything:", fails(yp) is None)
    try:
        go(basis, val)
        end = "search complete"
    except TimeoutError:
        end = "NOT complete: time limit"
    print("  ", end, "nodes", nodes[0], round(time.time() - t0), "s; least k_Y'",
          round(best[0] + 1e-6, 5), "" if best[1] is None else "new direction")
    if best[1] is not None:
        yb = best[1]
        ch = q @ (yb + c2 / 2) + (q @ (2 * co[0] + co[1])) / 3
        frac = np.abs(ch - np.round(ch)) > 1e-3
        print("   net", dict(net(yb @ p)), "| states with charge + triality/3 not an integer:",
              int(n[frac].sum()), "of", int(n.sum()), "| t.Y'", round(float(n @ q @ yb), 5),
              "| charged vectors", int((np.abs(v @ yb) > 1e-4).sum()))
        x = t3.lattice(r["lattice"])
        z = yb @ np.linalg.inv(x.b @ x.ch)
        assert np.abs(12 * z - np.round(12 * z)).max() < 1e-4
        print("   12 Y' on the basis of I (families or conjugates):", np.round(12 * z).astype(
            int).tolist())
        c = t3.content(q, n, (*co, yb + (2 * co[0] + co[1]) / 3 + c2 / 2), step=1)
        print("   content (l1, l2, lw, 6Y'): (number, conjugates)", dict(sorted(
            t3.exotics(c).items(), reverse=True)))
        forces(q, n, v, co, yb, (k3, k2))
    forces(q, n, v, co, y, (k3, k2))


def forces(q, n, v, co, y, lev):
    """Tree ratios, one-loop coefficients with everything massless, and the solution of
    1/alpha_i(M_Z) = k_i x + b_i l1/(2 pi) + b_i(low) l2/(2 pi), l1 = ln(M/M_x), l2 = ln(M_x/M_Z):
    all extra states at one mass M_x. Inputs at M_Z: 1/alpha = 127.95, sin^2 = 0.2312,
    alpha_3 = 0.118 (standard values, rounded)."""
    ky = 2 * y @ y
    b = [n @ (q @ co[0])**2 / 4 - 9, n @ (q @ co[2])**2 / 4 - 6,
         n @ (q @ y)**2 - 3 * (v @ y) @ (v @ y)]
    k = np.array([*lev, ky])
    print(f"   k_Y {ky:.5f}: tree sin^2 {lev[1] / (lev[1] + ky):.4f}, 1/alpha_3 : 1/alpha_2 : "
          f"1/alpha_Y = {lev[0]} : {lev[1]} : {ky:.4f}; b (3, 2, Y) {np.round(b, 3).tolist()}")
    a = np.array([1 / .118, 127.95 * .2312, 127.95 * .7688])
    for low, bl in (("SM", (-7, -19 / 6, 41 / 6)), ("MSSM", (-3, 1, 11))):
        x, l1, l2 = np.linalg.solve(np.array([k, np.array(b) / (2 * np.pi),
                                              np.array(bl) / (2 * np.pi)]).T, a)
        good = x > 0 and l1 >= 0 and l2 >= 0
        print(f"      below M_x the {low}: 1/alpha_s {x:.2f}, ln(M/M_x) {l1:.2f}, ln(M_x/M_Z) "
              f"{l2:.2f}", f"M {91.19 * np.exp(l1 + l2):.1e} GeV" if good else "NO solution")


if __name__ == "__main__":
    if sys.argv[1] == "table":
        table(sys.argv[2])
    else:
        hyper(sys.argv[2], *map(float, sys.argv[3:]))
