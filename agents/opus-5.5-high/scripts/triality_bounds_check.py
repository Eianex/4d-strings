# ruff: noqa: E501
"""One set of triality-bounds evaluated with numbers: a complete matching is only necessary for a full rank.

1 D = 0 for every generator (Cartan part with exact fractions; root parts and unbroken algebra with the matrices of all three hidden factors, also the roots that carry hypercharge) and the discrete group left.
2 every monomial of the vevs that are on, up to K, summed with random hidden-invariant coefficients: mass matrices and Yukawas by order. Vevs of the D-flat point in 1/sqrt(alpha') (Fayet-Iliopoulos term
  Tr q / 48 pi^2), random phases; SCALE multiplies them all to see the dependence (D = 0 fixes it at 1).
3 light fields = null spaces up to the pairs asked; H_u is the single field of the top; H_d = the L that mu pairs with it. Singular values of masses and Yukawas; a broken vector eats one e pair (the
  mass of the lightest one is not counted).
4 first orders of Q L d, L L e, L H_u, L H_u N on the set, and the matching of the neutral mass matrix W''.
5 orders of the pair masses for the forces: differences of the cheapest matchings of 1, 2, 3... pairs; one e pair per broken e-type vector is eaten.
Run: python FILE DEFS.json a2cubed_wide.json CLASSES.json TERMS.json OUT.json K SET(comma list) [T]      (T: smallest |v|^2 asked, units 1/(48 pi^2 alpha'); the published solver asks 1)
"""

import itertools
import json
import sys
import time
from types import SimpleNamespace as Ns

import a2cubed_check_models as cm
import a2cubed_proton_vacuum as pv
import numpy as np
import protected_two_fzero as fz
import triality_bounds_exact as tb
import triality_bounds_terms as tt
from scipy.optimize import linear_sum_assignment

FI = 48 * np.pi**2


def algebra(g, v):
    """(largest |D| of a root over |Tr q|, unbroken Cartan, unbroken root combinations) for vevs v {component: number}; every component of the spectrum is kept, neutral or not."""
    f, n = g.f, len(g.comp)
    every = Ns(f=f, s=list(range(n)), comp=g.comp)
    ops = pv.hidden_action(every)
    x = np.zeros(n, complex)
    for i, z in v.items():
        x[i] = z
    q = np.array([f.mult[a]["high"][h] for a, h in g.comp], float)
    size = np.sqrt((np.abs(x) ** 2).sum())
    d = max(abs(x.conj() @ m @ x) for m in ops) / size**2
    cart = np.linalg.matrix_rank(q[list(v)], tol=1e-6)
    gen = np.array([z for m in ops for z in (m @ x, m.T @ x)]) / size
    neutral = [k for k, z in enumerate(gen) if np.abs(z).max() > 1e-12]
    return float(d), int(np.linalg.matrix_rank(np.asarray(f.lat.I, float), tol=1e-6)) - int(cart), len(gen) - int(np.linalg.matrix_rank(gen, tol=1e-8)), len(gen), len(neutral)


def full(t, m, ids, kmax, v):
    """[sum of the monomials with k vevs, k = 0..K]."""
    f, comp = m.f, m.g.comp
    c = [comp[i] for i in ids]
    base, hs, q = tuple(a for a, _ in c), tuple(h for _, h in c), None
    out = np.zeros(kmax + 1, complex)
    if not m.ok(*ids):
        return out
    if len(ids) == 2:
        q = [f.mult[c[0][0]]["high"][c[0][1]], f.mult[c[1][0]]["low"][c[1][1]]]
        goal = -(q[0] + q[1])
    else:
        p = sum(f.mult[a]["perp"][h] for a, h in c)
        if (p % 6).any():
            return out
        goal = -(p // 6)
    for k in range(kmax + 1):
        for z in tt.split(t.v.st, base, goal, k):
            if z or q is not None or t.v.st.sm_n(base, hs):
                out[k] += t.v.term(base, hs, z, q) * np.prod(v[list(z)])
    return out


def main(defs, wide, classes, terms, out, kmax, names, sizes="least"):
    fz.watch(118)
    r, kmax, t0 = json.load(open(terms, encoding="utf8")), int(kmax), time.time()
    m = tt.setup(defs, wide, classes, r["key"], r["class"])
    g, idx = m.g, {}
    for i in range(len(g.comp)):
        idx[m.name(i)] = i
    on = sorted(idx[x] for x in names.split(","))
    s = [g.s.index(i) for i in on]
    if sizes != "least":
        plain = pv.linprog
        pv.linprog = lambda *a, **k: plain(*a, **k | {"bounds": [*k["bounds"][:-1], (0, float(sizes))]})
    x2 = pv.exact(g, s)
    size = np.sqrt(np.array([float(z) for z in x2]) / FI)
    rng = np.random.default_rng(7300)
    v = size * np.exp(2j * np.pi * rng.random(len(on)))
    roots = {tuple(z.tolist()) for z in m.f.roots}
    q = [m.f.mult[g.comp[i][0]]["high"][g.comp[i][1]] for i in on]
    joined = [(m.name(on[a]), m.name(on[b])) for a, b in itertools.combinations(range(len(on)), 2) if g.comp[on[a]][0] == g.comp[on[b]][0] and tuple((q[a] - q[b]).tolist()) in roots]
    d, cart, left, gens, _ = algebra(g, dict(zip(on, v, strict=True)))
    kept = pv.kept(g, s)
    res = {"key": r["key"], "class": r["class"], "set": [m.name(i) for i in on], "|v|^2, units 1/(48 pi^2 alpha')": [str(z) for z in x2], "|v| in 1/sqrt(alpha')": [round(float(z), 3) for z in size],
           "Cartan D = 0": "exact fractions", "pairs of vevs joined by a root in one multiplet": joined, "largest root D / sum |v|^2": d, "Cartan left (4 = Standard Model)": cart,
           "root combinations left, of": [left, gens], "discrete group left": [int(n) for _, n in kept], "same symmetry as the class": all(sum(int(a) * int(b) for a, b in zip(g.co[i], r["chi"][0][0], strict=True)) % 3 == 0 for i in on)}
    print(json.dumps(res), f"{time.time() - t0:.0f} s {cm.memory():.0f} MB", flush=True)
    m.vev = on
    t = tt.Orders(m)
    t.v.v[:] = 1
    ty = r["types"]
    n = lambda k: [idx[x] for x in ty[k]]  # noqa: E731
    mat = {}
    for a, b in (("Qb", "Q"), ("ub", "u"), ("db", "d"), ("eb", "e"), ("Hu", "L")):
        mat[b] = np.array([[full(t, m, (i, j), kmax, v) for j in n(b)] for i in n(a)])
    print("masses", f"{time.time() - t0:.0f} s {cm.memory():.0f} MB", flush=True)
    top = tb.Problem(terms).tops[0]
    res["orders of the masses"] = {k: orders(np.delete(z, ty["Hu"].index(top[2]), 0) if k == "L" else z) for k, z in mat.items()}
    h, hd = idx[top[2]], [idx[x] for x in r["Hd"]]
    mat["up"] = np.array([[full(t, m, (i, j, h), kmax, v) for j in n("u")] for i in n("Q")])
    mat["down"] = np.array([[[full(t, m, (i, j, k), kmax, v) for k in hd] for j in n("d")] for i in n("Q")])
    lep = np.zeros((len(hd), len(n("e")), len(hd), kmax + 1), complex)
    for (a, i), (c, k) in itertools.combinations(enumerate(hd), 2):
        for b, j in enumerate(n("e")):
            lep[a, b, c] = full(t, m, (i, j, k), kmax, v)
            lep[c, b, a] = -lep[a, b, c]
    mat["lepton"] = lep
    print("Yukawas", f"{time.time() - t0:.0f} s {cm.memory():.0f} MB", flush=True)
    np.savez_compressed(out.replace(".json", ".npz"), **mat, size=size)
    res["numbers"] = numbers(mat, r, top, 1.0)
    res["numbers, all vevs times 1.5"] = numbers(mat, r, top, 1.5)
    res["numbers, all vevs times 2"] = numbers(mat, r, top, 2.0)
    mask = sum(1 << r["vevs"].index(m.name(i)) for i in on)
    res["F equations with terms on (W to degree 8, 9, 10)"] = {k: [sum(any(z & mask == z for z in e) for e in tb.equations(r["W"], k)), tb.lone(tb.equations(r["W"], k), mask)] for k in (8, 9, 10)}
    pairs = {}
    for c in r["W"]:
        k = {int(i): z for i, z in c.items()}
        for a, b in itertools.combinations_with_replacement(k, 2):
            if a == b and k[a] < 2:
                continue
            rest = dict(k)
            rest[a] -= 1
            rest[b] -= 1
            if all(mask >> i & 1 for i, z in rest.items() if z):
                pairs[a, b] = min(pairs.get((a, b), 99), sum(k.values()) - 2)
    live = {}
    for a, b in pairs:
        live.setdefault(a, []).append(b)
        live.setdefault(b, []).append(a)
    res["neutral invariant fields; largest rank of W''"] = [len(r["vevs"]), tb.matching(live, range(len(r["vevs"])), set(range(len(r["vevs"]))))]
    low = {}
    for i in hd:
        for a in r["vevs"]:
            z = np.abs(full(t, m, (i, h, idx[a]), 7, np.ones(len(on))))
            if z.any():
                k = int(np.flatnonzero(z > 1e-12)[0]) if (z > 1e-12).any() else None
                low.setdefault(m.name(i), {})[a] = k
    res["first order of L H_u N, by L"] = {a: dict(sorted(z.items(), key=lambda y: y[1])[:5]) for a, z in low.items()}
    res["labels"] = [{"field": m.name(i), "sector": str(z["g"]), "6 r_B": str(z["rB"]), "P_R": str(z["PR"]), "charge": [int(x) for x in z["high"][g.comp[i][1]]], "|v|^2": str(y)} for i, y in zip(on, x2, strict=True) for z in [m.f.mult[g.comp[i][0]]]]
    res["light fields"] = {"H_u": {"field": top[2], "charge": [int(x) for x in m.f.mult[g.comp[h][0]]["high"][g.comp[h][1]]]}, "top": top[:2]}
    json.dump(res, open(out, "w", encoding="utf8", newline="\n"), indent=1)
    print(json.dumps({k: z for k, z in res.items() if k not in ("set", "labels")}, indent=1), f"{time.time() - t0:.0f} s {cm.memory():.0f} MB", flush=True)


def orders(a):
    """Orders of the pair masses: cost of the cheapest matching of k pairs minus that of k - 1."""
    low = np.array([[next((k for k, z in enumerate(x) if abs(z) > 1e-30), 99) for x in row] for row in a])
    cost, n = [0], min(low.shape)
    for k in range(1, n + 1):  # k real pairs; the other rows and columns go to free dummies
        big = np.full((low.shape[0] + low.shape[1] - k,) * 2, 0)
        big[: low.shape[0], : low.shape[1]] = low
        big[low.shape[0] :, low.shape[1] :] = 10**6
        i, j = linear_sum_assignment(big)
        cost.append(int(big[i, j].sum()))
    return [b - a for a, b in itertools.pairwise(cost)]


def null(a, k):
    """Orthonormal basis (columns) of the k directions of least mass, columns of a; and all singular values."""
    _, s, vh = np.linalg.svd(a)
    return vh[len(vh) - k :].conj().T, s


def numbers(mat, r, top, scale):
    at = lambda x: (x * scale ** np.arange(x.shape[-1])).sum(-1)  # noqa: E731
    ty, out = r["types"], {}
    low = lambda x: [int(np.flatnonzero(np.abs(z) > 1e-30)[0]) if (np.abs(z) > 1e-30).any() else None for z in x.reshape(-1, x.shape[-1])]  # noqa: E731
    lt = {}
    for t in ("Q", "u", "d", "e"):
        lt[t], s = null(at(mat[t]), 3)
        out[f"masses {t}"] = [float(f"{z:.1e}") for z in s]
    ml, h = at(mat["L"]), ty["Hu"].index(top[2])
    pos = [ty["L"].index(x) for x in r["Hd"]]
    other = np.delete(ml, h, 0)
    lb, s = null(other, len(ty["L"]) - len(ty["Hu"]) + 1)
    out["masses L (without the light H_u)"] = [float(f"{z:.1e}") for z in s]
    mu = ml[h] @ lb
    out["mu"] = float(f"{np.linalg.norm(mu):.1e}")
    out["mu, first order with each L"] = dict(zip(r["Hd"], low(mat["L"][h][pos]), strict=True))
    hd = mu.conj() / np.linalg.norm(mu) if np.linalg.norm(mu) > 1e-30 else np.random.default_rng(1).normal(size=lb.shape[1])
    hd = hd / np.linalg.norm(hd)
    u, _, _ = np.linalg.svd(hd[:, None])
    li = lb @ u[:, 1:]
    d_, l_ = (lb @ hd)[pos], li[pos]
    out["weight of the light L and H_d in the fields of their charge"] = round(float((np.abs(lb[pos]) ** 2).sum() / lb.shape[1]), 6)
    y = {"up": lt["Q"].T @ at(mat["up"]) @ lt["u"], "down": lt["Q"].T @ (at(mat["down"]) @ d_) @ lt["d"], "lepton": l_.T @ (at(mat["lepton"]) @ d_) @ lt["e"]}
    for k, z in y.items():
        out[f"Yukawa {k}"] = [float(f"{x:.1e}") for x in np.linalg.svd(z, compute_uv=False)]
    qld = np.einsum("ijk,ia,jb,kc->abc", at(mat["down"]), lt["Q"], lt["d"], l_)
    lle = np.einsum("ijk,ia,jb,kc->abc", at(mat["lepton"]), l_, lt["e"], l_)
    out["largest Q L d; L L e"] = [float(f"{np.abs(z).max():.1e}") for z in (qld, lle)]
    return out


if __name__ == "__main__":
    main(*sys.argv[1:])
