# ruff: noqa: E501, E741
r"""CORE-90: does a string we already have hold its six inner directions?  M51 and M1, class by class and at their stored points  (report core-hold.md, R12480 to R12499)

A class = all massless fields with one right part.  It opens a direction only if (a) some of its charges add to zero with positive weights and (b), when its right part is a free fermion (index 1, R8500),
the left commuting directions and the right plane have a rational null vector (R8501).  "Ours whole": only fields neutral under colour, weak force and hypercharge.
m51    : M51, the 17 classes: fields, closed sets, c = commuting directions with our forces whole, right level n, planes or lines opened by the null vectors
m1     : M1, the same for every sector with the CORRECT hypercharge 6 q.G.y (origin6_other_models.m1 left out the Gram matrix G); index of the sector; closed trios
mixed  : M1, the three- and four-field routes of its parent string that the exchange keeps (R9003), now with our charges
point1 : M1 at its stored vacuum of 35 values: is the trio on, does its size lie in the flat directions, and how far can it grow or shrink with D = 0 and F = 0 solved again
route51: M51: points with D = 0 (anomalous term included) and F = 0 where two orthogonal trios are on, so that a plane can open: field by field zero terms to six or seven fields
point51: M51 at its named point P: neutral states with a mass from W of three and four fields, and which of the fields that open a direction are among them
Run: PYTHONPATH=../../../src:. python core_hold.py m51 | m1 | mixed | point1 | point51 | route51        (each under a minute)
"""
import collections
import itertools
import json
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parents[1] / "data"
M1 = "551D40AD725A"
TRIOS = ((140, 142, 143), (186, 187, 189))


def data(name):
    return json.loads((DATA / name).read_text())


def null(c, n, kind):
    """inner directions opened by c commuting left directions of level 1 against a right plane of level n: largest null space of the form, by search over small integers
    trio: each left direction is a plane A2 (a^2 - a b + b^2); pair: each is a line (length squared 2)"""
    A2, r = np.array([[2, -1], [-1, 2]]), range(-2, 3)
    if not c:
        return 0
    B = np.kron(np.eye(c, dtype=int), A2 if kind == "trio" else [[2]])
    left = [(v, int(v @ B @ v)) for v in map(np.array, itertools.product(r, repeat=min(len(B), 4)))] if len(B) <= 4 else [(np.r_[v, np.zeros(len(B) - 4, int)], int(v @ B[:4, :4] @ v)) for v in map(np.array, itertools.product(r, repeat=4))]
    by = collections.defaultdict(list)
    for b in map(np.array, itertools.product(r, repeat=2)):
        by[int(n * b @ A2 @ b)].append(b)
    nul = [(v, b) for v, q in left if q for b in by.get(q, [])]
    if not nul:
        return 0
    v, b = nul[0]
    for v, b in nul[:200]:
        for w, d in nul:
            if v @ B @ w == n * b @ A2 @ d and np.linalg.matrix_rank(np.array([np.r_[v, b], np.r_[w, d]])) == 2:
                return 2
    return 1


def m51():
    from core_close import classes_of, closed, diagram
    from core_families import group
    from core_level2_best import reading
    from core_level2_orders import load
    from core_sizes import flat
    from core_two import triples
    T, _, M = load(data("core_families_h.json")[271])
    M.g, M.K = T.roots(), M.a
    A, B, w, _, _ = reading(T, M)
    ours, both = (np.vstack([np.reshape(x, (-1, M.P.shape[1])) for x in v]) for v in ((sum(A), sum(B), w), (*A, *B, w)))
    g1 = M.g[np.abs(M.g @ both.T).max(1) < 1e-5]
    print("M51:", group(M.g), len(M.P), "fields; hidden roots that commute with both copies of our forces:", len(g1))
    for v in classes_of(M):
        n = [i for i in v if np.abs(ours @ M.P[i]).max() < 1e-5]
        s = [i for i in n if np.abs(both @ M.P[i]).max() < 1e-5]
        name, lev = diagram(M, v)
        line = f"  sector {M.K[v[0]]}, right plane {name} level {lev}: {len(v)} fields, closed sets {closed(M.P[v])} | ours whole: {len(n)} neutral, {len(s)} under each copy, closed sets {closed(M.P[n]) if n else False}"
        if n and closed(M.P[n]):
            c, t = flat(g1, M.P[s]), triples(M.P[s])
            sums = [q for k in (2, 3) for q in itertools.combinations(s, k) if np.abs(M.P[list(q)].sum(0)).max() < 1e-5]
            kind = "trio" if t else "pair"
            line += f", c = {c}, {kind}s, opens {null(c, lev, kind)}; closed sets {len(sums)}: {sums[:12]}"
        print(line, flush=True)
    keep = [i for i in range(229, 268) if i not in (229, 235) and np.abs(both @ M.P[i]).max() < 1e-5]
    print("  the class of 231 without 229 and 235: c =", flat(g1, M.P[keep]), "opens", null(flat(g1, M.P[keep]), 2, "trio"))
    q = np.array([M.P[[229, 237, 263]], M.P[[232, 235, 259]]])
    print("  products between the charges of trios (229, 237, 263) and (232, 235, 259):", np.abs(q[0] @ q[1].T).max().round(6), "; charges left with both on:", M.P.shape[1] - np.linalg.matrix_rank(np.vstack(q), 1e-6) - (M.P.shape[1] - 22), "of 22")


def fields1():
    d = data(f"a2cubed_{M1}_fields.json")
    q, G = np.array([f["charge"] for f in d["fields"]]) / 432, np.array(d["gram"])
    y = np.array(d["6Y functional (6 q gram y / 432)"])
    lab = np.c_[2 * q @ G @ np.array(d["sm roots a, b, w"]).T / 432, 6 * q @ G @ y]
    assert np.abs(lab - lab.round()).max() < 1e-5
    return d, q, G, lab.round().astype(int), np.abs(q @ y) < 1e-9


def m1():
    from core_close import closed
    from origin7_growth import m1_sectors
    d, q, G, lab, wrong = fields1()
    f, sm = d["fields"], np.array(d["sm roots a, b, w"]) / 432
    n = len(f)
    print("M1: highest weights (colour, colour, weak, 6Y):", dict(collections.Counter(tuple(map(int, x)) for x in lab if min(x[:3]) >= 0)))
    old = wrong & ~lab[:, :3].any(1)
    zero = ~lab.any(1)
    print("  neutral under our forces:", int(zero.sum()), "; with the formula of origin6_other_models.m1:", int(old.sum()))
    ops = []
    for ch, links in data("chosen_551d_quartic.json")["generators"]:
        t = np.zeros((n, n), complex)
        for a, b, re, im in links:
            t[int(a), int(b)] = re + 1j * im
        if np.abs(np.array(ch) @ G @ sm.T).max() < 1e-6:
            ops.append(t)
    rng, idx, cl = np.random.default_rng(0), m1_sectors(), collections.defaultdict(list)

    def c(ix):
        best = 0
        for _ in range(3):
            x = np.zeros(n, complex)
            x[ix] = rng.normal(size=(len(ix), 2)) @ [1, 1j]
            s = np.linalg.svd(np.array([(q[:, k] * x)[ix] for k in range(22)] + [(t @ x)[ix] for t in ops]), compute_uv=False)
            best = max(best, int((s > 1e-8 * s[0]).sum()))
        return len(ix) - best
    for i, x in enumerate(f):
        cl[tuple(x["n"]), tuple(x["r"]), tuple(x["pr"]), max(tuple(x["ro"]), tuple(-z for z in x["ro"]))].append(i)
    left = 0
    for k, v in sorted(cl.items(), key=str):
        z = [i for i in v if zero[i]]
        if not z or not closed(q[z]):
            left += 1
            continue
        tr = [t for m in (2, 3) for t in itertools.combinations(z, m) if np.abs(q[list(t)].sum(0)).max() < 1e-9]
        print(f"  sector {k[0]}, index {idx[k[0]]}: {len(v)} fields, {len(z)} neutral, c = {c(z)}, closed sets {tr}, lengths squared {[round(float(q[i] @ G @ q[i]), 3) for i in tr[0]]}, moved by the exchange {any(k[3])}, roots that see them {int((np.abs(np.array(d['roots']) @ G @ q[list(tr[0])].T) > 1e-6).any(1).sum())}")
    print("  the other", left, "of", len(cl), "classes have no closed set with our forces whole (exact)")
    print("  a trio against a right plane of level 1 opens", null(1, 1, "trio"), "directions; rank left", np.linalg.matrix_rank(q, 1e-6) - 2, "= 20 - 4 (D = 6 with the exchange)")
    print("  sum of the 2 x 3 products between the two trios:", (q[list(TRIOS[0])] @ G @ q[list(TRIOS[1])].T).round(3).tolist())


def mixed():
    import a2cubed_lattices as al
    from origin12_parent import cycles, fields, triangles, verdict
    from origin12_parent import m1 as parent
    from origin12_signs import compare, stored
    d, q, G, lab, _ = fields1()
    m = next(m for m in data("a2cubed_wide.json")["models"] if m["key"] == M1)
    lat = list(al.cases().values())[int(m["case"])]
    b, S = parent(2)                                                    # the torsion that reproduces the stored fields (R9003)
    _, P, R, w, image, _ = fields(b, S)
    bad, st, open_ = compare(P, R, w, image, S, stored()[0], 1, False)
    assert bad == open_ == 0
    E = np.array([lat.euclid(x) for x in q])
    L, *_ = np.linalg.lstsq(E, lab.astype(float), rcond=None)
    assert np.abs(E @ L - lab).max() < 1e-8
    neu = np.abs((P + P @ S[:22, :22]) / 2 @ L).max(1) < 1e-5
    print("M1, routes of its parent string kept by the exchange, with all their fields neutral under our forces:")
    for nm, rays in (("three fields, a plane", triangles(P, w)), ("four fields that mix classes, a line", cycles(P, R))):
        for v, cs in verdict(rays, P, R, image).items():
            ok = [c for c in cs if all(st[i] for i in c)]
            print(f"  {nm}, {v}: kept {len(ok)}, neutral {sum(all(neu[list(c)]) for c in ok)}")


def point1():
    d, q, _, _, _ = fields1()
    v = data("m1_exact_vacuum.json")
    name = [f"{x['m']}.{x['h']}" for x in d["fields"]]
    on = [name.index(x) for x in v["names"]]
    k = v["check"]
    C = np.array(k["charges"], float) / k["charges (rows) times"]
    assert np.abs(C.T - q[on]).max() < 1e-9
    trace = np.array([float(Fraction(x)) for x in k["D: sum |v|^2 charge = -trace / (48 pi^2 times)"]]) / k["charges (rows) times"] / (48 * np.pi**2)
    terms = [(e, x, float(c[0]) + 1j * float(c[1]), ex) for e, x, c, ex in k["terms of F (equation, exponents, coefficient)"]]
    z0 = np.exp(np.array([complex(*x) for x in v["vevs"]]))                    # stored as logarithms
    ne = len(k["fields of the equations"])
    U, s, Vh = np.linalg.svd(C, full_matrices=False)
    r = int((s > 1e-9).sum())
    CC, tt = Vh[:r], (U[:, :r].T @ trace) / s[:r]
    sign = 1 if np.abs(CC @ np.abs(z0)**2 - tt).max() < np.abs(CC @ np.abs(z0)**2 + tt).max() else -1
    tt = sign * tt
    print("M1, 35 values: fields of the two trios that are on:", [[i in on for i in t] for t in TRIOS], "; degree of the terms of F", dict(sorted(collections.Counter(sum(p for _, p in x) for _, x, _, _ in terms).items())), "; exact", sum(t[3] for t in terms), "of", len(terms))

    def F(z, J=False, exact=False):
        f, j = np.zeros(ne, complex), np.zeros((ne, len(z)), complex)
        for e, x, c, ex in terms:
            if exact and not ex:
                continue
            t = c * np.prod([z[i]**p for i, p in x])
            f[e] += t
            for i, p in x:
                j[e, i] += p * t / z[i]
        return (f, j) if J else f
    print("  residue of F", f"{np.abs(F(z0)).max():.0e}", "of D", f"{np.abs(CC @ np.abs(z0)**2 - tt).max():.0e}")
    tri = [on.index(i) for i in TRIOS[1]]
    N = len(on)

    def real(j, z):
        return np.vstack([np.hstack([j.real, -j.imag]), np.hstack([j.imag, j.real]), 2 * np.hstack([CC * z.real, CC * z.imag])])

    def tangent(z, exact=False):
        J = real(F(z, True, exact)[1], z)
        J = J / np.maximum(np.linalg.norm(J, axis=1, keepdims=True), 1e-300)
        s, vh = np.linalg.svd(J)[1:]
        K = vh[int((s > 1e-9 * s[0]).sum()):]
        g = np.hstack([-CC * z.imag, CC * z.real])                         # phase rotations of the forces
        g = np.linalg.svd(g, full_matrices=False)[2]
        K = K - K @ g.T @ g
        s, vh = np.linalg.svd(K, full_matrices=False)[1:]
        return vh[s > 1e-6]
    X = np.abs(z0[tri])**2
    e = np.zeros(2 * N)
    for i in tri:
        e[i], e[N + i] = z0[i].real / abs(z0[i])**2, z0[i].imag / abs(z0[i])**2
    e /= np.linalg.norm(e)                                                  # all three |v|^2 grow by the same amount: D untouched
    for tag, ex in (("all stored terms", False), ("exact terms only", True)):
        K = tangent(z0, ex)
        print(f"  {tag}: flat real directions", len(K), "; part of the pure growth of the trio inside them", round(float(np.linalg.norm(K @ e)**2), 4))
    print("  sizes of the trio |v|^2", X.round(3).tolist(), "; largest value on", round(float(np.abs(z0).max()), 2))
    alone = [(k["fields of the equations"][a], [on[i] for i, _ in x], ex) for a, x, c, ex in terms if sum(i in tri for i, _ in x) and sum(p for _, p in x) <= 3]
    print("  terms of F to four fields in W with one of the trio:", len(alone), alone[:12])
    def long(z):
        """largest term of F with a drawn coefficient divided by the largest with an exact one"""
        v = [(t[3], abs(t[2] * np.prod([z[i]**p for i, p in t[1]]))) for t in terms]
        return round(float(max(x for e, x in v if not e) / max(x for e, x in v if e)), 2)

    def grow(z, ex, steps):
        """climb the product of the three sizes along the flat directions: predictor in the tangent space, corrector on F = D = 0; returns the path and the gradient left at the end"""
        path, h, g = [], .1, 0
        for n in range(steps):
            K = tangent(z, ex)
            e = np.zeros(2 * N)
            for i in tri:
                e[i], e[N + i] = 2 * z[i].real / abs(z[i])**2, 2 * z[i].imag / abs(z[i])**2
            g = K.T @ (K @ e)                                                # gradient of ln(X1 X2 X3) inside the flat directions
            size = float(np.linalg.norm(g))
            if n % 10 == 0:
                path.append((n, [round(float(x), 4) for x in 4 * np.pi**2 * np.abs(z[tri])**2], round(float(np.abs(z).max()), 2), f"gradient {size:.1e}", "flat", len(K), "long terms / exact", long(z)))
            if size < 1e-3:
                break
            old = float(np.log(np.abs(z[tri])**2).sum())
            while h > 1e-7:
                d = min(h * float(np.abs(z).max()), .3 / size) * g / size
                y = z + d[:N] + 1j * d[N:]
                for _ in range(12):
                    f, j = F(y, True, ex)
                    r = np.r_[f.real, f.imag, CC @ np.abs(y)**2 - tt]
                    if np.abs(r).max() < 1e-13:
                        break
                    u = np.linalg.lstsq(real(j, y), -r, rcond=1e-11)[0]
                    y = y + u[:N] + 1j * u[N:]
                if np.abs(r).max() < 1e-11 and np.log(np.abs(y[tri])**2).sum() > old:
                    z, h = y, min(1.5 * h, .1)
                    break
                h /= 3
            else:
                break
        path.append((n, [round(float(x), 4) for x in 4 * np.pi**2 * np.abs(z[tri])**2], round(float(np.abs(z).max()), 2), f"gradient {size:.1e}", f"step {h:.0e}"))
        return z, path
    print("  X = 4 pi^2 |v|^2, the unit of core-stop; (step, three X, largest value on, gradient of ln X1 X2 X3 along the flat directions, largest drawn term over largest exact one)")
    z, path = grow(z0, False, 150)
    print("  all stored terms, growing:", *path, sep="\n     ")


def point51():
    from core_m51_model import Model
    from core_m51_vacuum import Flat
    m, P = Model(), data("core_m51_point.json")["P"]
    W = {t: float(s) for t, s in zip(map(tuple, m.Z.cu.tolist()), m.Z.sign, strict=True) if set(t) <= set(m.zero)}
    W4 = {t: m.four(t) for t in m.products(m.zero, 4)}
    print("M51 at P: W of three neutral fields", sorted(W), "; of four", {t: round(float(abs(x)), 2) for t, x in W4.items()})
    six = [t for n in (5, 6) for t in m.products(m.zero, n)]
    for a in (229, 235):
        s = [t for t in six if a in t]
        two = [t for t in s if sum(x in P["off"] for x in t) == 2]
        print(f"  terms of five and six fields allowed with {a}: {len(s)}; with one other field that is off (they would give both a mass):", two)
    z = np.zeros(len(m.lab), complex)
    for i, x in P["values"].items():
        z[int(i)] = complex(*x)
    H = Flat(m, P["off"], W | {t: .03 * x for t, x in W4.items()}).hess(z[m.zero])
    s, vh = np.linalg.svd(H)[1:]
    K = vh[int((s > 1e-7).sum()):]
    print("  neutral states with a mass from three and four fields:", len(m.zero) - len(K), "of", len(m.zero))
    for n, t in {"pair": (344, 355), "trio 1": (229, 237, 263), "trio 2": (232, 235, 259), "a trio of 231": (231, 238, 257)}.items():
        print("    ", n, {i: ("on" if abs(z[i]) > 1e-9 else "off", "part without mass", round(float((np.abs(K[:, m.zero.index(i)])**2).sum()), 3)) for i in t})


def route51():
    from core_m51_model import Model
    from core_m51_vacuum import Flat
    m, off0 = Model(), data("core_m51_point.json")["P"]["off"]
    a, b = list(range(238, 248)), list(range(248, 258))
    W = {n: m.products(m.zero, n) for n in (3, 4, 5, 6)}
    for tag, off, need in (("trio (229, 237, 263) and a trio of 231", [x for x in off0 if x != 229] + [232], (229, 237, 263)), ("trio (232, 235, 259) and a trio of 231", [x for x in off0 if x != 235] + [237], (232, 235, 259))):
        z, V = Flat(m, off, {}, need=[*[[x] for x in need], [231], a, b]).solve(tries=3)
        on = {i for i in m.zero if abs(z[i]) > 1e-6}
        F = {n: [t for t in w if sum(x not in on for x in t) < 2] for n, w in W.items()}
        ours = set(need) | {231, *a, *b}
        H = [t for w in W.values() for t in w if sum(x not in on for x in t) == 2 and ours & on & set(t)]
        print(f"M51, {tag}: D residue {V:.0e}, broken and left", m.Z.broken(z), "; off", sorted(off), "; sizes", {i: round(float(abs(z[i])**2), 2) for i in (*need, 231)}, "; terms of F by number of fields", {n: len(t) for n, t in F.items()}, [t for w in F.values() for t in w][:6], "; terms where a field of the route only gives mass to two others:", len(H), flush=True)


if __name__ == "__main__":
    globals()[sys.argv[1]]()
