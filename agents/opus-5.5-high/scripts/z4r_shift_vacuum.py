# ruff: noqa: E501, E741
r"""Second round of cheap tests, for the strings with the clean symmetry whose forces can meet  (task z4r-shift, step 5)

For every symmetry element: neutral fields of class 0 (a pair exchanged by the half turn counts as one field with equal values) are switched on so that D = 0 holds for all Cartan charges, Fayet-Iliopoulos term included, and
 - one hidden SU(3) stays whole (odd Coxeter number: it may form a condensate with W -> -W), or nothing is asked;
 - U(1)s left;   - balance: free class-0 values minus F conditions of class-2 fields, broken gauge directions discounted (negative: F = 0 is not solvable for generic coefficients);
 - rank of the cubic masses of the extra pairs, and the forces with those pairs heavy (mass = size x string scale) and the rest free;
 - doublets H_u, H_d of class 0 left light by the cubic masses, and the rank of the cubic up couplings with them;   - Majorana masses;
 - one more unbroken parity P (an element of order 2 of the hidden torus): with only its even fields on, the conditions of the odd class-2 fields hold by themselves; the largest balance of the even part is given.
Run: python FILE CLASSES.json EXE OUT.json turn|pure ROW ...
"""
import itertools
import json
import sys
from collections import Counter, defaultdict

import a2cubed_lattices as al
import numpy as np
import target_symmetry_flip as ts
import z4r_shift_classes as zs
import z4r_shift_hit as hit
from forces_filter_rule import MS, X, bare, index, normals, top
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
from z4r_build_classes import Rows

zp = zs.zp
SIZE = (1., .1, .01)
ONLY = False                                                                  # quick look: SU(3) and the first elements only


def flat(q, t):
    """Largest support of x >= 0 with sum x q = -t."""
    r = linprog(np.zeros(len(q)), A_eq=q.T, b_eq=-t, bounds=(0, 1e5), method="highs")
    if r.status:
        return None
    # one LP: maximise sum of y with y <= x, y <= 1
    n = len(q)
    A = np.c_[q.T, np.zeros((q.shape[1], n))]
    r = linprog(np.r_[np.zeros(n), -np.ones(n)], A_eq=A, b_eq=-t, A_ub=np.c_[-np.eye(n), np.eye(n)], b_ub=np.zeros(n), bounds=[(0, 1e5)] * n + [(0, 1)] * n, method="highs")
    return r.x[:n] > 1e-6


def meet(light, heavy, kY, size, err=.5):
    """{m_S: range of x} with the pairs `heavy` at size x string scale or above and `light` free from m_S up."""
    V = {k: np.array(index(*k), float) for k in {*light, *heavy}}
    C, out = normals(np.array(list(V.values()))), {}
    box = err * np.abs(C).sum(1)
    pos = {k: np.maximum(v @ C.T, 0) for k, v in V.items()}

    def ok(x, ms):
        T = np.log(top(x) / ms) / 2 / np.pi
        Th = min(np.log(1 / size) / 2 / np.pi, T)
        s = sum(n * T * pos[k] for k, n in light.items()) + sum(n * Th * pos[k] for k, n in heavy.items())
        return ((bare(x, ms) - x * np.array([kY, 1, 1])) @ C.T <= s + box + 1e-9).all()
    for ms in (3e3, *MS):
        g = [x for x in X if ok(x, ms)]
        out[f"{ms:.0e}"] = [float(g[0]), float(g[-1])] if g else None
    good = [m for m in np.arange(3.5, 13.01, .1) if any(ok(x, 10**m) for x in X[::4])]
    out["largest m_S"] = float(10**max(good)) if good else None
    return out


def su3s(alg, hid):
    """Unbroken groups asked for: every SU(3) inside a hidden A_n, and hidden groups that are whole with odd Coxeter number."""
    out = [("nothing asked", None)]
    for k in hid:
        n, _, R = alg[k][0], alg[k][1], np.array(alg[k][2])
        R = np.vstack([R, -R])
        R = np.unique(np.round(R, 6), axis=0)
        L = (R[0] @ R[0])
        seen = set()
        if n[0] == "A" and int(n[1:]) >= 2:
            for a, b in itertools.combinations(range(len(R)), 2):
                if abs(R[a] @ R[b] + L / 2) < 1e-5:
                    s = [i for i in range(len(R)) if np.linalg.matrix_rank(np.vstack([R[a], R[b], R[i]]), 1e-5) == 2]
                    if tuple(s) not in seen:
                        seen.add(tuple(s))
                        out.append((f"SU(3) in {n}_{alg[k][1]}", R[s]))
        if n[0] == "A" and int(n[1:]) >= 4 and int(n[1:]) % 2 == 0:
            out.append((f"{n} whole", R))
    return out


def rootclass(rho, img, q, cls, neutral, qi):
    """Class (0 or 2) of the gauge boson rho fixed by the half turn, from two fields of one multiplet; None if unknown."""
    c = Counter()
    for i in neutral:
        if img[i] != i:
            continue
        for j in qi.get(tuple(np.round(q[i] + rho, 4) + 0.), ()):
            if img[j] == j:
                c[(cls[j] - cls[i]) % 4] += 1
    return c.most_common(1)[0][0] if c else None


def parity(q0, q, img, n0, n2, tr, B, rk, trace, roots, most=17):
    """Elements P of order 2 of the hidden torus, invariant under the half turn: balance of the even fields, D = 0 and the same rank of broken charges required."""
    o = [*n0, *n2]
    b = al.lattice_basis(np.vstack([q0[list(x)] for x in o])).astype(float)
    pin = np.linalg.pinv(b)
    c = np.round(q0[[x[0] for x in o]] @ pin).astype(np.int64)
    d = np.round((q0[[x[0] for x in o]] - q0[img[[x[0] for x in o]]]) @ pin).astype(np.int64)
    rr = np.round(np.array([np.linalg.lstsq(q.T, x[0], rcond=1e-9)[0] @ q0 for x in roots]) @ pin, 3) if roots else np.zeros((0, len(b)))
    K = zs.zc.solve2(d % 2, len(b))
    n = len(K)
    x = np.arange(2**n) if n <= most else np.random.default_rng(5).integers(0, 2**n, 2**most)
    K = (((x[:, None] >> np.arange(n)) & 1) @ K % 2).astype(np.int64)
    even = (K @ c.T) % 2 == 0
    sg = np.array([1] * len(n0) + [-1] * len(n2))
    bal = even @ sg - round(trace)
    if len(rr):
        w = (K @ rr.T) % 2
        bal = bal - (np.abs(w) < 1e-6) @ np.array([1 if x[1] == 0 else -1 for x in roots])
    best, good = None, 0
    for i in np.argsort(-bal, kind="stable")[:300]:
        if bal[i] < 0 and best is not None:
            break
        e = [x for x, z in zip(n0, even[i], strict=False) if z]
        if not e or np.linalg.matrix_rank(q[[j for x in e for j in x]], 1e-6) < rk:
            continue
        m = flat(np.array([q[list(x)].sum(0) for x in e]) @ B.T, tr)
        if m is None or np.linalg.matrix_rank(q[[j for x, z in zip(e, m, strict=True) if z for j in x]], 1e-6) < rk:
            continue
        good += bal[i] >= 0
        if best is None:
            best = [int(bal[i]), len(e), int(even[i][len(n0):].sum()), int(m.sum()), [list(x) for x, z in zip(e, m, strict=True) if z]]
        if good > 20:
            break
    return [best, int(good), n]


def study(r, exe, cap=4096):
    lat, h, s = zp.lats()[r["case"]], np.array(r["h"]) / 144, np.array(r["s432"]) / 432
    fl = zs.load(lat, h, s, r["kappa"], r["c"], r["w"], r["Y"])
    import z4r_rest_action as ra
    keep, old = {}, ra.checks

    def spy(amp, *a, **k):
        keep["amp"] = amp
        return old(amp, *a, **k)
    ra.checks = spy
    acts = zs.unique(zp.actions(fl, r["case"], h, want=zs.HALF, s=s)[0])
    ra.checks = old
    c3 = {}
    for t in zs.ru.cubic(fl):
        try:
            z = complex(keep["amp"].cubic(t))
        except AssertionError:
            continue
        if abs(z) > 1e-6:
            c3[tuple(sorted(t))] = abs(z)
    q0 = np.array([f.charge for f in fl.f], dtype=np.int64)
    q = lat.euclid(q0 / 432)
    basis = al.lattice_basis(q0)
    print("     fields", len(fl.f), "cubic couplings", len(c3), "basis", basis.shape, flush=True)
    lab, alg = [f.lab for f in fl.f], fl.alg
    hid = [k for k in range(len(alg)) if k not in (r["c"], r["w"])]
    neutral = [i for i, l in enumerate(lab) if l == (0, 0, 0, 0)]
    _, d, vt = np.linalg.svd(lat.euclid(lat.I), full_matrices=False)
    B = vt[d > 1e-9]
    tr, groups = q.sum(0) @ B.T, su3s(alg, hid)
    qi = defaultdict(list)
    for i in neutral:
        qi[tuple(np.round(q[i], 4) + 0.)].append(i)
    best = {}
    for a in acts:
        H = Rows(fl, a)
        if H.note:
            continue
        H.S.pop(("2", 0.), None)
        el = hit.elements(H, exe, ts.TARGET, cap)
        if not len(el):
            continue
        img = np.array(a["image"])
        for v in el:
            c = hit.by_field(H, v, len(lab))
            cls = [x[0] if len(x) == 1 else None for x in c]
            orb = [(i,) if j < 0 else (i, j) for (i, j, *_) in H.rows]
            N = {k: [o for o in orb if lab[o[0]] == (0, 0, 0, 0) and any(abs((y - k + 2) % 4 - 2) < 1e-9 for y in c[o[0]])] for k in range(4)}
            for name, R in groups:
                free = lambda o: R is None or np.abs(q[list(o)] @ R.T).max() < 1e-6   # noqa: E731, B023
                n0, n2 = [o for o in N[0] if free(o)], [o for o in N[2] if free(o)]
                if not n0 or (ONLY and (R is None or sum("all values on" in x for x in best.values()) > 5)):
                    continue
                key = (a["kind"], name, None if R is None else R.tobytes(), tuple(n0), tuple(n2), tuple(N[1]))
                if key in best:
                    best[key]["elements"] += 1
                    continue
                m = flat(np.array([q[list(o)].sum(0) for o in n0]) @ B.T, tr)
                if m is None:
                    best[key] = {"elements": 1, "half turn": a["kind"], "group": name, "D": False}
                    continue
                on = [o for o, z in zip(n0, m, strict=True) if z]
                S = sorted({i for o in on for i in o})
                rk = int(np.linalg.matrix_rank(q[S], 1e-6))
                hidden_left = []
                for k in hid:
                    Rk = np.array(alg[k][2])
                    w = Rk[np.abs(Rk @ q[S].T).max(1) < 1e-6]
                    if len(w):
                        hidden_left.append([f"{alg[k][0]}_{alg[k][1]}", int(np.linalg.matrix_rank(w, 1e-6)), 2 * len(w)])
                left = len(B) - 4 - rk - sum(x[1] for x in hidden_left)
                trace = float(np.trace(np.linalg.pinv(q[S], 1e-8) @ q[img[S]]))
                rt, unknown, roots = 0, 0, []
                for k in hid:
                    for rho in np.vstack([alg[k][2], -np.array(alg[k][2])]):
                        if np.abs(rho @ q[S].T).max() < 1e-6:
                            continue
                        # fixed by the half turn?  act on the span of all charges
                        co = np.linalg.lstsq(q.T, rho, rcond=1e-9)[0]
                        if np.abs(co @ q[img] - rho).max() > 1e-5:
                            continue
                        x = rootclass(rho, img, q, cls, neutral, qi)
                        roots.append((rho, x))
                        if x in (0, 2):
                            rt += 1 if x == 0 else -1
                        else:
                            unknown += 1
                rec = {"elements": 1, "half turn": a["kind"], "group": name, "D": True, "on": len(on), "class 0, class 2 fields": [len(n0), len(n2)], "hidden left [group, rank, roots]": hidden_left, "U(1) left": left,
                       "balance": round(len(n0) - len(n2) - trace - rt, 3), "gauge bosons of unknown class": unknown}
                if left == 0 and R is not None and len(n0) - len(n2) - trace - rt > -5 and sum("best even" in str(x) for x in best.values()) < 40 and not ONLY:
                    rec["best even part under one more parity [balance, class-0 fields, class-2 fields, values on, parities with balance >= 0]"] = parity(q0, q, img, n0, n2, tr, B, rk, trace, [(rho, x) for rho, x in roots if x is not None])
                best[key] = rec | masses(fl, r, lab, c, S, c3, N, q)
                pb = next((x[0] for k, x in rec.items() if k.startswith("best even")), None)
                if left == 0 and R is not None and (pb and pb[0] >= 0 or -trace - rt + len(n0) - len(n2) > -3 or ONLY):
                    for nm, ids in (("all values on", S), ("only the even ones", sorted({i for x in pb[4] for i in x}) if pb else None)):
                        if ids:
                            best[key][nm] = {"fields on": ids} | masses(fl, r, lab, c, ids, c3, N, q) | allowed(q0, lab, c, ids, N, q, R)
    return sorted(best.values(), key=lambda x: (not x["D"], x["group"] == "nothing asked", x.get("U(1) left", 99), -x.get("balance", 0)))


def allowed(q0, lab, c, S, N, q, R):
    """Masses and couplings that gauge charges and classes allow with any number of values: the charge must lie in the lattice of the fields that are on (necessary; sector rules left out)."""
    b = al.lattice_basis(q0[S]).astype(float)
    pin = np.linalg.pinv(b)
    has = lambda i, x: any(abs((y - x + 2) % 4 - 2) < 1e-9 for y in c[i])      # noqa: E731

    def inside(v):
        x = np.round(v @ pin)
        return np.abs(x @ b - v).max() < 1e-3

    def cl(*i):                                                                # some combination of classes adds up to 2
        return any(abs((sum(x) - 2 + 2) % 4 - 2) < 1e-9 for x in itertools.product(*(c[j] for j in i)))
    st = defaultdict(list)
    for i, l in enumerate(lab):
        st[l].append(i)

    def rank(I, J):
        m = np.array([[cl(i, j) and inside(q0[i] + q0[j]) for j in J] for i in I], int).reshape(len(I), len(J))
        return int((maximum_bipartite_matching(csr_matrix(m)) >= 0).sum()) if m.any() else 0
    out = {}
    for nm, l in (("d", (0, 1, 0, -2)), ("H", (0, 0, 1, 3)), ("triplets of Y = 1/6", (0, 1, 0, 1)), ("singlets of charge 1/2", (0, 0, 0, 3))):
        I, J = st[l], st[tuple(-x for x in l)]
        out[nm] = [len(I), len(J), rank(I, J)]
    I = st[0, 0, 1, 0]
    out["doublets of Y = 0"] = [len(I), rank(I, st[0, 0, -1, 0])]
    nu = sorted({i for o in N[1] for i in o})
    out["neutrinos"] = [len(nu), rank(nu, nu)]
    hu, hd = [i for i in st[0, 0, -1, 3] if has(i, 0)], [i for i in st[0, 0, -1, -3] if has(i, 0)]

    def yuk(A, B, H):
        return [["".join(str(int(cl(a, b, h) and inside(q0[a] + q0[b] + q0[h]))) for h in H) for b in B] for a in A]
    f1 = lambda l: [i for i in st[l] if has(i, 1)]                             # noqa: E731
    Q = f1((0, 1, 1, 1))
    out["up couplings, row = Q, column = u, one digit for each H_u of class 0"] = yuk(Q, f1((0, -1, 0, -4)), hu)
    out["down couplings, column = d of class 1/4, one digit for each H_d of class 0"] = yuk(Q, f1((0, -1, 0, 2)), hd)
    L = [i for i in st[0, 0, 1, -3] if has(i, 1)]
    out["lepton couplings, row = L, column = e"] = yuk(L, f1((0, 0, 0, 6)), hd)
    # colourless states without weak charge by representation of the hidden SU(3) that stays: {(6 Y, rep): [states, classes]} and pairs with an allowed mass
    a = R[0]
    e = next(x for x in R if abs(x @ a + a @ a / 2) < 1e-5)
    three = np.array([2 * a + e, -a + e, -a - 2 * e]) / 3
    P = np.linalg.pinv(np.vstack([a, e])) @ np.vstack([a, e])
    rep = {}
    for i in range(len(lab)):
        w = q[i] @ P
        rep[i] = "1" if np.abs(w).max() < 1e-5 else "3" if np.abs(three - w).max(1).min() < 1e-5 else "3b" if np.abs(three + w).max(1).min() < 1e-5 else "8+"
    G = defaultdict(list)
    for i, l in enumerate(lab):
        if l[:3] == (0, 0, 0):
            G[l[3], rep[i]].append(i)
    out["colourless singlets by (6 Y, hidden SU(3)): states, by class; allowed masses with the conjugate"] = {
        str(k): [len(v), dict(Counter(str(c[i]) for i in v)), rank(v, G.get((-k[0], {"3": "3b", "3b": "3"}.get(k[1], k[1])), []))] for k, v in G.items() if k[1] != "1" or k[0]}
    return {"allowed by charges with any number of values": out}


def masses(fl, r, lab, c, S, c3, N, q):
    """Cubic masses with the fields S on (random values): rank by kind; light doublets; up couplings."""
    rng = np.random.default_rng(3)
    v = {i: complex(*rng.normal(size=2)) for i in S}
    M = defaultdict(complex)
    Y = []
    for t, z in c3.items():
        k = [i for i in t if i in v]
        o = [i for i in t if i not in v]
        if len(o) == 2 and len(k) == 1:
            M[tuple(o)] += z * v[k[0]]
        elif len(o) == 3:
            Y.append((o, z))

    def rank(I, J):
        m = np.array([[M.get((min(i, j), max(i, j)), 0) for j in J] for i in I]).reshape(len(I), len(J))
        return (int(np.linalg.matrix_rank(m, 1e-8)) if m.size else 0), m
    out, light, heavy = {}, {}, {}
    name = {(1, -1): ("(3,2)", 1), (-1, -1): ("(3,2)", -1), (1, 0): ("(3,1)", 1), (-1, 0): ("(3,1)", -1), (0, -1): ("(1,2)", 1), (0, 0): ("(1,1)", 1)}
    side = defaultdict(lambda: ([], []))
    for i, l in enumerate(lab):
        if l[0] == 0 and l[1:3] in name and (l[1:3] != (0, 0) or l[3]):
            rep, sg = name[l[1:3]]
            y = l[3] * (sg if rep in ("(3,2)", "(3,1)") else 1)
            neg = sg < 0 if rep in ("(3,2)", "(3,1)") else y < 0
            side[rep, abs(y) + 0. if rep in ("(1,2)", "(1,1)") else y + 0.][neg].append(i)
    conj = defaultdict(list)                                                   # the partner state: opposite weights
    for i, l in enumerate(lab):
        conj[l].append(i)
    for (rep, y), (P, _) in side.items():
        if not P and not _:
            continue
        P0, P1 = P, conj[tuple(-x for x in lab[P[0]])] if P else []
        if rep == "(1,2)" and y == 0:
            n, k = len(P0) / 2, rank(P0, P1)[0] / 2
        else:
            n, k = min(len(P0), len(P1)), rank(P0, P1)[0]
        if rep == "(1,2)" and y == 3:
            n -= 1
        if n > 0:
            out[f"{rep} {y:g}"] = [n, k]
            light[rep, y], heavy[rep, y] = max(n - k, 0), min(k, n)
    res = {"cubic masses {kind: [extra pairs, with a cubic mass]}": out}
    lv = r["levels"][1]
    res["forces, pairs with a cubic mass at size x string scale"] = {str(z): meet({k: n for k, n in light.items() if n}, {k: n for k, n in heavy.items() if n}, r["kY"] / lv, z) for z in SIZE}
    has = lambda i, x: any(abs((y - x + 2) % 4 - 2) < 1e-9 for y in c[i])      # noqa: E731
    low = lambda y6, x: [i for i, l in enumerate(lab) if l == (0, 0, -1, y6) and has(i, x)]   # noqa: E731
    up2 = lambda y6, x: [i for i, l in enumerate(lab) if l == (0, 0, 1, y6) and has(i, x)]    # noqa: E731
    hu0, hd2, hd0, hu2 = up2(3, 0), low(-3, 2), low(-3, 0), up2(3, 2)
    ku, mu = rank(hu0, hd2)
    kd, _ = rank(hu2, hd0)
    res["H_u of class 0, with a cubic mass"], res["H_d of class 0, with a cubic mass"] = [len(hu0), ku], [len(hd0), kd]
    # up couplings:  Q (0, 1, 1, 1) x u (0, -1, 0, -4) x H_u (0, 0, -1, 3); the same field with the other weak weight is found by its order in the list
    lowu = low(3, 0)
    T = [(o, z) for o, z in Y if sorted(lab[i][:3] for i in o) == sorted([(0, 1, 1), (0, -1, 0), (0, 0, -1)]) and any(i in lowu for i in o)]
    hd2u = up2(-3, 2)
    k2, m2 = rank(lowu, hd2u)
    # null space on the side of H_u: light combinations
    if len(lowu):
        if m2.size:
            u, sv, _ = np.linalg.svd(m2)
            null = u[:, int((sv > 1e-8).sum()):].conj()
        else:
            null = np.eye(len(lowu))
        w = null @ rng.normal(size=null.shape[1])
        Qs, us = sorted({i for o, _ in T for i in o if lab[i][:3] == (0, 1, 1)}), sorted({i for o, _ in T for i in o if lab[i][:3] == (0, -1, 0)})
        y = np.zeros((len(Qs), len(us)), complex)
        for o, z in T:
            a = next(i for i in o if lab[i][:3] == (0, 1, 1))
            b = next(i for i in o if lab[i][:3] == (0, -1, 0))
            e = next(i for i in o if i in lowu)
            y[Qs.index(a), us.index(b)] += z * w[lowu.index(e)]
        res["cubic up couplings, rank with the doublets still light"] = [len(T), int(np.linalg.matrix_rank(y, 1e-8)) if y.size else 0]
    nu = sorted({i for o in N[1] for i in o})
    res["neutrinos of class 1/4, with a cubic Majorana mass"] = [len(nu), rank(nu, nu)[0]]
    return res


def main(src, exe, path, kind, *which):
    global ONLY                                                               # noqa: PLW0603
    if "first" in which:
        ONLY = True
    zs.turn(kind)
    zs.co.vectors = zs.vectors
    zs.fast()
    res = []
    for r in json.load(open(src))["rows"]:
        if str(r["row"]) not in which:
            continue
        print(r["row"], r["parent"], r["algebra"], "k_Y", r["kY"], r.get("extra pairs [Q, u, d, H, e], others"), r.get("forces"), flush=True)
        o = study(r, exe)
        n = Counter((x["group"], x["D"], x.get("U(1) left")) for x in o)
        print("     outcomes (group, D = 0, U(1) left):", dict(n), flush=True)
        for x in [x for x in o if x["D"]][:6]:
            print("      ", x, flush=True)
        res.append({k: r[k] for k in ("row", "parent", "case", "h", "s432", "kappa", "algebra", "kY", "levels", "Y", "c", "w")} | {"outcomes": o})
        json.dump(res, open(path, "w"), default=str)


if __name__ == "__main__":
    main(*sys.argv[1:])
