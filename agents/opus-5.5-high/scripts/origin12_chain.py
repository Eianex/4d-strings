# ruff: noqa: E501, E731, E741
r"""Follow the openings of M1 one after another, with the exchange imposed and without it (task origin-12, step 3).

State = (lattice basis, left rank, S, eps): eps is stored as a function on the vectors fixed by S.  At every stage: spectrum, fields fixed by S and their signs,
triangles, and the bulk at the end of one representative of every kind of surviving triangle.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE
"""
from collections import Counter

import numpy as np
from origin9_frozen import key as k9
from origin9_gamma import lll, short, spectrum
from origin12_open import fit, intker, kernel, near, neighbour3
from origin12_parent import SIG, cycles, fields, m1
from origin12_signs import compare, stored
from origin9_gamma import generate


class Stage:
    def __init__(self, b, nl, S, F, e):
        self.b, self.nl, self.S, self.F, self.e = b, nl, S, F, e
        self.n = b.shape[1]
        self.sig = np.r_[np.ones(nl), -np.ones(self.n - nl)]
        self.pF = np.linalg.pinv(F)

    def eps(self, x, times=1):
        c = times * np.asarray(x) @ self.pF
        assert near(c), "not in the fixed lattice"
        return 1 - 2 * (int(np.round(c) @ self.e) % 2)

    def read(self, susy=True):
        s = spectrum(self.b, self.sig, self.nl)
        X = s["sc"]
        look = {k9(x): i for i, x in enumerate(X)}
        im = np.array([look[k9(y)] for y in X @ self.S])
        sg = np.array([self.eps(x) if im[i] == i else 0 for i, x in enumerate(X)])
        return s, X, im, sg


def triangles(X, nl):
    by, out = {}, []
    for i, x in enumerate(X):
        by.setdefault(k9(x[nl:]), []).append(i)
    for idx in by.values():
        P = X[idx][:, :nl]
        g = np.round(P @ P.T).astype(int)
        h = np.abs(P @ P.T - g) < 1e-4
        a = (g == -1) & h
        for i, j in np.argwhere(np.triu(a)):
            for k in np.nonzero(a[i] & a[j])[0]:
                if k > j:
                    out.append((idx[i], idx[j], idx[k]))
    return out


def bulk(st, X, c):
    """The Stage at the end of the triangle c (three fields fixed by S)."""
    nl, n = st.nl, st.n
    p, R = X[list(c), :nl], X[c[0], nl:]
    v = np.r_[p[0], np.zeros(n - nl)]
    P0 = neighbour3(st.b, st.sig, v)
    r0 = np.r_[np.zeros(nl), R]
    # partners (p_1; q1), (p_2; q2) of right norm 2, orthogonal to R, with q1.q2 = -1
    w = short(P0, None, 4)
    w = w[np.abs((w[:, nl:] ** 2).sum(1) - 2) < 1e-4]
    w = w[np.abs(w @ r0) < 1e-4]
    q1 = [x for x in w if np.abs(x[:nl] - p[0]).max() < 1e-4]
    q2 = [x for x in w if np.abs(x[:nl] - p[1]).max() < 1e-4]
    pairs = [(x, y) for x in q1 for y in q2 if abs(x[nl:] @ y[nl:] + 1) < 1e-4]
    fixed = [(x, y) for x, y in pairs if np.abs(x @ st.S - x).max() < 1e-4 and np.abs(y @ st.S - y).max() < 1e-4]
    if not fixed:
        return None, len(pairs)
    N = np.array(fixed[0])
    signs = (st.eps(r0, 3), st.eps(N[0], 3), st.eps(N[1], 3))
    perp = lll(intker(P0, N) if (st.sig == SIG[: len(st.sig)]).all() and n == 31 else intker2(P0, N, st.sig))
    U = np.vstack([np.hstack([p[:2], np.zeros((2, n - nl))]), np.hstack([np.zeros((2, nl)), N[:, nl:]]), r0])
    Q = np.linalg.qr(U.T)[0]
    full = np.eye(n) - Q @ Q.T
    A, B = np.linalg.svd(full[:nl, :nl])[2][: nl - 2], np.linalg.svd(full[nl:, nl:])[2][: n - nl - 3]
    proj = np.zeros((n - 5, n))
    proj[: nl - 2, :nl], proj[nl - 2 :, nl:] = A, B
    new = lll(generate(perp @ proj.T))
    sg = np.r_[np.ones(nl - 2), -np.ones(n - nl - 3)]
    g = (new * sg) @ new.T
    assert len(new) == n - 5 and near(g) and abs(abs(np.linalg.det(g)) - 1) < 1e-3
    S = proj @ st.S @ proj.T
    assert near((new @ S) @ np.linalg.pinv(new)) and np.abs(S @ S - np.eye(n - 5)).max() < 1e-6
    # fixed vectors of the new lattice lifted to P0 (the lift is fixed by S: S is trivial on the removed part) and their signs
    F = kernel(new, S - np.eye(n - 5))
    co = F @ np.linalg.pinv(perp @ proj.T)
    lift = lattice_lift(F, perp, proj)
    del co
    e = np.array([(1 - st.eps(x, 3)) // 2 for x in lift])
    return Stage(new, nl - 2, S, F, e), signs


def intker2(P0, N, sig):
    from origin6_lattice import from_pari, pari, to_pari

    x = np.round((P0 * sig) @ N.T).astype(int)
    return from_pari(pari.matkerint(to_pari(x.T))).T.astype(float) @ P0


def lattice_lift(F, perp, proj):
    """Integer combinations of perp whose projection is F (exact: solves over Z with the Hermite form of the projected generators)."""
    from origin6_lattice import from_pari, pari, to_pari

    y = perp @ proj.T
    base = lll(generate(y))
    m = np.round(y @ np.linalg.inv(base)).astype(int)
    H = pari.mathnf(to_pari(m.T), 1)
    u = from_pari(H[1]).T
    hn = u[-len(base) :] @ m
    assert abs(abs(round(np.linalg.det(hn.astype(float)))) - 1) == 0
    t = np.round(F @ np.linalg.inv(base) @ np.linalg.inv(hn.astype(float))).astype(int)
    out = ((t @ u[-len(base) :]) @ perp).astype(float)
    assert np.abs(out @ proj.T - F).max() < 1e-4
    return out


def report(st, name, depth=0):
    s, X, im, sg = st.read()
    D = 26 - st.nl
    pad = "   " * depth
    nr = len(s["roots"])
    print(pad + f"{name}: D = {D} roots", nr, "tachyons", len(s["tach"]), "gravitini", len(s["ino"]), "scalars", len(X), "fermions", len(s["fe"]), "right currents", len(s["bad"]), "| scalars fixed by S", int((sg != 0).sum()), "with sign +", int((sg == 1).sum()), flush=True)
    tr = triangles(X, st.nl)
    kinds = {}
    for c in tr:
        if all(im[i] == i for i in c):
            k = "fixed, survives" if all(sg[i] == 1 for i in c) else "fixed, projected out"
        else:
            d = {int(im[i]) for i in c}
            com = np.abs(X[list(c), : st.nl] @ X[list(d), : st.nl].T).max() < 1e-4 and np.abs(X[list(c), st.nl :] @ X[list(d), st.nl :].T).max() < 1e-4
            if com:
                k = "exchanged with a commuting one"
            elif d == set(c):
                k = "two fields exchanged, survives" if all(sg[i] >= 0 for i in c) else "two fields exchanged, projected out"
            else:
                rr = round(float(X[c[0], st.nl :] @ st.S[st.nl :, st.nl :] @ X[c[0], st.nl :]), 3)
                same = np.abs(X[c[0], st.nl :] @ st.S[st.nl :, st.nl :] - X[c[0], st.nl :]).max() < 1e-4
                orth = np.abs(X[list(c), : st.nl] @ X[list(d), : st.nl].T).max() < 1e-4
                k = f"moved, {'same class' if same else f'class with R.SR = {rr}'}, left parts {'orthogonal' if orth else 'not orthogonal'}, signs {'ok' if all(sg[i] >= 0 for i in c) else 'some -1'}"
        kinds.setdefault(k, []).append(c)
    print(pad + "   triangles", {k: len(v) for k, v in kinds.items()}, flush=True)
    cy = Counter()
    if len(X) < 1500:
        idx = {i: im[i] for i in range(len(X))}
        for c in cycles(X[:, : st.nl], X[:, st.nl :]):
            d = {int(idx[i]) for i in c}
            if d == set(c):
                cy["to itself, survives" if all(sg[i] >= 0 for i in c) else "to itself, projected out"] += 1
            else:
                com = np.abs(X[list(c), : st.nl] @ X[list(d), : st.nl].T).max() < 1e-4 and np.abs(X[list(c), st.nl :] @ X[list(d), st.nl :].T).max() < 1e-4
                cy["exchanged with a commuting one" if com else "moved, not commuting"] += 1
        print(pad + "   cycles", dict(cy), flush=True)
    return s, X, im, sg, kinds


def main():
    b, S = m1(2)
    _, P, R, lab, image, _ = fields(b, S)
    st0 = compare(P, R, lab, image, S, stored()[0], 1, False)[1]
    fix = [i for i in range(len(P)) if image[i] == i]
    F = kernel(b, S - np.eye(31))
    X = np.hstack([P, R])
    e, free = fit((F, X[fix]), [0 if st0[i] else 1 for i in fix])
    follow(Stage(b, 22, S, F, e), "M1")
    follow(Stage(b, 22, np.eye(31), b, np.zeros(31, int)), "parent")


def follow(st, name):
    todo = [(st, name, 0)]
    while todo:
        st, name, d = todo.pop(0)
        s, X, im, sg, kinds = report(st, name, d)
        seen = Counter()
        for c in kinds.get("fixed, survives", []):
            new, sgn = bulk(st, X, c)
            if new is None:
                seen["no fixed plane"] += 1
                continue
            q = new.read()
            lab_ = (len(q[0]["roots"]), len(q[0]["ino"]), len(q[1]), int((q[3] == 1).sum()), sgn)
            seen[lab_] += 1
            if seen[lab_] == 1:
                todo.append((new, f"{name}.{len(seen)}", d + 1))
            if sum(seen.values()) >= (4 if name.startswith("parent") else 12):
                break
        print("   " * d + "   ends (roots, gravitini, scalars, fixed with +, signs of (0;R), N1, N2):", dict(seen), flush=True)


if __name__ == "__main__":
    main()
