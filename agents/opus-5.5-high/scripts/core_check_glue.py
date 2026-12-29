# ruff: noqa: E501, E741
"""CORE-16, addition: the pair 060 + 330 (and its inverse 006 + 303), from h and from the lattice E6^3 A2^2.

First route: shifts g and h on E8 + E8 + E6 (core_check). Second route: no h. The left lattice is built from the glue
(-x, y, x - y, z, z), z = -x - y mod 3 (Astra, R2457), and g is any shift of order six that keeps the third E6 whole and has
left energies (60, 48, 36)/72 (Astra, R2458). Families are not used to select anything.
    core_check_glue.py > ../data/core_check_glue.txt
"""

import itertools
from collections import Counter

import numpy as np
from core_check import (
    DUAL6,
    E6BIG,
    E8E6,
    R6,
    S6,
    S8,
    SM,
    components,
    dominant,
    e6_star_shell,
    families,
    marks6,
    net_reps,
    readings,
    simple_of,
    spinors,
    string,
    su6_diag,
    turn_shift,
    w_list,
)

A = np.array([[2**0.5, 0], [-(0.5**0.5), 1.5**0.5]])  # simple roots of A2
AD = np.linalg.inv(A).T
A2V, A2C = [], []
for i, j in itertools.product(range(-6, 7), repeat=2):  # A2*, class = i - j mod 3 in weights
    x = i * AD[0] + j * AD[1]
    if x @ x < 12:
        A2V.append(x)
        A2C.append((i - j) % 3)
A2V, A2C = np.array(A2V), np.array(A2C)
CUT = [slice(0, 8), slice(8, 16), slice(16, 24), slice(24, 26), slice(26, 28)]
CODE = {(-x % 3, y, (x - y) % 3, (-x - y) % 3, (-x - y) % 3) for x, y in itertools.product(range(3), repeat=2)}
# momenta: words that pair to a whole number with the code; the right class makes the norms even
DUAL = [w for w in itertools.product(range(3), repeat=5)
        if all((sum(a * b for a, b in zip(w[:3], c[:3], strict=True)) * 2 + sum(a * b for a, b in zip(w[3:], c[3:], strict=True)) * 1) % 3 == 0 for c in CODE)]


def lattice_words():
    """Code words with the right class t: E6 weights have norm 4/3, A2 weights 2/3, right E6 weight -4/3."""
    out = {}
    for w in DUAL:
        n = (4 * sum(a > 0 for a in w[:3]) + 2 * sum(a > 0 for a in w[3:])) % 6
        if n == 0:
            out[w] = [0]
        else:
            assert n == 4, w
            out[w] = [1, 2]
    zero = [w for w, t in out.items() if t == [0]]
    assert set(zero) == CODE
    one = next(w for w, t in out.items() if t != [0])
    return {tuple((t * o + c) % 3 for o, c in zip(one, z, strict=True)): t for t in range(3) for z in zero}


WORDS = lattice_words()


def a2_shell(s, top=2.0):
    red = s.copy()
    root = A2V[A2C == 0]
    while True:
        n = ((root - red) ** 2).sum(1)
        i = int(np.argmin(n))
        if n[i] > red @ red - 1e-9:
            break
        red = red - root[i]
    y = A2V + red
    n = (y**2).sum(1)
    k = n <= top + 1e-7
    return y[k], n[k], A2C[k]


def e6_points():
    _, m = marks6()
    return [np.array(s) @ DUAL6 / 6 for s in itertools.product(*[range(6 // a + 1) for a in m]) if (np.array(s) * m).sum() <= 6]


def cls6(v):
    """Class of a vector of E6*."""
    return int(E6BIG[1][np.argmin(((E6BIG[0] - reduce6(v)) ** 2).sum(1))])


def reduce6(v):
    while True:
        n = ((E8E6 - v) ** 2).sum(1)
        i = int(np.argmin(n))
        if n[i] > v @ v - 1e-9:
            return v
        v = v - E8E6[i]


def table(shell, v):
    out = np.full((3, 3), 9.0)
    for k in (1, 2, 3):
        _, n, c = shell(k * v, 3.0)
        for q in range(3):
            if (c == q).any():
                out[k - 1, q] = n[c == q].min()
    return out


def shifts():
    """All g = (v1, v2, 0 or centre, a, b) of order six with 6g in the lattice and energies (60, 48, 36)/72."""
    P6 = [(v, cls6(6 * v), table(e6_star_shell, v)) for v in e6_points()]
    PA = []
    for i in range(7):
        for j in range(7 - i):
            v = (i * AD[0] + j * AD[1]) / 6
            PA.append((v, (i - j) % 3, table(a2_shell, v)))
    cen = [p for p in P6 if abs(R6 @ p[0] - np.round(R6 @ p[0])).max() < 1e-6]
    w = np.array(list(WORDS))
    want = np.array([60, 48, 36]) / 36
    out, tried = [], 0
    for p, q, z in itertools.product(P6, P6, cen):
        base = p[2][:, w[:, 0]] + q[2][:, w[:, 1]] + z[2][:, w[:, 2]]
        for a, b in itertools.product(PA, PA):
            if (p[1], q[1], z[1], a[1], b[1]) not in CODE:
                continue
            tried += 1
            e = (base + a[2][:, w[:, 3]] + b[2][:, w[:, 4]]).min(1)
            if abs(e - want).max() < 1e-6:
                out.append(np.concatenate([p[0], q[0], z[0], a[0], b[0]]))
    print("shifts of order six with the third E6 whole and 6g in the lattice:", tried, " with the energies:", len(out), flush=True)
    return out


def glued(V):
    """Charged massless states of the lattice with g only."""
    u = turn_shift((1, 1, 2), 6)[0][0][0]
    v = np.array([0, 1, 1, -2]) / 6
    G2 = V @ V - u @ u - v @ v
    if abs(3 * G2 - round(3 * G2)) > 1e-6:
        return None
    roots, fields, plus = [], Counter(), Counter()
    for k in range(6):
        y, yn, yc = e6_star_shell(k * u, 1.0)
        right = [(r, a, c) for r in spinors(k * v) for a, n, c in zip(y, yn, yc, strict=True) if abs(n + r @ r - 1) < 1e-6]
        sh = [e6_star_shell(k * V[s]) for s in CUT[:3]] + [a2_shell(k * V[s]) for s in CUT[3:]]
        for w, t in WORDS.items():
            use = [z for z in right if z[2] == t]
            if not use:
                continue
            parts = [(s[0][s[2] == c], s[1][s[2] == c]) for s, c in zip(sh, w, strict=True)]
            acc = [((), 0.0)]
            for x, n in parts:
                acc = [((*p, i), m + n[i]) for p, m in acc for i in range(len(x)) if m + n[i] < 2 + 1e-6]
            for p, m in acc:
                if abs(m - 2) > 1e-5:
                    continue
                P = np.concatenate([x[i] for (x, _), i in zip(parts, p, strict=True)])
                for r, a, _ in use:
                    q = P @ V - k * G2 / 2 - a @ u - r @ v
                    if abs(q - round(q)) > 1e-6:
                        continue
                    key = tuple(np.round(P, 9) + 0.0)
                    if abs(a).max() < 1e-6 and abs(abs(r) - 0.5).max() < 1e-6 and abs(r[1:] - r[1]).max() < 1e-6:
                        if r[0] > 0:
                            roots.append(key)
                    elif r[0] < 0:
                        fields[key, k, 0] += 1
                    else:
                        plus[short(-P)] += 1
    minus = Counter()
    for (p, _, _), c in fields.items():
        minus[short(p)] += c
    assert minus == plus, "CPT"
    return {"roots": np.array(sorted(roots)), "fields": fields}


def short(p):
    return tuple(np.round(np.array(p) + 1.23e-5, 3) + 0.0)


def glue_w(roots):
    """Vectors of norm 4 of the left lattice, dominant block by block."""
    out = []
    sh = [(E6BIG[0], (E6BIG[0] ** 2).sum(1), E6BIG[1])] * 3 + [(A2V, (A2V**2).sum(1), A2C)] * 2
    for w in CODE:
        acc = [((), 0.0)]
        for s, (x, n, c) in zip(CUT, sh, strict=True):
            r = roots[:, s]
            r = r[(r**2).sum(1) > 1.9]
            good = [i for i in np.where((c == w[CUT.index(s)]) & (n < 4 + 1e-5))[0] if dominant(x[i], simple_of(r))]
            acc = [((*p, x[i]), m + n[i]) for p, m in acc for i in good if m + n[i] < 4 + 1e-4]
        out += [np.concatenate(p) for p, m in acc if abs(m - 4) < 1e-4]
    return out


def size(roots, x):
    """Name of the simple factor that contains the root x."""
    comp = roots[abs(roots @ x) > 1e-6]
    while True:
        new = roots[(abs(roots @ comp.T) > 1e-6).any(1)]
        if len(new) == len(comp):
            return {2: "SU(2)", 6: "SU(3)", 12: "SU(4)", 20: "SU(5)", 24: "SO(8)", 40: "SO(10)", 30: "SU(6)", 72: "E6"}.get(len(comp), str(len(comp)))
        comp = new


def report(st, ws, common=None):
    R = st["roots"]
    P, mult = zip(*Counter({p: 0 for p, _, _ in st["fields"]}).items(), strict=True)
    tot = Counter()
    for (p, _, _), c in st["fields"].items():
        tot[p] += c
    P, mult = np.array(P), np.array([tot[p] for p in P])
    near = {short(p): c for p, c in tot.items()}
    net = sum(max(0, c - near.get(short(-np.array(p)), 0)) for p, c in tot.items())
    rank = np.linalg.matrix_rank(R, tol=1e-6)
    x = np.random.default_rng(3).normal(size=(50, len(R[0]))) @ np.linalg.pinv(np.concatenate([R, P])) @ np.concatenate([R, P])
    anom = abs((x @ P.T) ** 3 @ mult).max(), float(np.linalg.norm(mult @ P))
    print("  group", components(R), "U(1)", 22 - rank, "fields", sum(tot.values()), "net", net, "cubic anomaly", round(anom[0], 4), "trace", round(anom[1], 4))
    rows = Counter()
    for w in ws:
        if abs(P @ w - np.round(P @ w)).max() > 1e-4:
            continue
        for _, _, _, mul, (_, t1, t2, b, Y) in readings((P, mult), R, w, ((2, 2),)):
            f = families(net_reps(mul))
            neu = P[(abs(np.stack([P @ t1, P @ t2, P @ b, P @ Y], 1)) < 1e-4).all(1)]
            G = R[(abs(R @ Y) < 1e-6) & (abs(R @ w - 1) < 1e-6)]
            copies = [[x for x in G if (abs(G + x - t).max(1) < 1e-5).any()] for t in (t1, b)]
            lock = tuple(bool(len(neu)) and any(abs(neu @ x).max() > 0.1 for x in c) for c in copies)
            if common is not None and all(common(x, i) for i, c in enumerate(copies) for x in c):
                f = (f, "COMMON")
            fac = tuple("+".join(sorted(size(R, x) for x in c)) for c in copies)
            q = max(mul.get((0, 1, 1, 1), 0), mul.get((1, 0, 1, -1), 0)), min(mul.get((0, 1, 1, 1), 0), mul.get((1, 0, 1, -1), 0))
            ex = sum(c for r, c in mul.items() if r not in SM and (r[1], r[0], r[2], -r[3]) not in SM and r != (0, 0, 0, 0))
            rows[fac, f, q, "exotic", ex, "light neutral field moves colour copies, weak copies", lock] += 1
    for k, v in sorted(rows.items(), key=str):
        if k[1] not in (3, (3, "COMMON")) and k[0] != ("SU(3)+SU(3)", "SU(2)+SU(2)"):
            continue
        print("   ", v, *k)
    print("    all readings at levels (2, 2), families:", dict(Counter({f: sum(v for k, v in rows.items() if k[1] == f) for f in {k[1] for k in rows}})), flush=True)
    return R, P, mult


def main():
    u = turn_shift((1, 1, 2), 6)[0][0][0]
    _, m = marks6()
    e6 = DUAL6[list(m).index(3)] / 3
    for name, a, b in (("060 + 330", (1,) * 6, (0, 0, 0, 1, 1, 1)), ("006 + 303", (2,) * 6, (0, 0, 0, 2, 2, 2))):
        for sign in (1, -1):
            for n in range(3):
                H = (su6_diag(a), su6_diag(b), sign * e6)
                st = string((1, 1, 2), 6, u, H=H, n=n)
                if st is None or not any(c == "E6" for c in components(st["roots"])):
                    continue
                print("h =", name, "third block sign", sign, "phase", n)
                P = np.array([p for p, _, _ in st["fields"]])
                # colour and weak force that g leaves in each block
                for i in (0, 1):
                    s = st["roots"][:, 8 * i : 8 * i + 8]
                    assert all((abs(s - r).max(1) < 1e-6).any() for r in (S8[0], S8[1], S8[2]))
                def common(x, i):
                    """Colour roots in the SU(3), weak roots in the SU(2), that g leaves in a single E8."""
                    if abs(x[16:]).max() > 1e-6 or min(abs(x[:8]).max(), abs(x[8:16]).max()) > 1e-6:
                        return False
                    base = S8[[0, 2]] if i == 0 else S8[[1]]
                    y = x[:8] + x[8:16]
                    return abs(y - y @ np.linalg.pinv(base) @ base).max() < 1e-6

                report(st, [w for w in w_list(H, st["roots"]) if abs(P @ w - np.round(P @ w)).max() < 1e-6], common)
    print("lattice from the glue, no h:")
    seen = {}
    for V in shifts():
        st = glued(V)
        if st is None:
            seen["no level matching"] = seen.get("no level matching", 0) + 1
            continue
        key = str(components(st["roots"])), sum(st["fields"].values())
        seen.setdefault(key, []).append((V, st))
    for k, l in seen.items():
        if isinstance(l, int):
            print("  ", k, l)
            continue
        print("  signature", k, "found", len(l), "times; one computed, V in weights of each block x 6:",
              [np.round(6 * l[0][0][s] @ S6.T).astype(int).tolist() for s in CUT[:3]] + [np.round(6 * l[0][0][s] @ A.T).astype(int).tolist() for s in CUT[3:]])
        report(l[0][1], glue_w(l[0][1]["roots"]))


if __name__ == "__main__":
    main()
