"""Standard Model content, group, anomalies and comparison for z3xz6_check_spectrum.py.

`compare NAME`   all nine (torsion, lift) choices: multiplets per twisted sector against the stored
                 table of the author, and the net numbers.
`report NAME TORSION LIFT`   roots, simple factors, levels, what contains the Standard Model,
                 anomalies (exact fractions), pairs.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE MODE NAME ...
"""

import itertools
import json
import sys
from collections import Counter, defaultdict

import numpy as np
import z3xz6_check_spectrum as z

G24 = np.kron(np.eye(4, dtype=np.int64), z.C)
CHOL = np.linalg.cholesky(z.C.astype(float))


def embed(avg):
    """Orthonormal 18 coordinates of the charge; avg = P + nu P in units 1/U."""
    p = np.array(avg, float).reshape(-1, 24) / 2 / z.U
    return np.hstack([np.sqrt(2) * p[:, :6] @ CHOL, p[:, 12:18] @ CHOL, p[:, 18:] @ CHOL])


def frame(name):
    r = z.stored(name)["row"]
    a, b, w = np.array(r["a, b, w"])
    return a, b, w, np.array(r["Y"])


def labels(q, fr):
    """(l1, l2, 2T, 6Y) of each charge."""
    a, b, w, y = fr
    x = np.column_stack([2 * q @ a, 2 * q @ b, 2 * q @ w, 6 * q @ y])
    out = np.round(x).astype(int)
    assert np.abs(x - out).max() < 2e-3, np.abs(x - out).max()
    return out


def sym(l1, l2):
    c = Counter()
    for a, i in itertools.product(range(l1 + 1), repeat=2):
        for b, j in itertools.product(range(l2 + 1), repeat=2):
            if a + i <= l1 and b + j <= l2:
                k, m = l1 - a - i, l2 - b - j
                c[a - b - i + j, i - j - k + m] += 1
    return c


def irrep(l1, l2, t):
    c = sym(l1, l2)
    if l1 and l2:
        c.subtract(sym(l1 - 1, l2 - 1))
    return {(*w, s): n for w, n in c.items() if n for s in range(-t, t + 1, 2)}


def multiplets(lab, num):
    """{(l1, l2, 2T, 6Y): copies} by removing highest weights."""
    left = Counter()
    for x, n in zip(lab, num, strict=False):
        left[tuple(int(a) for a in x)] += int(n)
    out = Counter()
    for y in {k[3] for k in left}:
        c = Counter({k[:3]: n for k, n in left.items() if k[3] == y and n})
        while c:
            hw = max(c, key=lambda w: (w[0] + w[1], w[2], w[0]))
            n = c[hw]
            assert min(hw) >= 0 and n > 0, (hw, n)
            out[(*hw, y)] += n
            for w, k in irrep(*hw).items():
                c[w] -= n * k
                assert c[w] >= 0, (hw, w)
                if not c[w]:
                    del c[w]
    return out


def bar(k):
    return (k[1], k[0], k[2], -k[3])


def fermions(ch, hel):
    """{sector: (charges (n, 24), copies)} of the matter fermions with helicity hel."""
    out = {}
    for n, c in ch.items():
        t = [(q, x) for (q, r), x in c.items() if r[0] == hel]
        if t:
            out[n] = np.array([a for a, _ in t]), np.array([b for _, b in t])
    return out


def remove_gauginos(f, ch):
    """The gauginos: one left-handed fermion for each charged vector, in the same sector."""
    out = {}
    for n, (q, x) in f.items():
        g = Counter({c: k for (c, r), k in ch[n].items() if r[0] == 1})
        t = Counter()
        for a, k in zip(q, x, strict=False):
            t[tuple(a)] += int(k)
        for c, k in g.items():
            t[c] -= k
            assert t[c] >= 0
        t = +t
        out[n] = np.array(list(t)).reshape(-1, 24), np.array(list(t.values()), int)
    return out


def sector_key(n, merged):
    """n up to sign; merged: also up to theta^3, whose vectors join sectors n and n + (3, 0)."""
    s = [n, (-n[0] % 6, -n[1] % 3)]
    if merged:
        s += [((a + 3) % 6, b) for a, b in s]
    return min(s)


def merged(ch):
    return any(r[0] == 1 for n, c in ch.items() if n != (0, 0) for _, r in c)


def table(name, ch, hel):
    """Multiplets of matter by sector_key."""
    fr = frame(name)
    acc = defaultdict(Counter)
    for n, (q, x) in remove_gauginos(fermions(ch, hel), ch).items():
        for w, k in zip(labels(embed(q), fr), x, strict=False):
            acc[sector_key(n, merged(ch))][tuple(int(i) for i in w)] += int(k)
    return {k: multiplets_partial(list(c), list(c.values())) for k, c in acc.items()}


def multiplets_partial(lab, num):
    c = multiplets(lab, num)
    return Counter({k: v for k, v in c.items() if k != (0, 0, 0, 0)})


def author(name):
    d = z.stored(name)["by sector"]
    return {eval(k): Counter({eval(a): b for a, b in v.items()}) for k, v in d.items()}


def total(t):
    c = Counter()
    for v in t.values():
        c.update(v)
    return c


def net(c):
    return {k: v - c.get(bar(k), 0) for k, v in sorted(c.items()) if v > c.get(bar(k), 0)}


def compare(name):
    raw = author(name)
    for kap, lift in itertools.product(range(3), range(3)):
        ch, _ = z.build(name, kap, lift).spectrum()
        res, want = [], defaultdict(Counter)
        for k, c in raw.items():
            want[sector_key(k, merged(ch))].update(c)
        for hel in (-0.5, 0.5):
            t = table(name, ch, hel)
            keys = set(t) | set(want)
            diff = sum(
                abs(t.get(k, Counter())[m] - want.get(k, Counter())[m])
                for k in keys
                for m in set(t.get(k, {})) | set(want.get(k, {}))
            )
            tt, ww = total(t), total(want)
            res.append((diff, sum(abs(tt[m] - ww[m]) for m in set(tt) | set(ww))))
        print(
            name,
            "torsion",
            kap,
            "lift",
            lift,
            "difference (by sector, total) for each",
            "helicity:",
            res,
            "net",
            net(total(table(name, ch, -0.5))),
            flush=True,
        )


# ------------------------------------------------------------------ group and anomalies


def factors(r):
    """[(name, level, roots)] of the simple factors of a root system (18 coordinates)."""
    left, out = list(range(len(r))), []
    while left:
        grp = [left.pop()]
        for i in grp:
            near = [j for j in left if abs(r[i] @ r[j]) > 1e-6]
            grp += near
            left = [j for j in left if j not in near]
        x = r[grp]
        n2 = (x**2).sum(1)
        rank = np.linalg.matrix_rank(x, tol=1e-6)
        laced = n2.max() - n2.min() < 1e-6
        nm = (
            {rank * (rank + 1): "A", 2 * rank * (rank - 1): "D"}.get(len(x), "?") if laced else "BC"
        )
        if rank == 3 and len(x) == 12:
            nm = "A"
        out.append((f"{nm}{rank}", round(2 / n2.max()), x))
    return sorted(out, key=lambda t: t[:2])


def simple_roots(x):
    v = np.random.default_rng(5).normal(size=x.shape[1])
    p = x[x @ v > 0]
    s = [a for a in p if not any(np.abs(p - (a - b)).max(1).min() < 1e-6 for b in p)]
    assert len(s) == np.linalg.matrix_rank(x, tol=1e-6)
    return np.array(s)


def report(name, kap, lift, hel=-0.5):
    m = z.build(name, int(kap), int(lift))
    ch, ne = m.spectrum()
    v = np.array([c for n in ch for (c, r) in ch[n] if r[0] == 1])
    mult = [k for n in ch for (c, r), k in ch[n].items() if r[0] == 1]
    r = embed(v)
    a, b, w, y = fr = frame(name)
    lab = labels(r, fr)
    print(name, z.summary(ch, ne))
    fs = factors(r)
    print("group:", [(n, k, len(x)) for n, k, x in fs], "multiplicity of each root:", set(mult))
    sm = np.abs(lab).max(1) > 0
    print("roots with Standard Model charge:", Counter(map(tuple, lab[sm].tolist())))
    for x in (a, b, w):
        print("  factor that holds it:", [n for n, k, s in fs if np.abs(s - x).max(1).min() < 1e-5])
    print("Y on every root:", np.abs(r @ y).max(), "k_Y = 2 Y^2 =", 2 * y @ y)
    f = remove_gauginos(fermions(ch, hel), ch)
    q = np.vstack([x[0] for x in f.values()])
    n = np.concatenate([x[1] for x in f.values()])
    e = embed(q)
    c = total(table(name, ch, hel))
    print("all multiplets:", dict(sorted(c.items(), reverse=True)))
    print("net:", net(c))
    print(
        "pairs:",
        {
            k: min(v, c.get(bar(k), 0)) // (2 if k == bar(k) else 1)
            for k, v in sorted(c.items(), reverse=True)
            if k >= bar(k)
        },
    )
    # Green-Schwarz on the whole Cartan torus: sum n (q.v)^3 = 3 (v.v)(A.v) x const with
    # A = sum n q / 24 ... checked as a cubic form: sum n q_i q_j q_k = sym(delta_ij A_k)
    span = np.linalg.svd(np.vstack([e, r]))
    p = span[2][: np.linalg.matrix_rank(np.vstack([e, r]), tol=1e-6)]
    d = len(p)
    x = e @ p.T
    t3 = np.einsum("n,ni,nj,nk->ijk", n.astype(float), x, x, x)
    t1 = n @ x
    eye = np.eye(d)
    g = np.einsum("ij,k->ijk", eye, t1)
    g = g + g.transpose(0, 2, 1) + g.transpose(2, 1, 0)
    coef = (t3 * g).sum() / (g * g).sum() if np.abs(t1).max() > 1e-9 else 0
    print(
        "rank of charges",
        d,
        "| Tr q",
        np.linalg.norm(t1),
        "| Green-Schwarz: cubic =",
        coef,
        "x sym(delta Tr q), defect",
        np.abs(t3 - coef * g).max(),
        "largest",
        np.abs(t3).max(),
    )
    yy = p @ y
    print(
        "Y: Tr Y",
        t1 @ yy,
        "Y^3",
        n @ (e @ y) ** 3,
        "Y on the anomalous direction",
        t1 @ yy / np.linalg.norm(t1),
    )
    for nm, lev, s in fs:
        sr = simple_roots(s)
        cas = sum(n * ((e @ s[0]) ** 2)) * lev  # sum over weights of (q.root)^2 ~ index
        mix = [float(n @ ((e @ s[0]) ** 2 * (e @ u))) for u in (y,)]
        u1 = p @ np.array([n @ ((e @ s[0])[:, None] ** 2 * e)])[0]
        # orthogonal to the factor
        k = np.linalg.qr((sr @ p.T).T)[0]

        def o(t, k=k):
            return t - k @ (k.T @ t)

        print(
            " ",
            nm,
            "level",
            lev,
            "sum n (q.a)^2 =",
            round(float(cas), 6),
            "| mixed with Y",
            mix,
            "| mixed vector / Tr q",
            round(float(o(u1) @ o(t1) / max(o(t1) @ o(t1), 1e-12)), 8),
            "defect",
            round(
                float(np.abs(o(u1) - o(t1) * (o(u1) @ o(t1) / max(o(t1) @ o(t1), 1e-12))).max()), 10
            ),
        )
    return ch, ne


CHOICE = {"A6": (0, 0), "B10": (1, 0), "A35": (1, 0)}  # (torsion, lift) of the stored tables


def save():
    """Massless left-handed matter and vectors: [n1, n2, copies, r (4 numbers) x 6,
    charge in 18 integers]."""
    d = z.data()
    d["spectra"] = {
        "units": "charge P (nu-even part) on blocks 0 (= 1), 2, 3, root coordinates x 432; r x 6"
    }
    for name, (kap, lift) in CHOICE.items():
        ch, _ = z.build(name, kap, lift).spectrum()
        rows = {"vectors": [], "fermions": []}
        for n, c in ch.items():
            for (q, r), k in sorted(c.items()):
                if r[0] in (1, -0.5):
                    kind = "vectors" if r[0] == 1 else "fermions"
                    six = [round(6 * x) for x in r]
                    rows[kind].append([int(a) for a in (*n, k, *six, *q[:6], *q[12:])])
        d["spectra"][name] = rows
    p = z.HERE / "data/z3xz6_check.json"
    p.write_text(json.dumps(d, separators=(",", ":")) + "\n", encoding="utf8", newline="\n")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf8")
    {"compare": compare, "report": report, "save": save}[sys.argv[1]](*sys.argv[2:])
