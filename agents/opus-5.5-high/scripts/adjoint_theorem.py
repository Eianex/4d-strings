"""When does a level-2 gauge factor force a massless adjoint? Exact checks (task adjoint-theorem).

Left current algebra: roots r (r^2 = 2, p_R = 0) of the left lattice L. The point group P acts by
an involution nu (lift: identity on fixed roots, square (-1)^(r.nu r)), by shifts, and by one
character chi_i on each right-moving plane i. A charge alpha is the nu-invariant part of r. Claim:
alpha^2 = 1 has exactly two states, which P sees as phase x {1, eps}, eps = -1 on the elements that
exchange them. So a level-2 root (phase 1) has a massless chiral partner of the same charge in
plane i exactly when chi_i = eps on all of P.

`lemma`    diagram automorphisms of A_n, D_n, E_6 and swaps of two copies; a control that must fail.
`models`   integer arithmetic (coordinates over 432) on S5c and the 32 rows of e6_next_class.json;
           a Z2 x Z6-II group whose exchange is at rest on the right; with the two optional files,
           Z3 x Z6 rows A6, A6 (1, 2), A8 (2, 1) and the 78 three-family models of a2cubed.
`groups`   right-moving N = 1 groups with one or two generators: which exchange signs force nothing.
Run: python FILE lemma | groups | models [SIBLINGS_FIELDS_JSON A2CUBED_DEFINITIONS_JSON]
Files: data/z3xz6_sib_fields.json (branch local-z3xz6-siblings, 148ae138) and
data/a2cubed_definitions.json (branch local-a2cubed, 348c3688).
"""

import itertools
import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from math import gcd, isqrt
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parents[1] / "data"
U = 432
HALF = Fr(1, 2)
Z6I = Fr(1, 6), Fr(1, 6), Fr(-1, 3)
Z6II = Fr(1, 6), Fr(1, 3), -HALF
Z3 = Fr(1, 3), Fr(1, 3), Fr(-2, 3)


def cartan(kind):
    """'An', 'Dn', 'E6', 'E8' (Bourbaki order)."""
    t, n = kind[0], int(kind[1:])
    c = 2 * np.eye(n, dtype=np.int64)
    if t == "A":
        edges = [(i, i + 1) for i in range(n - 1)]
    elif t == "D":
        edges = [(i, i + 1) for i in range(n - 2)] + [(n - 3, n - 1)]
    else:
        edges = [(0, 2), (2, 3), (1, 3)] + [(i, i + 1) for i in range(3, n - 1)]
    for a, b in edges:
        c[a, b] = c[b, a] = -1
    return c


def root_system(c):
    """All roots in simple-root coordinates."""
    seen = {tuple(x) for x in np.eye(len(c), dtype=int).tolist()}
    todo = list(seen)
    while todo:
        x = todo.pop()
        p = c @ np.array(x)
        for i in range(len(c)):
            y = list(x)
            y[i] -= int(p[i])
            if tuple(y) not in seen:
                seen.add(tuple(y))
                todo.append(tuple(y))
    return np.array(sorted(seen), dtype=np.int64)


# ------------------------------------------------------------------ the lemma


def orbit_table(c, w, order):
    """{alpha^2: Counter of (number of roots of charge alpha, orbit lengths)}."""
    r = root_system(c) if len(c) else None
    pw = [np.eye(len(c), dtype=np.int64)]
    for _ in range(order - 1):
        pw.append(pw[-1] @ w)
    assert np.array_equal(pw[-1] @ w, pw[0]) and np.array_equal(w @ c @ w.T, c)
    tot = r @ sum(pw)  # order x alpha
    fib = defaultdict(list)
    for x, a in zip(r, tot, strict=True):
        fib[tuple(a.tolist())].append(len({tuple((x @ p).tolist()) for p in pw}))
    out = defaultdict(Counter)
    for a, orb in fib.items():
        v = np.array(a)
        out[Fr(int(v @ c @ v), order**2)][len(orb), tuple(sorted(orb))] += 1
    return dict(out)


def lemma():
    perms = {f"A{n}": [n - 1 - i for i in range(n)] for n in range(2, 10)}
    perms |= {f"D{n}": [*range(n - 2), n - 1, n - 2] for n in range(4, 10)}
    perms["E6"] = [5, 1, 4, 3, 2, 0]
    tested = 0
    for kind in [*perms, "A1", "E7", "E8", "D4 triality"]:
        c = cartan(kind.split()[0])
        n = len(c)
        one = np.eye(n, dtype=np.int64)
        z = np.zeros((n, n), dtype=np.int64)
        cases = {
            f"swap of two {kind}": (np.block([[c, z], [z, c]]), np.block([[z, one], [one, z]]), 2)
        }
        if kind in perms:
            f = one[perms[kind]]
            cases[f"{kind} outer"] = c, f, 2
            cases[f"swap of two {kind}, square outer"] = (
                cases[f"swap of two {kind}"][0],
                np.block([[z, one], [f, z]]),
                4,
            )
        if kind == "D4 triality":
            cases = {kind: (c, one[[2, 1, 3, 0]], 3)}
        for name, (g, w, order) in cases.items():
            t = orbit_table(g, w, order)
            assert Fr(0) not in t  # the whole Cartan of the fixed algebra is visible
            if Fr(1) in t:
                assert set(t[Fr(1)]) == {(2, (2, 2))}, (name, t)
                tested += 1
            if Fr(2, 3) in t:
                assert set(t[Fr(2, 3)]) == {(3, (3, 3, 3))}, (name, t)
            print(name, {str(k): dict(v) for k, v in sorted(t.items())})
    print("cases with charges of norm 1:", tested, "- always two roots in one orbit")
    # control: D4 with e1 -> e2 -> e3 -> -e1, hidden Cartan: the lemma fails
    simple = np.array([[1, -1, 0, 0], [0, 1, -1, 0], [0, 0, 1, -1], [0, 0, 1, 1]])
    m = np.array([[1, 0, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1], [0, -1, 0, 0]])
    w = np.round(simple @ m @ np.linalg.inv(simple)).astype(np.int64)
    print("control", {str(k): dict(v) for k, v in orbit_table(simple @ simple.T, w, 6).items()})
    # -1 part of A5 under the outer automorphism (fixed algebra of the D type, SU(4) at level 2)
    e = np.eye(6, dtype=int)
    rts = [e[i] - e[j] for i in range(6) for j in range(6) if i != j]

    def out(x):
        return tuple(-np.array(x)[::-1])

    fixed = sum(out(x) == tuple(x) for x in rts)
    print(
        f"A5: {fixed} roots fixed by the flip; with lift -1 on them the fixed algebra has dimension"
    )
    print(
        (30 - fixed) // 2 + 3, "(SU(4) at level 2), and the odd part", (30 - fixed) // 2 + fixed + 2
    )
    return tested


# ------------------------------------------------------------------ roots of L


def short(kind, off, bound):
    """x = integers + off / U, x^2 <= bound; integer coordinates over U."""
    c = cartan(kind)
    r = np.linalg.cholesky(c.astype(float)).T
    n = len(c)
    x, left = np.zeros((1, n)), np.array([bound + 1e-7])
    for i in range(n - 1, -1, -1):
        tail = x[:, i + 1 :] @ r[i, i + 1 :] / r[i, i]
        w = np.sqrt(np.maximum(left, 0)) / r[i, i]
        lo = np.ceil(-w - tail - off[i] / U).astype(int)
        m = np.maximum(np.floor(w - tail - off[i] / U).astype(int) - lo + 1, 0)
        k = np.repeat(np.arange(len(x)), m)
        step = np.arange(len(k)) - np.repeat(np.cumsum(m) - m, m)
        x, left, tail = x[k], left[k], tail[k]
        x[:, i] = lo[k] + step + off[i] / U
        left = left - (r[i, i] * (x[:, i] + tail)) ** 2
    y = np.round(U * x).astype(np.int64)
    assert ((y - off) % U == 0).all()
    return y


class Left:
    """Roots of a left lattice: blocks, ternary glue code, optional order-2 shift and vectors to be
    orthogonal to (the plane of spacetime). nu: integer matrix on the 22 or 24 block coordinates."""

    def __init__(self, blocks, code, nu, delta=None, plane=()):
        self.off = np.cumsum([0] + [int(b[1:]) for b in blocks])
        n = self.off[-1]
        self.g = np.zeros((n, n), dtype=np.int64)
        for a, b, k in zip(self.off, self.off[1:], blocks, strict=False):
            self.g[a:b, a:b] = cartan(k)
        self.nu = np.array(nu, dtype=np.int64)
        gen = {"A2": [288, 144], "E6": [U // 3 * x for x in (4, 3, 5, 6, 4, 2)], "E8": [0] * 8}
        words = {(0,) * len(blocks)}
        for c in itertools.product(range(3), repeat=len(code)):
            if len(code):
                words.add(tuple((np.array(c) @ np.array(code) % 3).tolist()))
        cosets = [np.zeros(n, dtype=np.int64)]
        if delta is not None:
            cosets.append(np.array(delta, dtype=np.int64))
        found = []
        for j, d in enumerate(cosets):
            for w in words:
                acc, nrm = np.zeros((1, 0), dtype=np.int64), np.zeros(1, dtype=np.int64)
                for a, b, k, x in zip(self.off, self.off[1:], blocks, w, strict=False):
                    y, m = self.block(k, tuple((d[a:b] + int(x) * np.array(gen[k])).tolist()))
                    i1, i2 = np.nonzero(nrm[:, None] + m[None] <= 2 * U * U)
                    acc, nrm = np.hstack([acc[i1], y[i2]]), nrm[i1] + m[i2]
                acc = acc[nrm == 2 * U * U]
                if delta is not None and not j:
                    acc = acc[acc @ self.g @ cosets[1] % (U * U) == 0]
                found.append(acc)
        r = np.vstack(found)
        for t in plane:
            r = r[r @ self.g @ np.array(t) == 0]
        self.roots = r
        im = {tuple(x) for x in r.tolist()}
        assert len(im) == len(r) and all(tuple(x) in im for x in (r @ self.nu).tolist())

    cache: dict = {}

    @classmethod
    def block(cls, kind, off):
        """Every vector of norm <= 2 of the coset (first reduced by roots)."""
        if (kind, off) not in cls.cache:
            c, rt = cartan(kind), root_system(cartan(kind)) * U
            x = np.array(off, dtype=np.int64)
            while True:
                y = x - rt
                m = np.einsum("ni,ij,nj->n", y, c, y)
                if m.min() >= x @ c @ x:
                    break
                x = y[m.argmin()]
            y = short(kind, x, 2)
            cls.cache[kind, off] = y, np.einsum("ni,ij,nj->n", y, c, y)
        return cls.cache[kind, off]


def states(left, gens):
    """{2 alpha: [phases of the joint eigenstates, one per generator]}.
    gens: [(exchanges?, shift over U)]."""
    r, g = left.roots, left.g
    s = r @ left.nu
    par = np.einsum("ni,ij,nj->n", r, g, s) // (U * U) % 2
    out = defaultdict(list)
    dots = []
    for _, h in gens:
        h = np.array(h, dtype=np.int64)
        assert (h @ left.nu == h).all(), "shift not invariant"
        dots.append(r @ g @ h)
    for i, (x, y) in enumerate(zip(r.tolist(), s.tolist(), strict=True)):
        if x < y:  # one of each exchanged pair
            continue
        a = tuple(p + q for p, q in zip(x, y, strict=True))
        base = [Fr(int(d[i]), U * U) for d in dots]
        if x == y:
            out[a].append(tuple(t % 1 for t in base))
        else:  # the lift squares to (-1)^par on the pair
            root = Fr(int(par[i]), 4)
            for sg in (0, HALF):
                out[a].append(
                    tuple(
                        (t + (root + sg if ex else 0)) % 1
                        for t, (ex, _) in zip(base, gens, strict=True)
                    )
                )
    return out


def report(name, left, gens, chi, quiet=False):
    """chi: for each generator, its angles on the three planes."""
    st = states(left, gens)
    two = 2 * U * 2 * U  # keys are 2 alpha U
    nrm = {a: Fr(int(np.array(a) @ left.g @ np.array(a)), two) for a in st}
    zero = (Fr(0),) * len(gens)
    hidden = len(st.get((0,) * left.g.shape[0], []))
    lemma_bad = sum(len(st[a]) != 2 for a in st if nrm[a] == 1)
    eps = tuple(HALF if ex else Fr(0) for ex, _ in gens)
    pred = [all((v[i] - e) % 1 == 0 for v, e in zip(chi, eps, strict=True)) for i in range(3)]
    gauge = [a for a in st if zero in st[a] and any(a)]
    long = [a for a in gauge if nrm[a] == 1]
    seen = Counter()
    for a in long:
        seen[tuple(st[a].count(tuple(-v[i] % 1 for v in chi)) for i in range(3))] += 1
    comps = parts(left, long)
    other = charged(left, st, comps, chi)
    ok = not lemma_bad and all(k == tuple(map(int, pred)) for k in seen)
    row = {
        "model": name,
        "roots of L": len(left.roots),
        "charges of norm 1": sum(x == 1 for x in nrm.values()),
        "not two states": lemma_bad,
        "untwisted roots": len(gauge),
        "of level 2": len(long),
        "components of level 2": [len(c) for c in comps],
        "charged adjoints per plane": other,
        "reversed roots": hidden,
        "predicted per plane": list(map(int, pred)),
        "found per plane": {str(k): v for k, v in seen.items()},
        "agrees": ok,
    }
    if not quiet:
        print(json.dumps(row), flush=True)
    return row


def parts(left, rts):
    """Connected components of the norm-1 roots."""
    rest, out = set(rts), []
    x = {a: np.array(a) @ left.g for a in rts}
    while rest:
        grp = [rest.pop()]
        for a in grp:
            near = {b for b in rest if x[a] @ np.array(b)}
            rest -= near
            grp += near
        out.append(grp)
    return sorted(out, key=len)


def charged(left, st, comps, chi):
    """{factor: number per plane of untwisted chiral states with a root as weight that are also
    charged under something else}."""
    out = {}
    unit = 4 * U * U
    keys = np.array(list(st))
    for n, c in enumerate(comps):
        if len(c) not in (2, 6):
            continue
        t = np.array(c)
        w = keys @ left.g @ t.T  # 4 U^2 times the products
        same = (w == t[0] @ left.g @ t.T).all(1) & (keys != t[0]).any(1)
        cnt = [0, 0, 0]
        for k in keys[same].tolist():
            for i in range(3):
                cnt[i] += st[tuple(k)].count(tuple(-v[i] % 1 for v in chi))
        assert t[0] @ left.g @ t[0] == unit
        if any(cnt):
            out[f"A{1 if len(c) == 2 else 2} number {n}"] = cnt
    return out


# ------------------------------------------------------------------ models

FLIP = [5, 1, 4, 3, 2, 0]
TETRA = [[1, 0, 1, 1], [0, 1, 1, 2]]


def block_nu(blocks, perm, sign):
    off = np.cumsum([0] + [int(b[1:]) for b in blocks])
    nu = np.zeros((off[-1], off[-1]), dtype=np.int64)
    for i, k in enumerate(blocks):
        n = int(k[1:])
        f = range(n) if sign[i] == 1 else (FLIP if k == "E6" else [1, 0])
        for x, y in enumerate(f):
            nu[off[i] + x, off[perm[i]] + y] = 1
    return nu


def next_class(case, delta=None):
    at = 12 if case == "A" else 18
    return Left(
        ["E6"] * 4,
        TETRA,
        block_nu(["E6"] * 4, [1, 0, 2, 3], [1, 1, 1, -1]),
        delta,
        np.eye(24, dtype=int)[[at + 1, at + 3]],
    )


def s5c():
    """The definition of s5c_check_spectrum.py in block coordinates."""
    import sympy as sp

    d = json.loads((DATA / "s5c_check_definition.json").read_text())
    co, form, sig, h, ib = (
        sp.Matrix([[sp.Rational(t) for t in r] for r in d[k]])
        for k in ("coords", "form", "new", "h", "ibasis")
    )
    inv = form * co.T * (co * form * co.T).inv()
    act = (inv * sig * co)[:24, :24] + sp.eye(24) - (inv * co)[:24, :24]
    rep = sp.Matrix([[sp.Rational(x, 2) for x in (2, 1, 1, 1, 0, 0, 0, 0, 0, 0, 1, 0, 0, 1)]])
    delta, h = rep * ib * co * U, h * co * U
    assert not any(delta[24:]) and all(x.is_integer for x in [*act, *delta, *h[:24]])
    k = (sp.eye(24) - (inv * co)[:24, :24]).rowspace()
    k = [[int(24 * x) for x in v] for v in k]
    lt = Left(["E6"] * 4, TETRA, act.tolist(), [int(x) for x in delta[:24]], k)
    return lt, [int(x) for x in h[:24]]


def matched(left, h):
    """6 h in I and 3 h^2 integer (h over U)."""
    x = left.roots @ left.g @ h
    return (6 * x % (U * U) == 0).all() and 3 * (h @ left.g @ h) % (U * U) == 0


def own():
    rows = []
    lt, h = s5c()
    rows.append(report("S5c, Z6-II", lt, [(1, h)], [Z6II]))
    nc = json.loads((DATA / "e6_next_class.json").read_text())
    agree = Counter()
    for part in ("direct", "order-2 quotients"):
        for i, r in enumerate(nc[part]):
            d = None if "18 delta" not in r else [24 * x for x in r["18 delta"]]
            lt = next_class(r["case"], d)
            out = report(
                f"next-class {part} {i} {r['case']} {r['twist']}",
                lt,
                [(1, [24 * x for x in r["18 h"]])],
                [{"Z6-I": Z6I, "Z6-II": Z6II}[r["twist"]]],
                quiet=i > 0,
            )
            rows.append(out)
            # the published spectra: adjoints with sector 0, level-2 factors
            pub = [("0" in v) for k, v in r["adjoints by sector"] if k.endswith("_2")]
            lev = sum(k.endswith("_2") for k, _ in r["adjoints by sector"])
            size = {"A1_2": 2, "A2_2": 6, "A3_2": 12, "A4_2": 20, "A5_2": 30}
            want = sorted(size[k] for k, _ in r["adjoints by sector"] if k.endswith("_2"))
            got = sorted(out["components of level 2"])
            # norm-1 roots of a level-1 B_n (orthogonal pairs) or C_3 (twelve)
            opts = [want]
            for k, _ in r["adjoints by sector"]:
                if k.startswith("B/C"):
                    n = int(k[3])
                    opts = [o + e for o in opts for e in ([2] * n, [12] if n == 3 else [2] * n)]
            want = next((sorted(o) for o in opts if sorted(o) == got), want)
            agree[(want == got, set(pub) == {any(out["predicted per plane"])}, lev > 0)] += 1
    print(
        "next-class against its published spectra (factors, sector-0 adjoints equal; level 2):",
        dict(agree),
    )
    assert all(k[0] and k[1] for k in agree)
    return rows + at_rest()


def models(sib=None, a2c=None):
    rows = own() + (foreign(sib, a2c) if sib else [])
    print("models:", len(rows), "all agree:", all(r["agrees"] for r in rows))
    octets = sum(any(k.startswith("A2") for k in r["charged adjoints per plane"]) for r in rows)
    print("models with an untwisted octet of level 2 that carries other charges:", octets)


def foreign(sib, a2c):
    rows = []
    fields = json.loads(Path(sib).read_text(encoding="utf8"))
    for key in ("A6", "A6_t1_l2", "A8_t2_l1"):
        d = fields[key]["definition"]
        lt = next_class(d["case"])
        h, s = ([2 * x for x in d[k]] for k in ("216 h", "216 s"))
        rows.append(
            report(f"Z3 x Z6 {key}", lt, [(1, h), (0, s)], [Z3, (Fr(0), Fr(1, 3), Fr(-1, 3))])
        )
        tw = Counter()
        for f in fields[key]["fields"]:
            w = f["SM weight (l1, l2, 2T3, 6Y)"]
            if w[3] == 0 and tuple(w[:3]) in ((1, 1, 0), (0, 0, 2)):
                tw[str(w[:3]), str(f["sector"]), "charged" if any(f["U1"]) else "neutral"] += 1
        print(
            "   published adjoint highest weights by sector:",
            {" ".join(k): v for k, v in tw.items()},
        )
    defs = json.loads(Path(a2c).read_text(encoding="utf8"))
    phi = Fr(1, 3), Fr(-1, 3), Fr(0)
    both = tuple(a + b for a, b in zip(Z6I, phi, strict=True))
    tot, content = Counter(), Counter()
    for m in defs["models"]:
        c = defs["cases"][str(m["case"])]
        blocks = [{"8": "E8", "6": "E6", "2": "A2"}[x] for x in c["blocks"]]
        lt = Left(blocks, c["code"], block_nu(blocks, c["perm"], c["sign"]))
        best = m["content row"] in defs["best"]
        gens = [(1, m["432 h"]), (0, m["432 s"])]
        out = report(f"a2cubed row {m['content row']}", lt, gens, [Z6I, phi], quiet=not best)
        rows.append(out)
        tot[out["agrees"], tuple(out["predicted per plane"]), out["reversed roots"] > 0] += 1
        t = m.get("content [left, conjugate]")
        if t is not None:
            content["octets" if "(1, 1, 0, 0)" in t else "no octets"] += 1
        if best:  # control: only the element theta phi, of type Z6-II, which exchanges
            hs = [a + b for a, b in zip(m["432 h"], m["432 s"], strict=True)]
            rows.append(report("   control: cyclic group of theta phi", lt, [(1, hs)], [both]))
            print(
                "   published octets, weak triplets:", t.get("(1, 1, 0, 0)"), t.get("(0, 0, 2, 0)")
            )
    print("a2cubed, 78 models (agrees, prediction, reversed roots):", dict(tot), dict(content))
    return rows


def at_rest(tries=4000):
    """Z2 x Z6-II: x = (exchange; 1), eta = (shift h; Z6-II). Seeded search of one
    level-matched h that keeps an SU(3) and an SU(2) of level 2. Control: the cyclic group of
    x eta with the same h."""
    lt = next_class("A")
    rng = np.random.default_rng(1)
    met = lt.g[:6, :6]
    e6 = root_system(met)
    for _ in range(tries):
        u = rng.integers(-3, 4, 6) * (U // 6)
        keep = (e6 @ met @ u % U == 0).sum()
        if keep not in (8, 10, 14):
            continue
        t = np.zeros(6, dtype=np.int64)
        for _ in range(200):
            v = rng.integers(-3, 4, 6)
            v = (v + v[FLIP]) * (U // 6)
            c = rng.integers(-3, 4, 6) * (U // 6)
            # c orthogonal to the plane of nodes 2, 4 of block 2
            if (met[[1, 3]] @ c).any():
                continue
            h = np.r_[u, u, c, v + t]
            if not matched(lt, h):
                continue
            out = report(
                "Z2 x Z6-II, exchange at rest, 432 h = " + str(h.tolist()),
                lt,
                [(1, [0] * 24), (0, h)],
                [(Fr(0),) * 3, Z6II],
                quiet=True,
            )
            if 6 in out["components of level 2"] and 2 in out["components of level 2"]:
                levels(lt, h)
                print(json.dumps(out))
                return [out, report("   control: cyclic group of x eta", lt, [(1, h)], [Z6II])]
    raise RuntimeError("no shift found")


def levels(lt, h):
    """Level matching n (E_L - E_R) in Z of every element x^a eta^k on its lowest state."""
    h2 = Fr(int(h @ lt.g @ h), U * U)
    for a in range(2):
        for k in range(6):
            n = 6 // gcd(k, 6)
            n = n * 2 // gcd(n, 2) if a else n
            v = [k * t % 1 for t in Z6II]
            right = -HALF + sum(min(t, 1 - t) for t in v) / 2
            diff = -1 + (HALF if a else 0) + k * k * h2 / 2 - right
            assert (n * diff).denominator == 1 or (n * (diff + HALF)).denominator == 1, (a, k, diff)


# ------------------------------------------------------------------ groups


def groups():
    """For every sign character eps != 1: planes with chi_i = eps, and whether some exchanging
    element turns a plane by 180 degrees."""
    std = {
        "Z2 x Z2": (2, 2, (1, 0, 1), (0, 1, 1)),
        "Z2 x Z4": (2, 4, (1, 0, 1), (0, 1, 3)),
        "Z2 x Z6": (2, 6, (1, 0, 1), (0, 1, 5)),
        "Z2 x Z6'": (2, 6, (1, 0, 1), (1, 1, 4)),
        "Z3 x Z3": (3, 3, (1, 0, 2), (0, 1, 2)),
        "Z3 x Z6": (3, 6, (1, 0, 2), (0, 1, 5)),
        "Z4 x Z4": (4, 4, (1, 0, 3), (0, 1, 3)),
        "Z6 x Z6": (6, 6, (1, 0, 5), (0, 1, 5)),
    }
    cyc = {
        "Z3": (3, (1, 1, 1)),
        "Z4": (4, (1, 1, 2)),
        "Z6-I": (6, (1, 1, 4)),
        "Z6-II": (6, (1, 2, 3)),
        "Z8-I": (8, (1, 2, 5)),
        "Z8-II": (8, (1, 3, 4)),
        "Z12-I": (12, (1, 4, 7)),
        "Z12-II": (12, (1, 5, 6)),
    }
    table = {k: (n, 1, a, (0, 0, 0)) for k, (n, a) in cyc.items()} | std
    for name, (n, m, a, b) in table.items():
        assert sum(a) % n == 0 and sum(b) % m == 0
        res = {}
        for x, y in itertools.product(range(2), repeat=2):
            if (x, y) == (0, 0) or (x and n % 2) or (y and m % 2):
                continue
            va, vb = [Fr(t, n) for t in a], [Fr(t, m) for t in b]
            planes = [
                i + 1
                for i in range(3)
                if (va[i] - Fr(x, 2)) % 1 == 0 and (vb[i] - Fr(y, 2)) % 1 == 0
            ]
            half = any(
                (p * va[i] + q * vb[i]) % 1 == HALF
                for p in range(n)
                for q in range(m)
                for i in range(3)
                if (p * x + q * y) % 2
            )
            key = f"eps = ({'-' if x else '+'}, {'-' if y else '+'})"
            res[key] = f"forced in plane {planes}" if planes else "free"
            res[key] += ", half turn in an exchanging element" if half else ""
        print(name, res or "no sign character: exchange only at rest, free")


if __name__ == "__main__":
    assert isqrt(U * U) == U
    {"lemma": lemma, "groups": groups, "models": models}[sys.argv[1]](*sys.argv[2:])
