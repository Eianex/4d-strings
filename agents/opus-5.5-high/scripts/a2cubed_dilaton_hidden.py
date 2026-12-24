"""Hidden non-abelian groups of the 78 integral-charge models of a2cubed (task a2cubed-dilaton).

Input: definitions of the author, the plane order and torsion with difference zero in
a2cubed_check.jsonl, the spectra of a2cubed_check_engine.py (task a2cubed-check).
Hidden roots = massless charged vectors without Standard Model (SM) charge, in their own factor or
inside a larger one.
matter      Dynkin labels of all chiral multiplets under SM x hidden, T, b = 3 C - sum T.
controls    sum T q = k Tr q / 24 on all charges; even number of doublets of each hidden SU(2).
best case   for each hidden factor alone (the others broken): multiplets R and R* cancel; what is
            left is chiral under SM x factor and no mass can remove it.
condensates every product H of simple subgroups of the hidden group (regular ones, the principal
            SU(2) of SU(3), Sp(4) of SU(4), diagonals of equal factors): H can be gapped with the SM
            whole iff all its matter is vector-like under SM x H and no pseudo-real
            representation comes an odd number of times. Largest number of factors of a
            gappable H = largest possible number of condensates, a necessary condition only.
Run: PYTHONPATH=<dir of the a2cubed_check_*.py>;agents/opus-5.5-high/scripts python FILE
     DEFINITIONS.json CHECK.jsonl [OUT.json] [ROWS]
"""

import itertools
import json
import sys
from collections import Counter
from fractions import Fraction as Fr

import a2cubed_check_models as cm
import numpy as np

CASIMIR = {"A1": 2, "A2": 3, "A3": 4, "C2": 3}
DIFF = "difference with the author's index, all charges"
CARTAN = {"A1": [[2]], "A2": [[2, -1], [-1, 2]], "A3": [[2, -1, 0], [-1, 2, -1], [0, -1, 2]],
          "C2": [[2, -1], [-2, 2]]}  # C2: first root short; long root = second


def simple_system(lat, roots):
    """[(type, simple roots in Dynkin order)] of a set of roots (integers over 432)."""
    if not len(roots):
        return []
    rng = np.random.default_rng(1).normal(size=22)
    pos = [r for r in roots if float(lat.ip(r, rng)) > 0]
    have = {tuple(r) for r in pos}
    simple = [r for r in pos
              if not any(tuple(r - p) in have for p in pos)]
    left, out = list(range(len(simple))), []
    g = lat.ip(np.array(simple, float), np.array(simple, float))
    while left:
        comp = [left.pop()]
        for i in comp:
            near = [j for j in left if abs(g[i, j]) > 1e-3]
            comp += near
            left = [j for j in left if j not in near]
        ends = [i for i in comp if sum(abs(g[i, j]) > 1e-3 for j in comp) <= 2]
        assert len(comp) <= 3
        order = [ends[0]]
        while len(order) < len(comp):
            order.append(next(j for j in comp if j not in order and abs(g[order[-1], j]) > 1e-3))
        lens = {round(g[i, i]) for i in comp}
        assert len(lens) == 1, "not simply laced"
        out.append((f"A{len(comp)}", np.array([simple[i] for i in order])))
    n = {"A1": 2, "A2": 6, "A3": 12}
    assert sum(n[t] for t, _ in out) == len(roots)
    return sorted(out, key=lambda x: x[0])


def labels(lat, q, s):
    v = 2 * lat.ip(q, s.astype(float)) / np.einsum("ni,ij,nj->n", s, lat.gram, s)
    k = np.round(v).astype(int)
    assert np.abs(v - k).max(initial=0) < 1e-6
    return k


# ------------------------------------------------------------ representations of a product
CACHE = {}


def weights(kind, top):
    """{weight: multiplicity} of an irreducible representation (Freudenthal)."""
    if (kind, top) in CACHE:
        return CACHE[kind, top]
    c = np.array(CARTAN[kind])
    n = len(c)
    d = np.array([1, 2]) if kind == "C2" else np.ones(n, int)         # root length^2 / shortest
    met = np.linalg.inv(c.astype(float)) * d / 2                    # weight.weight, labels
    roots = {tuple(r) for r in c}
    pos = set(roots)
    while True:                                                       # positive roots
        new = set()
        for r in pos:
            for i in range(n):
                p = 0
                t = np.array(r) - c[i]
                while tuple(t) in pos:
                    p, t = p + 1, t - c[i]
                if p - r[i] > 0 and tuple(np.array(r) + c[i]) not in pos and r != tuple(c[i]):
                    new.add(tuple(np.array(r) + c[i]))
        if not new:
            break
        pos |= new
    rho, lam = np.ones(n), np.array(top)
    ref = (lam + rho) @ met @ (lam + rho)
    out, layer = {top: 1}, [top]
    while layer:
        nxt = {tuple(np.array(w) - c[i]) for w in layer for i in range(n)}
        layer = []
        for w in nxt:
            v = np.array(w)
            den = ref - (v + rho) @ met @ (v + rho)
            if den < 1e-9:
                continue
            tot = 0.0
            for a in pos:
                k = 1
                while tuple(v + k * np.array(a)) in out:
                    x = v + k * np.array(a)
                    tot += 2 * out[tuple(x)] * (x @ met @ np.array(a))
                    k += 1
            m = round(tot / den)
            assert abs(tot / den - m) < 1e-6
            if m:
                out[w] = m
                layer.append(w)
    CACHE[kind, top] = out
    return out


def decompose(kinds, table):
    """{highest weight + rest: number} of {(labels of the factors ..., rest): number}; signed."""
    cuts = np.cumsum([0] + [len(CARTAN[k]) for k in kinds])
    height = np.concatenate([np.linalg.inv(np.array(CARTAN[k], float)).sum(1) for k in kinds])
    raw, out = {k: v for k, v in table.items() if v}, {}
    n = cuts[-1]
    while raw:
        top = max(raw, key=lambda k: (round(float(np.dot(k[:n], height)), 6), k))
        m = raw[top]
        assert min(top[:n]) >= 0, (top, m)
        out[top] = m
        parts = [weights(k, tuple(top[a:b]))
                 for k, a, b in zip(kinds, cuts, cuts[1:], strict=False)]
        for c in itertools.product(*(p.items() for p in parts)):
            w = (*itertools.chain(*(x[0] for x in c)), *top[n:])
            left = raw.get(w, 0) - m * int(np.prod([x[1] for x in c]))
            if left:
                raw[w] = left
            else:
                raw.pop(w, None)
    return out


def index_t(kind, top):
    """T = sum over weights of (label of a long root)^2 / 4."""
    return sum(Fr(m * w[-1] ** 2, 4) for w, m in weights(kind, tuple(top)).items())


# ------------------------------------------------------------ subgroups
def options(i, kind):
    """Subgroups of one factor: lists of (type, embedding index, matrix labels -> labels)."""
    e = {"A1": [[1]], "A2": [[1, 0], [0, 1]], "A3": [[1, 0, 0], [0, 1, 0], [0, 0, 1]]}
    out = [[(kind, 1, e[kind])]]
    if kind == "A2":
        out += [[("A1", 1, [[1, 0]])], [("A1", 4, [[2, 2]])]]
    if kind == "A3":
        out += [[("A2", 1, [[1, 0, 0], [0, 1, 0]])], [("C2", 1, [[1, 0, 1], [0, 1, 0]])],
                [("A1", 1, [[1, 0, 0]]), ("A1", 1, [[0, 0, 1]])], [("A1", 1, [[1, 0, 0]])],
                [("A1", 2, [[1, 0, 1]])], [("A1", 4, [[2, 2, 0]])], [("A1", 10, [[3, 4, 3]])]]
    return [[(k, n, [(i, m)]) for k, n, m in o] for o in [[], *out]]


def partitions(items):
    if not items:
        yield []
        return
    a, rest = items[0], items[1:]
    for p in partitions(rest):
        yield [[a], *p]
        for i, b in enumerate(p):
            if b[0][0] == a[0]:
                yield [*p[:i], [a, *b], *p[i + 1:]]


def subgroups(kinds, levels):
    """[(type, level, [(factor, matrix)])] for every product H. For A2 also the diagonal with one
    factor conjugated."""
    for pick in itertools.product(*(options(i, k) for i, k in enumerate(kinds))):
        flat = [x for o in pick for x in o]
        for p in partitions(flat):
            var = []
            for b in p:
                flips = itertools.product(*([[1, -1]] * (len(b) - 1))) if b[0][0] == "A2" else [()]
                here = []
                for f in flips:
                    m = [(i, np.array(mm)[::-1] if s < 0 else np.array(mm))
                         for (_, _, e), s in zip(b, (1, *f, *[1] * len(b)), strict=False)
                         for i, mm in e]
                    here.append((b[0][0], sum(n * levels[e[0][0]] for _, n, e in b), m))
                var.append(here)
            for c in itertools.product(*var):
                yield list(c)


def gappable(h, sm, hid, num, neutral=False):
    """Is all matter charged under H vector-like under SM x H? sm, hid: weights; num: numbers.
    neutral: only demand it of the matter with SM charge."""
    col = [sum(hid[i] @ m.T for i, m in e) for _, _, e in h]
    lab = np.hstack([*col, sm])
    n = sum(c.shape[1] for c in col)
    net = Counter()
    for w, c in zip(lab.tolist(), num, strict=True):
        if any(w[:n]):
            net[tuple(w)] += c
            net[tuple(-x for x in w)] -= c
    if any(v for k, v in net.items() if not neutral or any(k[n:])):
        return False
    if neutral:
        return True
    # a pseudo-real representation has no mass of its own: an odd number leaves one massless
    raw = Counter()
    for w, c in zip(lab.tolist(), num, strict=True):
        raw[tuple(w)] += c
    kinds = [k for k, _, _ in h] + ["A2", "A1"]
    cuts = np.cumsum([0] + [len(CARTAN[k]) for k in kinds])
    odd = [a for k, a in zip(kinds, cuts, strict=False) if k in ("A1", "C2")]
    for t, c in decompose(kinds, raw).items():
        real = t[-1] == 0 and all(
            tuple(t[a:b]) == tuple(t[a:b])[::-1]
            for k, a, b in zip(kinds, cuts, cuts[1:], strict=False) if k in ("A2", "A3"))
        if any(t[:n]) and real and c % 2 and sum(t[a] for a in odd) % 2:
            return False
    return True


def analyse(sp, fr):
    lat = sp.lat
    a, b, w, f = fr
    y = f - (4 * a + 2 * b) / 3 - w
    s_sm = np.array([np.round(v * cm.U).astype(int) for v in (a, b, w)])
    roots = np.array([q for q in sp.gauge if any(q)])
    dot = np.abs(np.stack([lat.ip(roots / cm.U, v) for v in (a, b, w, y)])).max(0)
    comp = simple_system(lat, roots[dot < 1e-6])
    q = np.array(list(sp.chiral), float)
    num = list(sp.chiral.values())
    y6 = 6 * lat.ip(q, y) / cm.U
    assert np.abs(y6 - np.round(y6)).max() < 1e-4
    sm = np.hstack([labels(lat, q, s_sm), np.round(y6).astype(int)[:, None]])
    hid = [labels(lat, q, s) for _, s in comp]
    kinds = [k for k, _ in comp]
    level = []
    for _, s in comp:
        lv = 2 * cm.U**2 / float(lat.ip(s[0].astype(float), s[0].astype(float)))
        assert abs(lv - round(lv)) < 1e-6
        level.append(round(lv))
    # rational coordinates for the Green-Schwarz control
    qi = np.array(list(sp.chiral), dtype=object)
    nu = np.array(num, dtype=object)
    tr = nu @ qi
    out = {"hidden": [f"{k} level {n}" for k, n in zip(kinds, level, strict=True)], "factors": []}
    order = ["A2", "A1"]

    def table(cols):
        """Counter over (labels of the columns' groups, colour, weak, 6Y)."""
        t = Counter()
        for x, c in zip(np.hstack([*cols, sm]).tolist(), num, strict=True):
            t[tuple(x)] += c
        return t

    full = decompose([*kinds, *order], table(hid))
    out["matter charged under hidden groups (hidden labels; colour, weak, 6Y)"] = {
        str(k): v for k, v in sorted(full.items()) if any(k[:sum(h.shape[1] for h in hid)])}
    for i, (k, lv) in enumerate(zip(kinds, level, strict=True)):
        n = hid[i].shape[1]
        one = decompose([k, *order], table([hid[i]]))
        dim = {t: sum(weights("A2", t[n:n + 2]).values()) * (t[n + 2] + 1) for t in one}
        tt = sum(c * dim[t] * index_t(k, t[:n]) for t, c in one.items())
        lhs = sum((Fr(int(x) ** 2 * c, 4) * v
                   for x, c, v in zip(hid[i][:, -1], num, qi, strict=True)),
                  np.array([Fr(0)] * 22, dtype=object))
        gs = all(u == Fr(lv * int(v), 24) for u, v in zip(lhs, tr, strict=True))
        left, half = {}, 0
        for t, c in one.items():
            if not any(t[:n]):
                continue
            bar = (*t[:n][::-1], t[n + 1], t[n], t[n + 2], -t[n + 3])
            if bar != t:
                e = max(c - one.get(bar, 0), 0)
            else:
                e = c % 2 if k == "A1" and (t[0] + t[n + 2]) % 2 else 0      # pseudo-real
            if e:
                left[t] = e
            if k == "A1" and t[0] % 2:
                half += c * dim[t]
        tl = sum(c * dim[t] * index_t(k, t[:n]) for t, c in left.items())
        out["factors"].append({
            "group": k, "level": lv, "sum T": str(tt), "b all": str(3 * CASIMIR[k] - tt),
            "chiral rest (labels; colour, weak, 6Y)": {str(t): c for t, c in sorted(left.items())},
            "sum T rest": str(tl), "b best": str(3 * CASIMIR[k] - tl),
            "Green-Schwarz exact": gs, "even number of doublets": half % 2 == 0,
            "gappable alone": gappable([(k, lv, [(i, np.eye(n, dtype=int))])], sm, hid, num)})
    best, found, seen, loose = 0, [], 0, set()
    for h in subgroups(kinds, level):
        if not h:
            continue
        seen += 1
        if len(h) > 1 and gappable(h, sm, hid, num, True) and not gappable(h, sm, hid, num):
            loose.add(" x ".join(sorted(f"{k} level {lv}" for k, lv, _ in h)))
        if len(h) < best:
            continue
        if gappable(h, sm, hid, num):
            if len(h) > best:
                best, found = len(h), []
            found.append([[k, lv, [[i, m.tolist()] for i, m in e]] for k, lv, e in h])
    out |= {"subgroups tried": seen, "most condensates": best, "examples": found,
            "products chiral only in SM-neutral matter": sorted(loose)}
    return out


def main(defs, check, out=None, rows=None):
    chk = [json.loads(x) for x in open(check, encoding="utf8")]
    want = set(map(int, rows.split(","))) if rows else None
    d = json.load(open(defs, encoding="utf8"))
    fam = next(v for v in d.values() if isinstance(v, list) and len(v) > 20)
    res = []
    for c in chk:
        if want and c["row"] not in want:
            continue
        for r in c["models"]:
            if r.get(DIFF) != 0:
                continue
            tag = (r["order"],), (r["torsion"],), (0,)
            _, _, mod, fr = next(iter(cm.models(defs, c["row"], *tag)))
            sp = cm.Spectrum(mod)
            x = {"row": c["row"], "content": fam[c["row"]]["content row"], "case": c["case"],
                 "order, torsion": [r["order"], r["torsion"]],
                 "Tr q nonzero": any(np.array(list(sp.chiral.values()), dtype=object)
                                     @ np.array(list(sp.chiral), dtype=object)),
                 "multiplets by (l1, l2, 2T, 6Y)": r["content"], **analyse(sp, fr)}
            res.append(x)
            print(x["row"], x["content"], x["order, torsion"], "|", ", ".join(
                f"{g['group']}_{g['level']} b {g['b all']} -> {g['b best']}"
                f"{' ok' if g['gappable alone'] else ''}"
                f"{'' if g['Green-Schwarz exact'] and g['even number of doublets'] else ' BAD'}"
                for g in x["factors"]), "| condensates", x["most condensates"], len(x["examples"]),
                f"{cm.memory():.0f} MB", flush=True)
    if out and out != "-":
        with open(out, "w", encoding="utf8", newline="\n") as fo:
            text = ",\n".join(json.dumps(x, separators=(",", ":")) for x in res)
            fo.write("[\n" + text + "\n]\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
