# ruff: noqa: E501, B023, B008
"""0D0A9B9832EE, character 41: second code for the point of real-w (task real-w-second). Part 1: the stored table of exact cubic and quartic numbers.

Uses the committed field list, my rules G, S, H, P, N (b565_second_terms) and the stored file real_w_0D0A9B9832EE.json (numbers of the first code). Imports nothing of the first code.
  table STORED.json OUT_DIR    (a) identification of the 218 field numbers of the stored table with the states of the field list, from the table alone;
                               (b) gauge identities with unknown generators, their algebra, and the sign of every entry flipped in turn.
Memory: stops itself above 190 MB of private bytes (b565_second_terms.guard).
"""

import itertools
import json
import sys
from collections import Counter, defaultdict
from math import factorial
from pathlib import Path

import b565_second_terms as bt

bt.FIELDS = "a2cubed_0D0A9B9832EE_fields.json"
import numpy as np  # noqa: E402

say = bt.say
MASK = bt.MASK


def classes(c):
    """States with the same labels (charges, sector, momenta) cannot be told apart by any rule: one class."""
    key = [(*c.q[i].tolist(), *c.n[i].tolist(), *c.r[i].tolist(), *c.pr[i].tolist(), *c.ro[i].tolist(), *c.odd[i].tolist()) for i in range(len(c.q))]
    order = {}
    for i, k in enumerate(key):
        order.setdefault(k, []).append(i)
    return list(order.values())


def allowed(c, cls):
    """Multisets of 3 and of 4 classes allowed by G, S, H, P, N (representatives)."""
    rep = np.array([v[0] for v in cls])
    h = c.hq[rep] & MASK
    n = len(rep)
    ii, jj = np.triu_indices(n)
    hp = (h[ii] + h[jj]) & MASK
    o = np.argsort(hp, kind="stable")
    hp, ii, jj = hp[o], ii[o], jj[o]
    out = {}
    want = (-h) & MASK
    lo, hi = np.searchsorted(hp, want, "left"), np.searchsorted(hp, want, "right")
    t3 = [(ii[p], jj[p], k) for k in range(n) for p in range(lo[k], hi[k]) if jj[p] <= k]
    want = (-hp) & MASK
    lo, hi = np.searchsorted(hp, want, "left"), np.searchsorted(hp, want, "right")
    t4 = []
    for a in np.flatnonzero(hi > lo):
        for p in range(lo[a], hi[a]):
            if jj[p] <= ii[a]:
                t4.append((ii[p], jj[p], ii[a], jj[a]))
        if a % 4096 == 0:
            bt.guard()
    for name, t in (("3", t3), ("4", t4)):
        t = np.array(sorted(set(t)), dtype=np.int64).reshape(-1, int(name))
        ok, _, why = c.rules(rep[t])
        out[name] = {tuple(int(x) for x in row) for row in t[ok]}
        say(f"degree {name}: multisets of classes with zero charge {len(t)}, allowed by G, S, H, P, N {len(out[name])}, first failing rule {dict(why)}")
    return out["3"], out["4"]


class Match:
    """Assign a class to every field number of the table so that every stored monomial is an allowed multiset."""

    def __init__(self, mons, h3, h4, cap, limit=4000):
        self.mons, self.cap, self.limit = mons, cap, limit
        self.h = {3: h3, 4: h4}
        self.idx = {3: defaultdict(set), 4: defaultdict(set)}
        for k in (3, 4):
            for t in self.h[k]:
                for r in range(1, k):
                    for sub in set(itertools.combinations(range(k), r)):
                        rest = tuple(t[i] for i in range(k) if i not in sub)
                        self.idx[k][tuple(t[i] for i in sub)].add(rest)
            bt.guard()
        self.of = defaultdict(list)
        for m, mon in enumerate(mons):
            for a in set(mon):
                self.of[a].append(m)
        self.sols, self.nodes = [], 0

    def push(self, asg, dom, use, a, x):
        """Assign and propagate. Returns False on contradiction."""
        todo = [(a, x)]
        while todo:
            a, x = todo.pop()
            if a in asg:
                if asg[a] != x:
                    return False
                continue
            if use[x] >= self.cap[x]:
                return False
            asg[a] = x
            use[x] += 1
            for m in self.of[a]:
                mon = self.mons[m]
                k = len(mon)
                done = tuple(sorted(asg[b] for b in mon if b in asg))
                free = [b for b in mon if b not in asg]
                if not free:
                    if done not in self.h[k]:
                        return False
                    continue
                rests = self.idx[k].get(done, ())
                if not rests:
                    return False
                fs = sorted(set(free))
                if len(fs) == 1:
                    cand = {r[0] for r in rests if len(set(r)) == 1} if len(free) > 1 else {r[0] for r in rests}
                else:
                    cand = None
                    for b in fs:
                        cb = {v for r in rests for v in r}
                        dom[b] = dom[b] & cb if b in dom else cb
                        if not dom[b]:
                            return False
                    continue
                b = fs[0]
                dom[b] = dom[b] & cand if b in dom else cand
                if not dom[b]:
                    return False
                if len(dom[b]) == 1:
                    todo.append((b, next(iter(dom[b]))))
        return True

    def search(self, asg, dom, use):
        self.nodes += 1
        if self.nodes % 2000 == 0:
            bt.guard()
        if len(self.sols) >= self.limit:
            return
        open_ = [b for b in dom if b not in asg]
        if not open_:
            rest = [a for a in self.of if a not in asg]
            if rest:
                a = max(rest, key=lambda b: len(self.of[b]))
                opts = [x for x in range(len(self.cap)) if use[x] < self.cap[x]]
            else:
                self.sols.append(dict(asg))
                return
        else:
            a = min(open_, key=lambda b: len(dom[b]))
            opts = sorted(dom[a])
        for x in opts:
            a2, d2, u2 = dict(asg), {k: set(v) for k, v in dom.items()}, list(use)
            if self.push(a2, d2, u2, a, x):
                self.search(a2, d2, u2)
            if len(self.sols) >= self.limit:
                return


def load_table(path):
    d = json.loads(Path(path).read_text())
    cub = [(tuple(m), complex(re, im)) for m, re, im in d["C3"]]
    qua = [(tuple(m), complex(v)) for m, v in d["lambda"]]
    return d, cub, qua


def weight(mon, z):
    """Coefficient of the monomial in W as a polynomial: the stored number over the factorials of repeated fields."""
    return z / np.prod([factorial(v) for v in Counter(mon).values()])


def ward(mons, links):
    """Per monomial: its contribution to the gauge identity, {target monomial: {link index: number}}."""
    by = defaultdict(list)
    for li, (j, i) in enumerate(links):
        by[j].append((li, i))
    out = []
    for mon, z in mons:
        w, con = weight(mon, z), defaultdict(lambda: defaultdict(complex))
        for j, e in Counter(mon).items():
            rest = list(mon)
            rest.remove(j)
            for li, i in by.get(j, ()):
                con[tuple(sorted([*rest, i]))][li] += w * e
        out.append(con)
    return out


def assemble(cons, n, skip=None, flip=None):
    rows = {}
    for a, con in enumerate(cons):
        s = 0.0 if a == skip else (-1.0 if a == flip else 1.0)
        for t, d in con.items():
            r = rows.setdefault(t, np.zeros(n, complex))
            for li, v in d.items():
                r[li] += s * v
    return np.array(list(rows.values())).reshape(-1, n), list(rows)


def table(stored, out, export=None):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    c = bt.Content()
    d, cub, qua = load_table(stored)
    cls = classes(c)
    cap = [len(v) for v in cls]
    res = {"states": len(c.q), "classes of states with equal labels": len(cls), "classes with more than one state": [[len(v), [list(c.id[i]) for i in v]] for v in cls if len(v) > 1],
           "stored cubics, quartics": [len(cub), len(qua)], "stored zeros (cubic, quartic)": [sum(abs(z) < 1e-9 for _, z in cub), sum(abs(z) < 1e-9 for _, z in qua)]}
    h3, h4 = allowed(c, cls)
    res["multisets of classes allowed by G, S, H, P, N (3, 4)"] = [len(h3), len(h4)]
    mons = [m for m, _ in cub] + [m for m, _ in qua]
    mt = Match(mons, h3, h4, cap)
    first = max(mt.of, key=lambda b: len(mt.of[b]))
    mt.search({}, {first: set(range(len(cls)))}, [0] * len(cls))
    say("identifications found", len(mt.sols), "nodes", mt.nodes)
    res["identifications found (search stopped at 4000)"] = len(mt.sols)
    res["field numbers that appear in no stored monomial"] = sorted(set(range(len(c.q))) - set(mt.of))
    if not mt.sols:
        (out / "table.json").write_text(json.dumps(res, indent=1))
        return
    sol = mt.sols[0]
    if export:                                                                          # a fresh table: its fields are tied to labels with charges by the exporter
        ex = load_export(export)
        qof = {x["name"]: tuple(x["charges"]) for x in ex["labels"]}
        one = ex["label of one field (label: field of the fresh table, phase)"]
        good = [s_ for s_ in mt.sols if all(tuple(c.q[cls[s_[k]][0]]) == qof[n] for n, (k, _, _) in one.items() if k in s_)]
        res["identifications that give every label its charges"] = len(good)
        sol = good[0]
    np.save(out / "sols.npy", np.array([[cls[s_[a]][0] if a in s_ else -1 for a in range(len(c.q))] for s_ in mt.sols], dtype=np.int16))
    diff = [sorted(a for a in sol if s[a] != sol[a]) for s in mt.sols[1:]]
    res["fields whose class differs between identifications"] = sorted({a for dd in diff for a in dd})
    res["number of fields whose class differs between identifications"] = len(res["fields whose class differs between identifications"])
    res["identifications that move a field to a state of another Standard Model type"] = sum(any(c.name[c.id[cls[s_[a]][0]]] != c.name[c.id[cls[sol[a]][0]]] for a in sol) for s_ in mt.sols[1:])
    used = Counter()
    state = {}
    for a in sorted(sol):
        state[a] = cls[sol[a]][used[sol[a]]]
        used[sol[a]] += 1
    left = [i for v in cls for i in v if i not in set(state.values())]
    res["states left for the fields that appear nowhere"] = [[list(c.id[i]), c.name[c.id[i]]] for i in left]
    for a, i in zip(res["field numbers that appear in no stored monomial"], left, strict=True):
        state[a] = i                                                                    # arbitrary: these fields enter no stored number
    q = np.array([c.q[state[a]] for a in range(len(c.q))])
    res["largest |sum of charges| over the stored monomials"] = int(max(np.abs(q[list(m)].sum(0)).max() for m in mons))
    ok, _, why = c.rules(np.array([[state[a] for a in m] for m in mons if len(m) == 3]))
    ok4, _, why4 = c.rules(np.array([[state[a] for a in m] for m in mons if len(m) == 4]))
    res["stored monomials that pass S, H, P, N of the second code (cubic, quartic)"] = [int(ok.sum()), int(ok4.sum())]
    res["twisted fields (states with a reversed part) among the identified"] = int(sum(c.has_odd[state[a]] for a in mt.of))
    res["types of the identified fields"] = dict(sorted(Counter(c.name[c.id[state[a]]] for a in range(len(c.q))).items()))
    (out / "ident.json").write_text(json.dumps({"state of field number": [int(state[a]) for a in range(len(c.q))]}))
    # (b) gauge identities with unknown generators
    alive = set(mt.of)
    nz3 = [(m, z) for m, z in cub if abs(z) > 1e-9]
    nz4 = [(m, z) for m, z in qua if abs(z) > 1e-9]
    ent = nz3 + nz4
    gen, rep = {}, []
    qt = {a: tuple(q[a]) for a in range(len(q))}
    at = defaultdict(list)
    for a in alive:
        at[qt[a]].append(a)
    worst = np.zeros(len(ent))
    for ri, al in enumerate(c.allroots):
        links = [(j, i) for i in alive for j in at.get(tuple(q[i] + al), ())]
        cons = ward(ent, links)
        k, _ = assemble(cons, len(links))
        g = k.conj().T @ k
        ev, vec = np.linalg.eigh(g)
        nul = int((ev < 1e-14 * ev[-1]).sum())
        e = np.zeros((len(q), len(q)), complex)
        for (j, i), v in zip(links, vec[:, 0], strict=True):
            e[j, i] = v
        n_lab = 2 * (q @ c.g @ al) / int(al @ c.g @ al) * np.array([a in alive for a in range(len(q))])   # the three fields outside the table have no link
        com = e @ e.conj().T - e.conj().T @ e
        sc = float(np.real(np.trace(com @ np.diag(n_lab))) / (n_lab @ n_lab)) if nul else 0.0
        e_n = e / np.sqrt(abs(sc)) if sc else e
        com = e_n @ e_n.conj().T - e_n.conj().T @ e_n
        mod = sorted({round(float(abs(v)), 6) for v in e_n[np.abs(e_n) > 1e-9]})
        gen[ri] = e_n * (1 if sc >= 0 else 1)
        rep.append({"root": ri, "hypercharge of the root (6Y)": int(6 * (al @ c.g @ c.y36) // (36 * bt.U)), "links by charge": len(links), "identities": int(len(k)), "null dimension (relative 1e-7 in the singular values)": nul,
                    "smallest singular values over the largest": [float(np.sqrt(max(v, 0) / ev[-1])) for v in ev[:3]], "largest |[E, E+] - H|": float(np.abs(com - np.diag(n_lab)).max()), "sign of the scale": int(np.sign(sc)),
                    "moduli of the matrix elements": mod[:8], "links used (|E| > 1e-6)": int((np.abs(e_n) > 1e-6).sum())})
        say("root", ri, "6Y", rep[-1]["hypercharge of the root (6Y)"], "links", len(links), "identities", len(k), "null", nul, "sv", [f"{v:.1e}" for v in rep[-1]["smallest singular values over the largest"][:2]], "[E,E+]-H", f"{rep[-1]['largest |[E, E+] - H|']:.1e}", "moduli", mod[:6])
        # every entry flipped in turn: is there still a generator?
        gk = [np.array([[v.get(li, 0) for li in range(len(links))] for v in con.values()]).reshape(-1, len(links)) for con in cons]
        tg = [list(con) for con in cons]
        pos = {}
        kk, names = assemble(cons, len(links))
        pos = {t: r for r, t in enumerate(names)}
        for a in range(len(ent)):
            if not len(gk[a]) or not np.abs(gk[a]).any():
                continue
            k2 = kk.copy()
            k2[[pos[t] for t in tg[a]]] -= 2 * gk[a]
            e2 = np.linalg.eigvalsh(k2.conj().T @ k2)
            worst[a] = max(worst[a], float(np.sqrt(max(e2[max(nul - 1, 0)], 0) / e2[-1])))
        bt.guard()
    res["generators"] = rep
    # algebra between different roots
    bad = 0.0
    for a, b in itertools.combinations(range(len(c.allroots)), 2):
        s = c.allroots[a] + c.allroots[b]
        cm = gen[a] @ gen[b] - gen[b] @ gen[a]
        tgt = [ri for ri, r in enumerate(c.allroots) if np.array_equal(r, s)]
        if tgt:
            x = np.vdot(gen[tgt[0]], cm) / np.vdot(gen[tgt[0]], gen[tgt[0]])
            bad = max(bad, float(np.abs(cm - x * gen[tgt[0]]).max()), abs(abs(x) - 1))
        elif s.any():
            bad = max(bad, float(np.abs(cm).max()))
    res["largest violation of [E(a), E(b)] = +-E(a+b) or 0"] = bad
    seen = worst > 1e-3
    kind = lambda m: ("cubic" if len(m) == 3 else "quartic") + f", {sum(bool(c.has_odd[state[a]]) for a in m)} twist fields"  # noqa: E731
    res["entries flipped in turn: seen (smallest singular value above 1e-3 for some root)"] = dict(sorted(Counter(kind(m) for (m, _), s in zip(ent, seen, strict=True) if s).items()))
    res["entries flipped in turn: NOT seen"] = dict(sorted(Counter(kind(m) for (m, _), s in zip(ent, seen, strict=True) if not s).items()))
    res["not seen: examples (field numbers, value, names)"] = [[list(m), z.real, [f"{c.id[state[a]][0]}.{c.id[state[a]][1]} {c.name[c.id[state[a]]]}" for a in m]] for (m, z), s in zip(ent, seen, strict=True) if not s][:12]
    res["smallest singular value after a flip, over the seen ones: least, median"] = [float(worst[seen].min()), float(np.median(worst[seen]))] if seen.any() else None
    # how many independent invariants: what gauge invariance cannot fix
    for name, part in (("cubic", nz3), ("quartic", nz4)):
        rows = defaultdict(lambda n_=len(part): np.zeros(n_, complex))
        for ri in gen:
            e = gen[ri]
            for a, (mon, _) in enumerate(part):
                for j, ex in Counter(mon).items():
                    rest = list(mon)
                    rest.remove(j)
                    for i in np.flatnonzero(np.abs(e[j]) > 1e-9):
                        rows[(ri, tuple(sorted([*rest, int(i)])))][a] += ex * e[j, i] / np.prod([factorial(v) for v in Counter(mon).values()])
        m = np.array(list(rows.values()))
        ev = np.linalg.eigvalsh(m.conj().T @ m)
        res[f"{name}: non-zero entries, independent invariants on their support"] = [len(part), int((ev < 1e-12 * ev[-1]).sum())]
        bt.guard()
    np.savez_compressed(out / "gens.npz", **{f"g{ri}": gen[ri] for ri in gen})
    (out / "table.json").write_text(json.dumps(res, indent=1))
    print(json.dumps({k: v for k, v in res.items() if k not in ("generators", "fields whose class differs between identifications")}))


def load_export(path):
    import gzip

    with gzip.open(path, "rt", encoding="utf8") as h:
        return json.load(h)


def gf2np(a, b):
    """Solve a x = b over GF(2) (numpy). Returns (x or None, free unknowns)."""
    m = np.c_[np.array(a, dtype=np.uint8) & 1, np.array(b, dtype=np.uint8) & 1]
    n, r, piv = m.shape[1] - 1, 0, []
    for col in range(n):
        k = np.flatnonzero(m[r:, col])
        if not len(k):
            continue
        k = k[0] + r
        m[[r, k]] = m[[k, r]]
        hit = np.flatnonzero(m[:, col])
        hit = hit[hit != r]
        m[hit] ^= m[r]
        piv.append(col)
        r += 1
        if r == len(m):
            break
    if m[r:, -1].any():
        return None, 0
    x = np.zeros(n, np.uint8)
    for i, col in enumerate(piv):
        x[col] = m[i, -1]
    return x, n - len(piv)


def on_states(path, ident):
    """A table as {sorted states: number}."""
    _, cub, qua = load_table(path)
    return {tuple(sorted(int(ident[a]) for a in m)): z for m, z in cub + qua}


def cross(stored, fresh, out):
    """(c) The stored table against a fresh table of the first code, entry by entry with signs, over every identification of the stored one."""
    out = Path(out)
    sols = np.load(out / "sols.npy")
    idf = json.loads((out / "fresh" / "ident.json").read_text())["state of field number"]
    tf = on_states(fresh, idf)
    _, cub, qua = load_table(stored)
    ent = cub + qua
    keys = sorted(tf)
    kpos = {k: i for i, k in enumerate(keys)}
    vf = np.array([tf[k] for k in keys])
    n_st = int(sols.max()) + 1
    res = {"entries (stored, fresh)": [len(ent), len(tf)], "identifications of the stored table": len(sols), "same set of monomials on the states": 0, "same moduli to 1e-6": 0, "same numbers up to signs of the fields": 0,
           "largest difference of moduli in a passing one": 0.0, "free signs left (min, max)": [999, 0]}
    best = None
    for si, sol in enumerate(sols):
        ks = [tuple(sorted(int(sol[a]) for a in m)) for m, _ in ent]
        if any(k not in kpos for k in ks):
            continue
        res["same set of monomials on the states"] += 1
        vs = np.zeros(len(keys), complex)
        vs[[kpos[k] for k in ks]] = [z for _, z in ent]
        dm = float(np.abs(np.abs(vs) - np.abs(vf)).max())
        if dm > 1e-6:
            continue
        res["same moduli to 1e-6"] += 1
        nz = np.flatnonzero(np.abs(vf) > 1e-9)
        a = np.zeros((len(nz), n_st), np.uint8)
        for r, i in enumerate(nz):
            for st in keys[i]:
                a[r, st] ^= 1
        rat = vs[nz] / vf[nz]
        if np.abs(np.abs(rat.real) - 1).max() > 1e-5 or np.abs(rat.imag).max() > 1e-5:
            continue
        x, free = gf2np(a, (rat.real < 0).astype(np.uint8))
        if x is None:
            continue
        res["same numbers up to signs of the fields"] += 1
        res["largest difference of moduli in a passing one"] = max(res["largest difference of moduli in a passing one"], dm)
        res["free signs left (min, max)"] = [min(res["free signs left (min, max)"][0], int(free)), max(res["free signs left (min, max)"][1], int(free))]
        if best is None:
            best = (si, x.tolist())
        if si % 200 == 0:
            bt.guard()
    res["non-zero entries compared with sign in each passing identification"] = int((np.abs(vf) > 1e-9).sum())
    res["zeros compared"] = int((np.abs(vf) <= 1e-9).sum())
    if best:
        (out / "cross_ident.json").write_text(json.dumps({"identification": int(best[0]), "state of field number": sols[best[0]].tolist(), "sign of state": best[1]}))
    (out / "cross.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res))


def my_gens(c):
    """The hidden root generators from the weights alone: +1 on every link of a simple root inside a multiplet, commutators for the others. {root index: matrix (to, from)}."""
    import s551d_second as s

    n = len(c.q)
    at = {(c.id[i][0], tuple(c.q[i])): i for i in range(n)}
    e = {}
    for fac in s.factors(c):
        simple = [a for a in fac if not any(np.array_equal(c.hroots[a], c.hroots[b] + c.hroots[d]) for b in fac for d in fac)]
        for a in simple:
            m = np.zeros((n, n))
            for i in range(n):
                j = at.get((c.id[i][0], tuple(c.q[i] + c.hroots[a])))
                if j is not None:
                    m[j, i] = 1.0
            e[a] = m
        for a in fac:
            if a not in simple:
                b, d = next((b, d) for b in simple for d in simple if b < d and np.array_equal(c.hroots[a], c.hroots[b] + c.hroots[d]))
                e[a] = e[b] @ e[d] - e[d] @ e[b]
    bad = max(float(np.abs(m @ m.T - m.T @ m - np.diag(c.hw[:, a])).max()) for a, m in e.items())
    assert bad < 1e-12, bad
    return e


def patch_ops(c, gens=None):
    """Point my older helpers (s551d_second.hidden_ops) at generators given as matrices."""
    import s551d_second as s

    gens = gens or my_gens(c)
    ops = {a: {1: [(int(j), int(i), float(m[j, i].real)) for j, i in zip(*np.nonzero(m), strict=True)], -1: [(int(i), int(j), float(m[j, i].real)) for j, i in zip(*np.nonzero(m), strict=True)]} for a, m in gens.items()}
    s.hidden_ops = lambda _c: (ops, 2 * len(ops))
    return ops


def frame(c, ex, out):
    """Labels of the export on the states of the field list: 46 single fields by their charges, and the three groups of fields behind the combination singlets."""
    idf = json.loads((Path(out) / "fresh" / "ident.json").read_text())["state of field number"]
    one = ex["label of one field (label: field of the fresh table, phase)"]
    comb = ex["combination singlets (label: field of the fresh table: coefficient)"]
    by_q = defaultdict(list)
    for i in range(len(c.q)):
        by_q[tuple(c.q[i])].append(i)
    qof = {x["name"]: tuple(x["charges"]) for x in ex["labels"]}
    st, sign, group = {}, {}, {}
    for n in ex["fields"]:
        if n in comb:
            group[n] = {int(idf[int(k)]): complex(*v) for k, v in comb[n].items()}
        else:
            k, re, im = one[n]
            assert abs(im) < 1e-9 and abs(abs(re) - 1) < 1e-9, (n, re, im)
            if len(by_q[qof[n]]) == 1:
                st[n], sign[n] = by_q[qof[n]][0], re
                assert idf[k] == st[n] or n.split(".")[0] == "77", n                     # multiplet 77 enters no cubic or quartic: its three fields are not identified by the table
            else:
                group[n] = {int(idf[k]): complex(re, im)}
    return st, sign, group


def w(export, out):
    """Item 1: spectrum, parity, W monomials of the 49 fields by my complete rules, against the export."""
    import b565_second_round2 as r2

    bt.FIELDS = "a2cubed_0D0A9B9832EE_fields.json"
    out = Path(out)
    c, ex = bt.Content(), load_export(export)
    names = ex["fields"]
    st, sign, group = frame(c, ex, out)
    res = {"states, multiplets (hidden component)": [len(c.q), len(c.top)], "by type": {k: len(v) for k, v in sorted(c.by.items())}, "types of the export": dict(sorted(Counter(x["type"] for x in ex["labels"]).items())),
           "fields of the problem": len(names), "single fields, combination fields": [len(st), len(group)], "states behind the combination fields": {n: [[list(c.id[i]), c.name[c.id[i]]] for i in g] for n, g in group.items()}}
    # labels against the committed field list
    by_q = {}
    for i in range(len(c.q)):
        by_q.setdefault(tuple(c.q[i]), []).append(i)
    nm = lambda i: f"{c.id[i][0]}.{c.id[i][1]}"  # noqa: E731
    moved = [[x["name"], nm(by_q[tuple(x["charges"])][0])] for x in ex["labels"] if len(by_q[tuple(x["charges"])]) == 1 and x["name"] != nm(by_q[tuple(x["charges"])][0])]
    res["labels whose (multiplet, component) in the committed field list is another: [label, field list]"] = moved
    # the parity as a homomorphism
    basis, piv = bt.hnf([*c.q.tolist(), *c.allroots.tolist()])
    co = {i: bt.coords(c.q[i], basis, piv) for i in range(len(c.q))}
    neu = [(x["name"], by_q[tuple(x["charges"])][0], x["parity"]) for x in ex["labels"] if x["type"] == "1"]
    chi, free = bt.gf2([co[i] for _, i, _ in neu] + [bt.coords(r, basis, piv) for r in c.smroots], [p for _, _, p in neu] + [0, 0, 0])
    res["parity"] = {"neutral labels": len(neu), "even": sum(1 for _, _, p in neu if p == 0), "a homomorphism of the charge lattice with exactly these even fields exists": chi is not None, "free bits": free}
    par = {k: sum(a * b for a, b in zip(co[c.top[k]], chi, strict=True)) % 2 for k in c.top}
    y = {k: (par[k] + int(c.sm[c.top[k], 3])) % 2 for k in c.top}
    res["parity"]["type and parity (this character; the other is this one times (-1)^(6Y))"] = [dict(sorted(Counter(f"{c.name[k]}{v[k]}" for k in c.top if c.name[k] != "1").items())) for v in (par, y)]
    res["parity"]["parity of the hidden positive roots, and their 6Y"] = [[int(sum(a * b for a, b in zip(bt.coords(r, basis, piv), chi, strict=True)) % 2), int(6 * (r @ c.g @ c.y36) // (36 * bt.U))] for r in c.hroots]
    # monomials
    patch_ops(c)
    full = r2.Full2(c, range(len(c.q)), True)
    res["hidden multiplets (size: number), whole group"] = dict(Counter(len(set(g)) for g in set(full.grp.values())))
    ext = [st[n] for n in names if n in st] + [i for n in names if n in group for i in group[n]]
    lab_of = [names.index(n) for n in names if n in st] + [names.index(n) for n in names if n in group for _ in group[n]]
    j, f, lab_of = bt.Join(c, ext), np.array(ext), np.array(lab_of)
    theirs = {tuple(m[0]): m[2] for m in ex["W"]}
    mine, cnt = {}, {}
    for d in range(3, 9):
        p = j.solve(0, d)
        ok, _, why = c.rules(f[p]) if len(p) else (np.zeros(0, bool), 0, Counter())
        p = p[ok]
        ins = np.array([full.inside(f[r].tolist()) for r in p], dtype=bool) if len(p) else np.zeros(0, bool)
        labs = {tuple(sorted(int(v) for v in lab_of[r])) for r in p[ins]}
        for m in labs:
            mine[m] = d
        th = {m for m in theirs if len(m) == d}
        cnt[d] = {"zero charge (rule G)": int(len(ok)), "first failing rule": dict(why), "pass G, S, H, P, N (monomials of states)": int(len(p)), "inside a hidden invariant": int(ins.sum()), "as monomials of the 49 labels": len(labs),
                  "theirs": len(th), "only mine": len(labs - th), "only theirs": len(th - labs), "theirs by kind": dict(Counter(theirs[m] for m in th))}
        say("W degree", d, json.dumps(cnt[d]))
    res["W by degree"] = cnt
    only_m, only_t = sorted(set(mine) - set(theirs), key=lambda m: (len(m), m)), sorted(set(theirs) - set(mine), key=lambda m: (len(m), m))
    res["only mine (smallest)"] = [[names[i] for i in m] for m in only_m[:8]]
    res["only theirs (smallest)"] = [[[names[i] for i in m], theirs[m]] for m in only_t[:8]]
    res["totals: mine, theirs, common"] = [len(mine), len(theirs), len(set(mine) & set(theirs))]
    res["theirs by kind"] = dict(Counter(theirs.values()))
    (out / "w_mine.json").write_text(json.dumps({"fields": names, "monomials": sorted(mine, key=lambda m: (len(m), m))}))
    (out / "w.json").write_text(json.dumps(res, indent=1))
    print(json.dumps({k: v for k, v in res.items() if k != "W by degree"}))


def diff(export, out):
    """Item 1, the differences: every monomial of theirs that my rules do not allow, by their kind and by the rule of mine that removes it."""
    import itertools as it

    import b565_second_round2 as r2

    bt.FIELDS = "a2cubed_0D0A9B9832EE_fields.json"
    out = Path(out)
    c, ex = bt.Content(), load_export(export)
    names = ex["fields"]
    st, _, group = frame(c, ex, out)
    patch_ops(c)
    full = r2.Full2(c, range(len(c.q)), True)
    mine = {tuple(m) for m in json.loads((out / "w_mine.json").read_text())["monomials"]}
    theirs = {tuple(m[0]): m[2] for m in ex["W"]}
    opts = [[st[n]] if n in st else list(group[n]) for n in names]
    res = {"common, by their kind": dict(Counter(theirs[m] for m in mine & set(theirs))), "only theirs, by their kind": dict(Counter(theirs[m] for m in set(theirs) - mine)), "only theirs: [degree, their kind, combination fields in it, why not in mine]": Counter()}
    ex_small = {}
    for m in sorted(set(theirs) - mine, key=lambda m: (len(m), m)):
        why = Counter()
        for sm in it.product(*(opts[i] for i in m)):
            ok, _, wy = c.rules(np.array([sm]))
            why[next(iter(wy.elements())) if not ok[0] else ("outside every hidden invariant" if not full.inside(list(sm)) else "ALLOWED")] += 1
        key = (len(m), theirs[m], sum(names[i] in group for i in m), "+".join(sorted(why)))
        res["only theirs: [degree, their kind, combination fields in it, why not in mine]"][key] += 1
        ex_small.setdefault(key, [names[i] for i in m])
    res["only theirs: [degree, their kind, combination fields in it, why not in mine]"] = [[*k, v, ex_small[k]] for k, v in sorted(res["only theirs: [degree, their kind, combination fields in it, why not in mine]"].items())]
    (out / "diff.json").write_text(json.dumps(res, indent=1))
    for k, v in res.items():
        print(k, json.dumps(v) if not isinstance(v, list) else "")
    for r in res["only theirs: [degree, their kind, combination fields in it, why not in mine]"]:
        print("  ", r)


def zero(export, carry, old, out):
    """Item 3: F and D at the stored point with the exported coefficients on my monomial list (mpmath, 70 digits)."""
    import mpmath as mp

    mp.mp.dps = 70
    out = Path(out)
    c, ex = bt.Content(), load_export(export)
    names = ex["fields"]
    n = len(names)
    st, sign, group = frame(c, ex, out)
    mine = {tuple(m) for m in json.loads((out / "w_mine.json").read_text())["monomials"]}
    co = {tuple(m[0]): mp.mpc(mp.mpf(m[1][0]), mp.mpf(m[1][1])) for m in ex["W"]}
    lines = [json.loads(t) for t in open(carry, encoding="utf8")]
    zrec = lines[3]["zeros"][0]
    oldrec = [json.loads(t) for t in open(old, encoding="utf8")][4]["zeros"][0]
    pts = {"stored zero (carry line 4)": zrec["x"], "old zero of the drawn W (control, must fail)": oldrec["x"]}
    by_q = {}
    for i in range(len(c.q)):
        by_q.setdefault(tuple(c.q[i]), []).append(i)
    qof = {x["name"]: np.array(x["charges"], dtype=object) for x in ex["labels"]}
    tsum = c.q.astype(object).sum(0)
    res = {"digits": 70, "monomials: mine, theirs, mine without a coefficient": [len(mine), len(co), len(mine - set(co))], "their stored V": zrec["V"]}

    def fterms(x, monos, top=8):
        f = [mp.mpc(0)] * n
        mod = defaultdict(lambda: [mp.mpf(0)] * n)
        for m in monos:
            if len(m) > top or not co.get(m):
                continue
            e = Counter(m)
            off = [a for a in e if x[a] == 0]
            if len(off) > 1 or (off and e[off[0]] > 1):
                continue
            for a in off or list(e):
                t = co[m] * e[a]
                for b, k in e.items():
                    t *= x[b] ** (k - (a == b))
                f[a] += t
                mod[len(m)][a] += abs(t)
        return f, mod

    for pname, xs in pts.items():
        x = [mp.mpc(mp.mpf(xs[nm][0]), mp.mpf(xs[nm][1])) if nm in xs else mp.mpc(0) for nm in names]
        ab = [abs(v) ** 2 for v in x]
        r = {"vevs": sum(1 for v in x if v != 0), "largest |x|": float(max(abs(v) for v in x)), "vevs neutral under the Standard Model": all(c.name[c.id[st[nm]]] == "1" for nm in xs if nm in st)}
        f, mod = fterms(x, mine)
        tot = [mp.fsum(mod[d][a] for d in mod) for a in range(n)]
        r["sum of |F|^2"] = mp.nstr(mp.fsum(abs(v) ** 2 for v in f), 4)
        r["largest |F| over the sum of the moduli of its terms"] = float(max(abs(f[a]) / tot[a] for a in range(n) if tot[a] > 0))
        r["F equations with terms, without terms"] = [sum(1 for a in range(n) if tot[a] > 0), sum(1 for a in range(n) if tot[a] == 0)]
        r["sums of the moduli of the F terms by degree: sum over fields; norm over fields"] = {d: [float(mp.fsum(v)), float(mp.sqrt(mp.fsum(t * t for t in v)))] for d, v in sorted(mod.items())}
        for top in (4, 6, 7):
            g, _ = fterms(x, mine, top)
            r[f"sum of |F|^2 with W cut at degree {top}"] = mp.nstr(mp.fsum(abs(v) ** 2 for v in g), 4)
        # D: Cartan, with my charges and trace
        for tag, xi in (("exact 1/(48 pi^2)", 1 / (48 * mp.pi**2)), ("the double-precision number of the first code", mp.mpf(ex["XI"]))):
            worst = mp.mpf(0)
            for jj in range(22):
                num = mp.fsum(int(qof[nm][jj]) * ab[a] for a, nm in enumerate(names)) + xi * int(tsum[jj])
                den = mp.fsum(abs(int(qof[nm][jj])) * ab[a] for a, nm in enumerate(names)) + xi * abs(int(tsum[jj]))
                if den > 0:
                    worst = max(worst, abs(num) / den)
            r[f"largest Cartan D over the sum of the moduli of its terms, my charges and trace, FI with {tag}"] = float(worst)
        d_their = [mp.fsum(int(q) * b for q, b in zip(row, ab, strict=True)) - mp.mpf(g) for row, g in zip(ex["D rows"], ex["D goal"], strict=True)]
        rootd = []
        for e in ex["roots"]:
            z = mp.fsum(mp.mpf(v) * mp.conj(x[a]) * x[b] for a, b, v in e)
            rootd += [2 * mp.re(z), 2 * mp.im(z)]
        r["largest root D over the largest |x|^2 (their matrices on the 49)"] = float(max(abs(v) for v in rootd) / max(ab))
        r["V = sum |F|^2 + sum D^2 (their rows and right-hand sides, root D included)"] = mp.nstr(mp.fsum(abs(v) ** 2 for v in f) + mp.fsum(v * v for v in d_their) + mp.fsum(v * v for v in rootd), 4)
        miss = sorted(mine - set(co), key=lambda m: (len(m), m))
        if miss:
            gr = []
            for m in miss:
                e = Counter(m)
                gg = mp.sqrt(mp.fsum(abs(e[a] * mp.fprod(x[b] ** (k - (a == b)) for b, k in e.items())) ** 2 for a in e))
                gr.append((float(gg), [names[i] for i in m]))
            r["gradient per unit coefficient of my monomials absent from theirs (largest)"] = sorted(gr, reverse=True)[:5]
        res[pname] = r
        say(pname, json.dumps(r))
        if pname.startswith("stored"):
            xz = x
    # which rule zeros of degree 6 would move the point most (for item 4)
    zeros6 = [tuple(m[0]) for m in ex["W"] if m[2] == "zero by rule" and len(m[0]) == 6]
    gr = []
    for m in zeros6:
        e = Counter(m)
        gg = mp.sqrt(mp.fsum(abs(e[a] * mp.fprod(xz[b] ** (k - (a == b)) for b, k in e.items())) ** 2 for a in e))
        gr.append((float(gg), [names[i] for i in m]))
    res["rule zeros of degree 6 by gradient at the stored zero per unit coefficient"] = sorted(gr, reverse=True)[:12]
    drawn6 = [tuple(m[0]) for m in ex["W"] if m[2] == "drawn" and len(m[0]) == 6]
    res["drawn monomials of degree 6: gradient per unit coefficient (largest)"] = sorted(((float(mp.sqrt(mp.fsum(abs(Counter(m)[a] * mp.fprod(xz[b] ** (k - (a == b)) for b, k in Counter(m).items())) ** 2 for a in set(m)))), [names[i] for i in m]) for m in drawn6), reverse=True)[:6]
    (out / "zero.json").write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    {"table": table, "cross": cross, "w": w, "diff": diff, "zero": zero}[sys.argv[1]](*sys.argv[2:])
