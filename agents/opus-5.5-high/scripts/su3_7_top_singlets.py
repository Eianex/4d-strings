# ruff: noqa: E501
"""Second and third questions of su3-7-condensate for the SU(3)^7 model, reading CNcNNW.

top      Is there a set S of neutral scalars with F = 0 by selection rules only, D = 0, the Standard Model group, and an allowed top coupling with a family singlet
         (D1 F1 H_u, F3 D3 H_u or F3 F1 H_u)?  All stable closed sets are followed as in su3_7_lattice.py; for each: is it flat, which top couplings has it.
         Then, without asking for the group: does any flat S (powers up to 12) allow one coupling (su3_7_decide.Decide.solve)?
conj     The reading cNCNNW (colour conjugated): same commutant, same neutral scalars, same rows.
others   The lattice search for the other readings with levels (2, 2, 10/3) and rank left to break (primes 2 and 3 only).
Run: python FILE top [short] | conj | others NUMBER [SECONDS]
"""

import itertools
import json
import sys
import time
from collections import Counter

import numpy as np
import su3_7_embed as se
import su3_7_flat as sf
import su3_7_lattice as la
import su3_7_pairs as sp
import su3_7_supports as ss

KEYS = ((-1, 0), 1, 1), ((1, 0), 0, -4), ((0, 0), -1, 3)


def couplings():
    p = sp.Pairs()
    out = {}
    for c in itertools.product(*[list(p.types(k)) for k in KEYS]):
        out.setdefault((c[0][0], c[1][0]), []).append((c, np.sum([sp.row(*x) for x in c], axis=0).astype(int)))
    return out


def top(short=False, seconds=1500):
    s, c = la.Search(), couplings()
    names, rng = {k: "".join(k) for k in c}, np.random.default_rng(1)
    todo, seen, flat, rows = [np.arange(64)], {}, [], []
    while todo:
        on = todo.pop()
        b, bad = s.violations(on)
        has = {names[k] for k, v in c.items() if any(la.coords(b, s.t - r) is not None for _, r in v)}
        rows.append((len(on), len(bad), sorted(has), dict(Counter(s.w.tag[i] for i in on)), stabiliser(s.w, on, rng), on, bad))
        if not bad:
            flat.append(rows[-1])
            continue
        for p in (2, 3):
            for z in s.children(on, b, p)[0]:
                key = s.canon(z)
                if key not in seen:
                    seen[key] = la.stable(s.rows[z][:, :7].astype(float))
                    if seen[key]:
                        todo.append(z)
    single = [r for r in rows if set(r[2]) & {"D1F1", "F3D3", "F3F1"}]
    print("stable closed sets", len(rows), "| flat", [r[:5] for r in flat], "| with stabiliser 12:", sum(r[4] == 12 for r in rows))
    print("sets that allow a top with F1 or F3:", len(single), "| smallest number of F conditions broken", min((r[1] for r in single), default=None))
    single = sorted((r for r in single if r[4] == 12), key=lambda r: r[1])
    print("of them with generic stabiliser of dimension 12 (the Standard Model group and nothing else):", len(single))
    dead = [r for r in single if cubic(s.w, r[5], r[6])]
    print("of these, with an F condition broken by a single exact cubic term:", len(dead), "| without:", [r[:2] + (r[3], [int(i) for i in r[5]]) for r in single if not cubic(s.w, r[5], r[6])])
    for r in single[:6]:
        g = ss.dflat(s.w, np.isin(np.arange(64), r[5]), rng, 3)
        print("  ", r[:5], "D = 0 point:", g and (g[0], g[2]), "F conditions broken:", dict(Counter("W" if x < 0 else s.w.tag[x] + ("" if x in r[5] else " (off)") for x in r[6])))
    if short:
        return
    from su3_7_decide import GROUP, Decide, permute
    d, t0, seen, res = Decide(), time.time(), set(), Counter()
    for (q, u), v in c.items():
        if (q, u) == ("D1", "D3"):
            continue
        for x, _ in v:
            key = min(tuple((n, permute(w, *g)) for n, w in x) for g in GROUP)
            if key in seen:
                continue
            seen.add(key)
            r = d.solve([[sp.row(*y) for y in x]], seconds=60)
            res[q + u, r[0]] += 1
            if r[0] != "never":
                print("  ", x, r, flush=True)
            if time.time() - t0 > seconds:
                print("stopped")
                return
    print("top couplings with F1 or F3 up to permutations:", len(seen), dict(res), f"[{time.time() - t0:.0f} s]")


def conj():
    ys = [tuple(x) for x in next(r for r in json.loads((sp.DATA / "su3_7_embeddings.json").read_text())["solutions"] if r["embedding"] == "CNcNNW")["Y"]]
    ys = [tuple(se.Fr(v) for v in y) for y in ys]
    a, b = se.content(tuple("CNcNNW"))[1], se.content(tuple("cNCNNW"))[1]
    flip = {n: Counter({((c[1], c[0]), d, y): k for (c, d, y), k in x.items()}) for n, x in a.items()}
    print("cNCNNW content = CNcNNW with 3 and 3bar exchanged and the same Y:", flip == b)
    neutral = [{n: [(d, y, k) for (c, d, y), k in x.items() if c == (0, 0) and d == 1] for n, x in z.items()} for z in (a, b)]
    print("same colour and weak singlets, hence the same 64 neutral scalars, charges and rules:", neutral[0] == neutral[1])


class Reading(la.Search):
    def __init__(self, num):
        self.w = w = ss.Weights(num)
        self.nt = nt = w.q.shape[1]
        rows = []
        for t, q in zip(w.tag, w.q, strict=True):
            rows.append([*q, *sp.row(t, (0,) * 7)[7:].astype(int)])
        self.rows = np.array(rows, int)
        rel = la.ex.slack().T
        self.rel = np.hstack([np.zeros((len(rel), nt), int), rel[:, 7:]])
        self.t = np.array([0] * nt + la.ex.TARGET[7:])
        self.n = w.n

    def key(self, on):
        return sum(1 << i for i in on.tolist())

    def violations(self, on):
        b = la.basis([*self.rows[on].tolist(), *self.rel.tolist()])
        bad = [] if la.coords(b, self.t) is None else [-1]
        return b, bad + [x for x in range(self.n) if la.coords(b, self.t - self.rows[x]) is not None]


def stabiliser(w, on, rng):
    """Dimension of the unbroken complex algebra (of 48) at a generic point of the set."""
    phi = np.where(np.isin(np.arange(w.n), on), rng.normal(size=w.n) + 1j * rng.normal(size=w.n), 0) @ w.vec
    return int(48 - np.linalg.matrix_rank(w.md.gen.reshape(-1, w.md.dim, w.md.dim) @ phi, 1e-10))


def cubic(w, on, bad):
    """F conditions broken by exactly one monomial of the exact cubic W3 = B1B2B3 + sum B3[P_i, C] (root component of P_i): not zero, no partner at that degree."""
    out = []
    for x in bad:
        ms = []
        for a, b in itertools.combinations_with_replacement(on, 2):
            t = sorted((w.tag[a], w.tag[b], w.tag[x]))
            if not np.any(w.q[a] + w.q[b] + w.q[x]) and (t == ["B1", "B2", "B3"] or (t[:2] == ["B3", "C"] and t[2][0] == "P")):
                ms.append(all(w.tag[i][0] != "P" or np.any(w.q[i]) for i in (a, b, x)))
        if ms == [True]:
            out.append(x)
    return out


def report(w, on, rng):
    """A flat set: unbroken complex algebra at a generic point (no D-term asked) and the D = 0 point of its orbit, if the flow reaches one."""
    gen = w.md.gen.reshape(-1, w.md.dim, w.md.dim)
    phi = np.where(np.isin(np.arange(w.n), on), rng.normal(size=w.n) + 1j * rng.normal(size=w.n), 0) @ w.vec
    left = 48 - np.linalg.matrix_rank(gen @ phi, 1e-10)
    z, norm = w.pr.flow(w.pr.basis.conj().T @ phi, 600)
    g = ss.dflat(w, np.isin(np.arange(w.n), on), rng, 4)
    print("FLAT", dict(Counter(w.tag[i] for i in on)), "| generic stabiliser dimension", left, "| flow", "failed" if z is None else f"norm {np.linalg.norm(phi):.3g} -> {np.linalg.norm(z):.3g}", norm if np.isscalar(norm) else "", "| D = 0 point with group", g and g[0], flush=True)


def others(num, seconds=1200):
    e, ys, _ = sf.solutions()[num]
    s = Reading(num)
    rank = np.linalg.matrix_rank(s.w.q)
    print("".join(e), [str(x) for x in se.levels(e, ys)], "neutral scalars", s.n, "torus", s.nt, "rank of their charges", rank, dict(Counter(s.w.tag)), flush=True)
    rng, t0 = np.random.default_rng(1), time.time()
    todo, seen, flat, count = [np.arange(s.n)], {}, [], 0
    old = la.np.linalg.matrix_rank
    while todo and time.time() - t0 < seconds:
        on = todo.pop()
        count += 1
        b, bad = s.violations(on)
        if not bad:
            flat.append(on)
            report(s.w, on, rng)
            continue
        for p in (2, 3):
            for z in s.children(on, b, p)[0]:
                k = s.key(z)
                if k not in seen:
                    q = s.rows[z][:, : s.nt].astype(float)
                    seen[k] = old(q) == rank and stable(q)
                    if seen[k]:
                        todo.append(z)
    print("finished" if not todo else f"stopped with {len(todo)} sets left", "| stable closed sets", count, "| closed sets seen", len(seen), "| flat", len(flat), f"[{time.time() - t0:.0f} s]")


def stable(q):
    from scipy.optimize import linprog
    return linprog(np.ones(len(q)), A_eq=q.T, b_eq=np.zeros(q.shape[1]), bounds=(1, None)).status == 0


if __name__ == "__main__":
    a = sys.argv[1]
    if a == "top":
        top(len(sys.argv) > 2)
    elif a == "conj":
        conj()
    else:
        others(int(sys.argv[2]), float(sys.argv[3]) if len(sys.argv) > 3 else 1200)
