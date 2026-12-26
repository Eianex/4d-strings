# ruff: noqa: E501
"""True order of mu (a2cubed-51, content 27): every term H_u L v_1 ... v_k, k <= K, that passes all coded selection rules, for the H_u of the top.

terms: over all even neutrals of a character, written as 64-bit masks (order of the vevs of a2cubed_51_anneal.export) for the search.
set:   for the vevs of one set only (larger K possible). No term up to K: mu needs at least K + 1 vevs.
Run: python FILE terms ROW N:c1,... K OUT.npz | python FILE set ROW N:c1,... K SETS.jsonl
"""

import itertools
import json
import os
import sys
import threading
import time

import a2cubed_51_cone as cone
import a2cubed_51_sets as cs
import a2cubed_check_models as cm
import numpy as np
from a2cubed_51_cone import HU, L


def watch():
    """Stop above the memory cap (MB)."""
    cap = float(os.environ.get("CAP", "120"))

    def loop():
        while True:
            time.sleep(0.5)
            if cm.memory() > cap:
                print("over the memory cap: stop", flush=True)
                os._exit(3)
    threading.Thread(target=loop, daemon=True).start()


class Mu(cs.Terms):
    """Only the entries (H_u of the top, L)."""

    def __init__(self, m, k):
        self.only = {c[2] for c in m.cubic_up()}
        super().__init__(m, min(k, 8), 0)

    def collect(self, ky):
        st, f, g = self.st, self.f, self.g
        self.lists = {}
        n = len(self.m.vev)
        for q in range(5, (self.want + 1) // 2 + 1):  # quintuples and more: beyond eight vevs
            idx = np.fromiter(itertools.chain.from_iterable(itertools.combinations_with_replacement(range(n), q)), np.int8).reshape(-1, q)
            with np.errstate(over="ignore"):
                h = np.zeros(len(idx), np.int64)
                for x in idx.T:
                    h += st.S[1][0][x]
            st.S.append((h, idx))
            st.O.append(np.argsort(h, kind="stable").astype(np.int32))
        for a, b in g.pairs():
            if HU not in (a, b):
                continue
            out = []
            for (r, (i, x)), (c, (j, y)) in itertools.product(enumerate(st.comps(a)), enumerate(st.comps(b))):
                if g.set[a][r] not in self.only and g.set[b][c] not in self.only:
                    continue
                qa, qb = f.mult[i]["high"][x], f.mult[j]["low"][y]
                for w in st.monomials((i, j), -(qa + qb), self.want):
                    z = self.term((i, j), (x, y), w, [qa, qb])
                    if z:
                        out.append(((r, c), w, z))
            self.lists[a, b] = (0, 0), out


def main(what, row, chi, k, path):
    watch()
    m = cone.Model(int(row))
    n, c = chi.split(":")
    m.symmetry([(np.array([int(v) for v in c.split(",")], dtype=object), int(n))])
    Mu.want = int(k)
    if what == "terms":
        jobs = [None]
    else:
        at = {tuple(map(int, c)): i for i, c in enumerate(m.g.comp)}
        jobs = [[at[tuple(c)] for c in json.loads(line)["set"]] for line in open(path, encoding="utf8")]
    for job in jobs:
        t0 = time.time()
        if job:
            m.vev = job
        t = Mu(m, int(k))
        for h in sorted(t.only):
            res, masks = {}, []
            for a, j in enumerate(cone.sets(m, L)):
                o = t.sup.get(tuple(sorted((h, j))), {}) if m.ok(h, j) else {}
                if o:
                    res[m.name(j)] = dict(sorted((q, sum(min(v) == q for v in o.values())) for q in {min(v) for v in o.values()}))
                masks += [(a, min(v), sum(1 << int(i) for i in x)) for x, v in o.items()]
            print("content", row, "vevs", len(m.vev), "H_u", m.name(h), "terms by L and number of vevs, up to", k, ":", res or "none", f"{time.time() - t0:.0f} s {cm.memory():.0f} MB", flush=True)
            if what == "terms":
                np.savez_compressed(path.replace(".npz", f"_{float(m.name(h)):.0f}.npz"), k=np.array([q for _, q, _ in masks], np.int8), l=np.array([q for q, _, _ in masks], np.int8), x=np.array([q for _, _, q in masks], np.uint64))


if __name__ == "__main__":
    main(*sys.argv[1:])
