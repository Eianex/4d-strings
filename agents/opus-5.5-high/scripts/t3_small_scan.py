# ruff: noqa: E501, E741
"""Order-3 R symmetries of T3 with one gauge Z2 where every pair massless in W can get a mass from K: the K condition is inside the integer search (task t3-small).

All 873 gauge Z2 kernels (Torus.kernels); for each all 3^16 R characters (t3_small_two.c), N >= 0, at most MOST conditions net of identities, at most COLOUR coloured pairs.  A charged field and its partner have to
be in opposite cosets of the lattice of the kernel.  One set per orbit of the hidden Weyl group, D = 0 on the torus with full rank (Torus.alive), content and K classes computed again with k_masses.
Run: gcc -O3 -march=native -o BINARY t3_small_two.c;  python FILE KERNELS.json(cache) BINARY SCRATCH MOST COLOUR SECONDS OUT.json [FIRST KERNEL] [LAST]
"""

import json
import subprocess
import sys
import time
from fractions import Fraction as Fr
from pathlib import Path

import k_masses as km
import numpy as np
from t2_vacuum import Model, hnf, rep
from t2_vacuum_scan import coords
from t3_point_exact import WEIGHT
from t3_point_index import orbits
from t3_small_list import in_k
from t3_vacuum_exotics import columns
from t3_vacuum_two import Torus

KINDS = ["e", "f", "L", "D", "u", "t", "d", "Q"]  # order of t3_vacuum_exotics.columns


def six(w):
    return [int(6 * Fr(x)) for x in w] + [0] * 10


def sub(a, *b):
    return [x - sum(y) for x, *y in zip(a, *b, strict=True)]


class Scan:
    def __init__(self, m):
        self.m, self.T = m, Torus(m)
        self.names, self.size, self.mat = columns(m)
        self.sm = [six(w) for w in m.d["colour and weak"]]
        full = hnf([*m.v, *m.R, m.W, *self.sm])
        self.roots = [r for r in self.T.hidden if coords(full, r) is not None]
        vec = [m.v[i] for i in m.ne] + self.roots
        self.head = len(vec)
        self.blocks = []
        minus = [-a for a in self.sm[2]]
        for x in self.names:
            neg, cj = tuple(-a for a in x), (x[1], x[0], x[2], -x[3])
            part = [sub(m.W, m.v[i], minus) for i in m.by[x]] if cj == x and x[2] else [sub(m.W, m.v[j]) for j in m.by.get(neg, [])]
            self.blocks += [[m.v[i] for i in m.by[x]], part, [r for r, l in zip(m.gauge, m.glab, strict=True) if l == x], [sub(m.W, r) for r, l in zip(m.gauge, m.glab, strict=True) if l == neg]]
        assert self.size[2:] == [len(b) for b in self.blocks] and self.size[0] + self.size[1] == self.head
        self.M = np.array(self.mat, np.int16)

    def write(self, idx, path):
        """Input of the program for the kernel idx (positions of neutral fields)."""
        m, T = self.m, self.T
        h2 = hnf([m.v[T.ne[i]] for i in idx] + m.R + [m.W])
        roots = [a for a, r in enumerate(self.roots) if coords(h2, r) is not None]
        h = hnf([m.v[T.ne[i]] for i in idx] + m.R + [m.W] + self.sm)
        cols, size, kind, at = [*idx, *(self.size[0] + a for a in roots)], [len(idx), len(roots)], [], self.head
        for z in range(len(self.names)):
            lab = {}
            for b in range(4):
                for v in self.blocks[4 * z + b]:
                    lab.setdefault(rep(h, v), [[], [], [], []])[b].append(at)
                    at += 1
            for q in lab.values():
                kind.append(z)
                size += [len(x) for x in q]
                cols += [c for x in q for c in x]
        a = self.M[:, cols]
        path.write_text(f"{len(a) - 1} {len(cols)} {len(size)}\n" + " ".join(map(str, kind)) + "\n" + " ".join(map(str, size)) + "\n" + "\n".join(" ".join(map(str, r)) for r in a.tolist()) + "\n")
        return a[:, : len(idx)]


if __name__ == "__main__":
    m, t0 = Model(km.DATA / "t3_vacuum_table.json.gz"), time.time()
    s, cache, box = Scan(m), Path(sys.argv[1]), Path(sys.argv[3]) / f"two_{sys.argv[8] if len(sys.argv) > 8 else 0}.in"
    if not cache.exists():
        cache.write_text(json.dumps(s.T.kernels(2)))
    ker, out, seen, gram, bad = json.loads(cache.read_text()), [], set(), s.T.q @ s.T.q.T, 0
    first, last = int(sys.argv[8]) if len(sys.argv) > 8 else 0, int(sys.argv[9]) if len(sys.argv) > 9 else len(ker)
    for n in range(first, last):
        if time.time() - t0 > float(sys.argv[6]):
            print("stopped by time at kernel", n, "of", len(ker))
            break
        idx = ker[n]
        a = s.write(idx, box)
        p = subprocess.run([sys.argv[2], str(box), str(s.T.k), "0", sys.argv[4], sys.argv[5]], capture_output=True, text=True, check=True)
        rows = [l.split() for l in p.stdout.splitlines()]
        new = 0
        if rows:
            dg = np.array([[ord(c) - 48 for c in r[0]] for r in rows], np.int16)
            on = np.zeros((len(rows), len(s.T.ne)), bool)
            on[:, idx] = (dg @ a[:-1] + a[-1]) % 3 == 0
            k = orbits(on, gram, s.T.t.astype(float))
            for i in np.unique(k, axis=0, return_index=True)[1]:
                key = tuple(k[i].tolist())
                if key in seen:
                    continue
                seen.add(key)
                al = s.T.alive(on[i])
                S = [s.T.ne[j] for j in al] if al is not None else []
                if not S or m.generates_w(S)[0]:
                    continue
                ok, c = in_k(m, S)
                want = {x: int(y) for x, y in zip(KINDS, rows[i][6:], strict=True) if int(y)}
                if len(S) == int(on[i].sum()):
                    bad += not ok or c != want
                if ok:
                    new += 1
                    out.append({"kernel": n, "N": int(rows[i][5]), "S": S, "sources": len(m.generates_w(S)[1]), "content": c, "weight": sum(WEIGHT.get(x, 9) * y for x, y in c.items())})
        print(n, len(idx), p.stderr.strip(), "| new sets", new, "total", len(out), "disagree with k_masses", bad, round(time.time() - t0), "s", flush=True)
        Path(sys.argv[7]).write_text(json.dumps(out))
