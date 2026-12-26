# ruff: noqa: E501
"""Local search over all-order flat supports (su3_7_supports.py): D = 0 with exactly the Standard Model group, fewest pairs without
an allowed mass term at any degree up to 40 (su3_7_pairs.py); Goldstone pairs are counted (minimum d 0, e 2, L 1, 8 1).  Task su3-7-vacuum.
Run: python FILE SEED SECONDS OUT.jsonl [FIELDS KEPT OFF, comma separated]    (1,2,63 = two of the three A and the neutral P3 off: only then can octets and W3 get a mass)
"""

import json
import sys
import time

import numpy as np
import su3_7_pairs as sp
import su3_7_supports as ss

BASE = {"Q": 0, "u": 0, "d": 0, "e": 2, "L": 1, "8": 1, "W": 0}
WEIGHT = {"Q": 1, "u": 1, "d": 1, "e": 1, "L": 1, "8": 0.7, "W": 0.7}


def main(seed, seconds, out, never=()):
    w = ss.Weights()
    for i in never:
        w.cuts.append(np.eye(w.n, dtype=int)[i] * 2)  # a cut that no support containing i passes
    p = sp.Pairs()
    rng = np.random.default_rng(seed)
    f = open(out, "a")  # noqa: SIM115
    t0, seen = time.time(), {}
    hyper = p.types(sp.KEYS["u"])
    assert hyper

    def look(on):
        key = tuple(np.flatnonzero(on).tolist())
        if key in seen:
            return seen[key]
        r = ss.dflat(w, on, rng, 1)
        if r is None or r[0] != (12, 1):
            seen[key] = (99, None)
            return seen[key]
        vevs = [sp.row(w.tag[i], w.q[i]) for i in key]
        s = sp.summary(sp.masses(p, vevs), (5, 6, 8, 40))
        left = {k: s[k][3] - BASE[k] for k in s}
        score = sum(WEIGHT[k] * v for k, v in left.items())
        seen[key] = (score, left)
        f.write(json.dumps({"support": key, "left": left, "unpaired at degree 5, 6, 8, 40": s, "score": score}) + "\n")
        f.flush()
        return seen[key]

    best_all = 99
    while time.time() - t0 < seconds:
        cur = w.maximal(rng)
        sc = look(cur)
        stuck = 0
        while stuck < 25 and time.time() - t0 < seconds:
            # force two fields outside the support in, keep a random part of the rest
            outs = np.flatnonzero(~cur)
            force = rng.choice(outs, size=rng.integers(1, 3), replace=False)
            test = np.zeros(w.n, bool)
            test[force] = True
            if w.violates(test) or w.term(np.flatnonzero(test)) is not None:
                stuck += 1
                continue
            weight = np.where(cur, 30.0, 1.0)
            new = w.maximal(rng, force, weight)
            s2 = look(new)
            if s2[0] < sc[0] or (s2[0] == sc[0] and not (new == cur).all()):
                stuck = 0 if s2[0] < sc[0] else stuck + 1
                cur, sc = new, s2
            else:
                stuck += 1
        if sc[0] < best_all:
            best_all = sc[0]
        print(f"[{time.time() - t0:.0f} s] end {sc} size {int(cur.sum())} best {best_all} seen {len(seen)} cuts {len(w.cuts)}", flush=True)


if __name__ == "__main__":
    main(int(sys.argv[1]), float(sys.argv[2]), sys.argv[3], [int(x) for x in sys.argv[4].split(",")] if len(sys.argv) > 4 else ())
