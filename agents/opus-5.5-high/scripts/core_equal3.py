# ruff: noqa: E501, E741
r"""core-equal3: is the 3 of the third step the number of inner planes?  (report core-equal3.md, R14280 to R14299)

turns  : every turn of the six inner directions with integer matrix, no still plane, determinant one: NS start of g and of all its powers, supercharge up to a sign
planes : copies of the quark doublet that a third with fixed left lattice gives per plane, for each simple left force that holds colour and the weak force
fourteen : the fourteen stored strings with the third alone on E6 (core_second2.json): net Q, u, d, L, e from the planes and from the points
"""
import collections
import contextlib
import io
import itertools
import json
import subprocess
import sys
from fractions import Fraction as F
from math import gcd, lcm

import numpy as np

H, OUT = F(1, 2), sys.stdout


def fold(t):
    t %= 1
    return min(t, 1 - t)


def start(a):
    return -H + sum(map(fold, a), F(0)) / 2


def charge(a):
    """A right spinor component comes back up to a sign."""
    return any((a[0] + s * a[1] + r * a[2]) % 1 == 0 for s in (1, -1) for r in (1, -1))


def turns():
    # angles in [0, 1/2] of each irreducible integer block, as half-planes: d and its number of directions
    block = {d: [F(k, d) for k in range(1, d) if gcd(k, d) == 1] for d in range(2, 19)}
    block = {d: v for d, v in block.items() if len(v) <= 6}
    out = set()
    for n in range(1, 7):
        for c in itertools.combinations_with_replacement(block, n):
            if sum(len(block[d]) for d in c) == 6 and sum(d == 2 for d in c) % 2 == 0:
                x = sorted(fold(t) for d in c for t in block[d])
                out.add(tuple(x[::2]))
    print("turns with no still plane:", len(out))
    S = collections.defaultdict(list)
    for a in sorted(out, key=lambda a: (lcm(*(t.denominator for t in a)), a)):
        N = lcm(*(t.denominator for t in a))
        e = [start([k * t for t in a]) for k in range(1, N)]
        q, name = charge(a), "(" + ", ".join(map(str, a)) + ")"
        if e[0] == 0 or q or min(e) >= 0:
            print(f"  order {N:2d} {name:20s} start {str(e[0]):6s} lowest of the powers {str(min(e)):6s} supercharge up to sign {q}")
        for key, ok in (("g at 0", e[0] == 0), ("g at 0, no power below", e[0] == 0 and min(e) >= 0), ("no power below 0", min(e) >= 0), ("supercharge up to sign", q), ("equal planes", len(set(a)) == 1), ("equal, supercharge", q and len(set(a)) == 1)):
            if ok:
                S[key].append(name)
        assert not (e[0] == 0 and not q)
    for k, v in S.items():
        print(k, len(v), " ".join(v))
    print("equal planes, start by number of planes n and angle t")
    for n in range(1, 5):
        print("  n", n, {str(t): str(-H + n * t / 2) for t in (F(1, 6), F(1, 4), F(1, 3), H)})


def cartan(k, n):
    edges = [(i, i + 1) for i in range(n - 1)] if k == "A" else [(i, i + 1) for i in range(n - 2)] + [(n - 3 if k == "D" else 2, n - 1)]
    C = 2 * np.eye(n, dtype=int)
    for i, j in edges:
        C[i, j] = C[j, i] = -1
    return C


def roots(C):
    R, new = set(), {tuple(r) for r in np.eye(len(C), dtype=int)}
    while new:
        R |= new
        new = {tuple(np.array(r) - (np.array(r) @ C[i]) * np.eye(len(C), dtype=int)[i]) for r in new for i in range(len(C))} - R
    return np.array(sorted(R))


def planes():
    print("net copies of (3,2) with phase 1/3 minus 2/3; each comes once per plane, three planes")
    for k, n in (("A", 4), ("A", 5), ("A", 7), ("D", 5), ("D", 6), ("D", 7), ("D", 8), ("E", 6), ("E", 7), ("E", 8)):
        C = cartan(k, n)
        R = roots(C)
        G = R @ C @ R.T
        phases = np.array(list(itertools.product(range(3), repeat=n)))
        seen = collections.Counter()
        a = 0
        b = int(np.flatnonzero(G[a] == -1)[0])
        ws = {}
        for w in np.flatnonzero((G[a] == 0) & (G[b] == 0)):          # weak roots, one for each kind of place (number of doublets, commuting roots)
            top = (G[a] == 1) & (G[b] == 0) & (G[w] == 1)
            ws.setdefault((int(top.sum()), int(((G[a] == 0) & (G[b] == 0) & (G[w] == 0)).sum())), (w, top))
        for key, (w, top) in ws.items():
            ok = ((phases @ R[[a, b, w]].T) % 3 == 0).all(1)
            ph = (phases[ok] @ R[top].T) % 3
            net = np.abs((ph == 1).sum(1) - (ph == 2).sum(1))
            seen[key] = sorted(set(net.tolist()))
        print(f"  {k}{n} roots {len(R)}: (number of (3,2), roots left over) -> possible net:", dict(seen))


def fourteen():
    import core_second2 as S
    d = json.loads(subprocess.run(["git", "show", "HEAD:agents/opus-5.5-high/data/core_second2.json"], capture_output=True, text=True, check=True).stdout)
    study, full = S.study, S.shifts

    def look(P, kind, al, ic, iw, c, w, Y):
        r = study(P, kind, al, ic, iw, c, w, Y)
        if r:
            x, n = S.table(P, c, w, Y), {}
            for name, k in S.KINDS.items():
                o = (k[1], k[0], k[2], -k[3] + 0.)
                hit = lambda z, m: int(((np.abs(x - np.array(z)) < .01).all(1) & m).sum())          # noqa: E731
                n[name] = tuple(3 * (hit(k, m) - hit(o, m)) for m in (kind == 9, kind != 9))
            print("    planes + points:", " ".join(f"{a} {p}{q:+d}" for a, (p, q) in n.items()), "| k_Y", round(float(2 * Y @ Y), 3), "| Hu classes", r["Hu classes"], "| up", r["up terms"], file=OUT, flush=True)
        return r
    S.study = look
    for tag, v in d.items():
        if v["list"] and tag != "control M21":
            print("  ", tag, "strings", len(v["list"]), flush=True)
            want = [r["v"] for r in v["list"]]
            S.shifts = lambda L, la, o=True, want=want: (len(want), np.array(want))
            with contextlib.redirect_stdout(io.StringIO()):
                S.run(tag, "/dev/null")
    S.study, S.shifts = study, full


if __name__ == "__main__":
    {"turns": turns, "planes": planes, "fourteen": fourteen}[sys.argv[1]]()
