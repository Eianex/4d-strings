# ruff: noqa: E501
r"""Task origin-13, part 1: is there a compensated half turn in D = 8 without tachyons?

First the square.  sigma^2 is an ordinary shift S2.  In the sectors of sigma^2 the tachyons in classes that the exchange moves come in pairs {P, nu P}: one combination always
survives sigma ("forced").  So S2 must have none.  `complete` lists every S2 of a given order (no draws); `climb` is a bounded descent for the larger cases, on S2 alone and then on
the half shifts v of the squares that pass.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE complete CASE N | python FILE climb|roots CASE N SECONDS SEED
"""
import itertools
import sys
import time
from collections import Counter

import numpy as np
from origin13_counts import lift
from origin13_eight import EV, S3, SIG, Eight, coset, models

MOVED = {1: [(1, -1, 0), (1, 0, 1), (1, 0, -1), (-1, 0, -1), (-1, 0, 1)], 0: [(1, 0, 0), (-1, 0, 0)]}


def square_order(e, S, top):
    """Order of the shift S2 if its levels match at that order, else None."""
    for o in range(1, top + 1):
        if e.inside(o * S)[0]:
            E = o * (((EV + S) ** 2 * SIG).sum() / 2 - 0.5)
            return o if abs(E - round(E)) < 1e-5 else None
    return None


def forced(e, S, o, best=1e9):
    """Number of forced tachyons (momenta, one of each conjugate pair of sectors)."""
    tot = 0
    for j in range(1, o // 2 + 1):
        for w in MOVED[j % 2]:
            R = np.r_[np.array(w) / S3, (sum(w) + 1 + j) % 2, 0, 0]
            s = lift(e, R - j * S[18:] - EV[18:]) + EV + j * S
            Q = coset(e.Lb, s[:18], R[:3] @ R[:3] + 1, 0)
            Q = Q[np.abs((Q**2).sum(1) - R[:3] @ R[:3] - 1) < 1e-5]
            ph = ((np.c_[Q, np.tile(R, (len(Q), 1))] * SIG) @ S - j * (S * SIG) @ S / 2) % 1
            tot += int((np.minimum(ph, 1 - ph) < 1e-5).sum())
        if tot > best:
            break
    return tot


def frame(case, n):
    nm, N, m = list(models())[case]
    e = Eight(N, m)
    g0, kl = e.affine(n)
    return nm, e, g0, kl[:, :18]


def left(x):
    return np.r_[x, np.zeros(6)]


def complete(case, n):
    nm, e, g0, K = frame(case, n)
    out, keep = Counter(), []
    for c in itertools.product(range(n // 2), repeat=len(K)):
        S = 2 * g0 / n + left(np.array(c) @ K * 2 / n)
        o = square_order(e, S, n // 2)
        if o is None:
            out["not level matched"] += 1
        elif forced(e, S, o, 0):
            out["forced tachyons"] += 1
        else:
            pure = bool(e.inside(S - EV)[0])
            out["no forced tachyon, S2 = (-1)^F" if pure else "no forced tachyon, other"] += 1
            keep += [] if pure else [c]
    return nm, dict(out), keep


def tachyons(e, v, n, best=1e9):
    """Tachyonic momenta after the projections, one of each conjugate pair of sectors."""
    t = 0
    for k in range(1, n // 2 + 1, 2):
        t += sum(x for _, x in e.tach_odd(v, k))
        if t > best:
            return t
    for j in range(n // 4 + 1):
        t += sum(x for _, x in e.tach_even(v, j))
        if t > best:
            return t
    return t


def descend(cost, start, move, steps, clock, t0=3.0, rng=None):
    c, b = start, cost(start, 1e9)
    best = (b, c)
    for it in range(steps):
        if b == 0 or time.time() > clock:
            break
        d = move(c)
        if d is None:
            continue
        lim = b - (t0 * (1 - it / steps) + 0.05) * np.log(rng.random() + 1e-12)
        x = cost(d, lim)
        if x <= lim:
            b, c = x, d
        if b < best[0]:
            best = (b, c)
    return best


def climb(case, n, T, seed):
    rng = np.random.default_rng(seed)
    nm, e, g0, K = frame(case, n)
    sh = coset(K, np.zeros(18), 4.01, 0.0)
    sh = np.vstack([sh[(sh**2).sum(1) > 0.1], K, -K])
    sq = lambda c: 2 * g0 / n + left(c * 2 / n)  # noqa: E731
    ok = lambda c: square_order(e, sq(c), n // 2)  # noqa: E731
    step = lambda c: next((d for d in (c + sh[rng.integers(len(sh))] + (rng.random() < 0.6) * sh[rng.integers(len(sh))] for _ in range(60)) if ok(d)), None)  # noqa: E731
    t0, mins, good, res = time.time(), Counter(), [], []
    while time.time() - t0 < T:
        c = next(d for d in (rng.integers(0, n // 2, len(K)) @ K for _ in range(100000)) if ok(d))
        b, c = descend(lambda d, lim: forced(e, sq(d), ok(d), lim), c, step, 400, t0 + T, rng=rng)
        mins[b] += 1
        if b == 0 and not e.inside(sq(c) - EV)[0]:
            good.append(c)
    base = ((g0 - n / 2 * e.beta) / n)[:18]
    v = lambda c: e.shift(base + c / n)  # noqa: E731
    t1 = time.time()
    for i, c in enumerate(good):
        hop = lambda a, k: next((d for d in (a + n // 2 * (rng.integers(0, 2, len(K)) if k else (rng.integers(len(K)) == np.arange(len(K))) * 1) @ K for _ in range(60)) if e.order(v(d), n) == n), None)  # noqa: B023, E731
        s = hop(c, True)
        if s is None:
            res.append((None, None))
            continue
        res.append(descend(lambda d, lim: tachyons(e, v(d), n, lim), s, lambda a, h=hop: h(a, False), 150, t1 + T * (i + 1) / len(good), rng=rng))
    done = [r for r in res if r[0] is not None]
    b = min(done, key=lambda r: r[0]) if done else None
    out = dict(case=nm, n=n, climbs=sum(mins.values()), least_forced=sorted((int(a), k) for a, k in mins.items())[:3], squares=len(good), without_level_matched_root=len(res) - len(done), least=float(b[0]) if b else None)
    if b:
        w = v(b[1])
        out["odd"] = [[(float(a), int(q)) for a, q in e.tach_odd(w, k)] for k in range(1, n // 2 + 1, 2)]
        out["even"] = [[(float(a), float(q)) for a, q in e.tach_even(w, j)] for j in range(n // 4 + 1)]
        out["v"] = [round(float(x), 9) for x in w[:18]]
    return out


def roots(case, n, T, seed):
    """Squares without forced tachyons found by descent and, for each, how the levels of ALL its half shifts fail: Counter of (order of S2, {order or (order, order x level mod 1): number})."""
    rng = np.random.default_rng(seed)
    nm, e, g0, K = frame(case, n)
    sh = coset(K, np.zeros(18), 4.01, 0.0)
    sh = np.vstack([sh[(sh**2).sum(1) > 0.1], K, -K])
    ok = lambda c: square_order(e, 2 * g0 / n + left(c * 2 / n), n // 2)  # noqa: E731
    step = lambda c: next((d for d in (c + sh[rng.integers(len(sh))] + (rng.random() < 0.6) * sh[rng.integers(len(sh))] for _ in range(60)) if ok(d)), None)  # noqa: E731
    base, out, t0 = ((g0 - n / 2 * e.beta) / n)[:18], Counter(), time.time()
    while time.time() - t0 < T:
        c = next(d for d in (rng.integers(0, n // 2, len(K)) @ K for _ in range(100000)) if ok(d))
        b, c = descend(lambda d, lim: forced(e, 2 * g0 / n + left(d * 2 / n), ok(d), lim), c, step, 400, t0 + T, rng=rng)
        if b:
            continue
        r = Counter()
        for d in itertools.product((0, 1), repeat=len(K)):
            o = e.order(e.shift(base + (c + n // 2 * np.array(d) @ K) / n), n)
            r[o if isinstance(o, int) or o is None else (o[0], round(float(o[0] * o[2] % 1), 3))] += 1
        out[ok(c), tuple(sorted(r.items(), key=str))] += 1
    return nm, n, dict(out)


if __name__ == "__main__":
    a = sys.argv
    if a[1] == "roots":
        print(roots(int(a[2]), int(a[3]), float(a[4]), int(a[5])), flush=True)
        sys.exit()
    print(complete(int(a[2]), int(a[3])) if a[1] == "complete" else climb(int(a[2]), int(a[3]), float(a[4]), int(a[5])), flush=True)
