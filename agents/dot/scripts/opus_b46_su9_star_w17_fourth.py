"""Exhaustive formal W17 direct scalar coefficient at fourth jet."""

import json
from collections import defaultdict
from itertools import product
from math import lcm
from pathlib import Path

import numpy as np
import sympy as sp
from opus_b46_su9_flavor_monoid import GRID
from opus_b46_su9_star_all_flavors import ASS, FIBRES
from opus_b46_su9_star_f10_d2 import K, extend, ring
from opus_b46_su9_star_f12_channels import model
from opus_b46_su9_star_s3 import PERMS, colors
from opus_b46_su9_star_series import Series
from opus_b46_su9_star_w16_direct import setup_pairs


def bases():
    file = Path(__file__).resolve().parents[1] / "data" / "opus_b46_su9_f14_seed.json"
    payload = json.loads(file.read_text())
    R, q = ring("q", K)

    def dec(v):
        return R.from_dict(
            {(int(j),): K([sp.QQ.convert(sp.Rational(a)) for a in b]) for j, b in v.items()}
        )

    m = dec(payload["modulus"])
    data, args, W9 = model()
    ds = [[R(K.from_sympy(x)) for x in args[0]], [dec(x) for x in payload["d2"]]]
    extend(data, args, R, ds, 5, W9, modulus=m)
    return R, q, m, Series(*data[:3], ds[:4], 4, parameters=R, modulus=m)


def fourvec(p, R):
    v = [sp.S.Zero] * 4
    for (k,), x in p.items():
        assert k in (0, 1)
        for j, a in enumerate(reversed(x.to_list())):
            v[2 * k + j] = sp.Rational(a)
    return v


def scale(data):
    d = lcm(*(int(x.q) for x in data.flat))
    return np.array([int(x * d) for x in data.flat], dtype=object).reshape(data.shape), d


def bucket_cases(ts, pairs):
    q = [[0] * 4 for _ in range(9)]
    for j, (x, y) in enumerate(product((1, 2), repeat=2)):
        for f, s in ((GRID[0][0], 1), (GRID[0][y], -1), (GRID[x][0], -1), (GRID[x][y], 1)):
            q[f][j] = s

    def charge(t):
        return tuple(sum(q[f][j] for f in t) for j in range(4))

    keys = [charge(t) + (c,) for c in range(2) for t in ts]
    buckets = defaultdict(list)
    for r, (a, b) in enumerate(pairs):
        buckets[tuple(x + y for x, y in zip(keys[a], keys[b], strict=True))].append(r)
    cases = {}
    for i, t0 in FIBRES.items():
        t = charge(t0[0])
        assert all(charge(v) == t for v in t0)
        e = 0 if i in (2, 5, 8) else 1
        cases[i] = []
        for k, a in sorted(buckets.items()):
            for n in range(3):
                if (k[-1] + n) % 2 != e:
                    continue
                dual = tuple(x - y for x, y in zip(t, k[:4], strict=True)) + (n,)
                if k <= dual and dual in buckets:
                    cases[i].append((np.array(a), np.array(buckets[dual])))
    return cases


def scan(V, pairs, idx, ori, group_par, case_set, active, prime, evals):
    i, j = pairs.T
    for root, x in evals:
        e = np.array([1, root, x, root * x % prime], dtype=np.int64)
        vals = ((V % prime).astype("int64") @ e) % prime
        v = np.zeros((len(pairs), 5), dtype=np.int64)
        for n in range(5):
            for j0 in range(n + 1):
                v[:, n] = (v[:, n] + vals[i, j0] * vals[j, n - j0]) % prime
        for s in active:
            indices, par = group_par[s]
            r = v[idx[:, indices]] * ori[:, indices, None]
            A = (r * par[None, :, None]).reshape((-1, len(indices) * 5))
            B = r[:, :, ::-1].reshape((-1, len(indices) * 5))
            for a, b in case_set[s]:
                z = (A[a] @ B[b].T) % prime
                if np.any(z):
                    u, w = np.argwhere(z != 0)[0]
                    return s, int(a[u]), int(b[w]), int(z[u, w])
    return None


def exact_val(T, ts, pairs, a, b, gs, eps):
    y = T.R.zero
    for g, sgn in zip(gs, eps, strict=True):
        z = T.cv(sgn)
        for i in (*pairs[a], *pairs[b]):
            t = tuple(g[f] for f in ts[i % 84])
            z = T.mul(z, T.dot((T.Cs, T.C)[i // 84], T.wedge(*(T.fs[f] for f in t))))
        y += z
    return y


def main():
    R, q, m, T = bases()
    ts, pairs, idx, ori, parity, _ = setup_pairs()
    p, r = PERMS

    def comp(a, b):
        return tuple(a[b[i]] for i in range(9))

    gs = (tuple(range(9)), p, r, comp(p, r), comp(r, p), comp(p, comp(r, p)))
    assert len(gs) == 6
    group_par = {}
    for s, t0 in FIBRES.items():
        if s in (2, 5, 8):
            j = ASS[t0[0][0]]
            (k,) = [k for k in (1, 2, 5) if colors(gs[k])[j] == j]
            group_par[s] = (np.array([0, k]), np.array([1, -1]))
        else:
            group_par[s] = (np.arange(6), parity)
    agents = []
    for C in (T.Cs, T.C):
        for t in ts:
            y = T.dot(C, T.wedge(*(T.fs[f] for f in t)))
            agents.append([fourvec(y.get((k,), R.zero).rem(m), R) for k in range(5)])
    V, den = scale(np.array(agents, dtype=object))
    red, rd = scale(np.array([fourvec((q**k).rem(m), R) for k in range(5)], dtype=object))
    bound = 6 * 35 * 4**5 * 3**2 * max(map(abs, V.flat)) ** 4 * max(map(abs, red.flat))
    # (sqrt(-3))^5 reduces with |factor| <= 3^2. The reduction of q^k
    # introduces one more field factor and is included in red.
    case_set = bucket_cases(ts, pairs)
    print(
        "case counts",
        [(s, sum(len(a) * len(b) for a, b in p)) for s, p in case_set.items()],
        "bound bits",
        bound.bit_length(),
        flush=True,
    )
    m_coeff = [fourvec(R(m.get((k,), K.zero)), R)[:2] for k in (0, 1)]
    M = 1
    p = 10**7
    active = set(FIBRES)
    while active and M <= 2 * bound:
        p = int(sp.nextprime(p))
        if p % 3 != 1 or rd % p == 0 or den % p == 0:
            continue

        def rmod(a, p=p):
            if int(a.q) % p == 0:
                raise ZeroDivisionError
            return int(a.p) * pow(int(a.q), -1, p) % p

        roots = sp.sqrt_mod(-3, p, all_roots=True)
        ev = []
        try:
            for a in roots:
                c, b = [(rmod(x) + int(a) * rmod(y)) % p for x, y in m_coeff]
                ds = sp.sqrt_mod(b * b - 4 * c, p, all_roots=True)
                if len(ds) != 2:
                    break
                ev.extend([(int(a), (-b + int(d)) * pow(2, -1, p) % p) for d in ds])
        except ZeroDivisionError:
            continue
        if len(ev) != 4:
            continue
        assert 60 * p * p < 2**63
        while True:
            w = scan(V, pairs, idx, ori, group_par, case_set, sorted(active), p, ev)
            if w is None:
                break
            i, a, b, res = w
            inds, par = group_par[i]
            zz = exact_val(T, ts, pairs, a, b, [gs[k] for k in inds], par)
            assert not any(zz.get((k,), R.zero).rem(m) for k in range(4))
            z = zz.get((4,), R.zero).rem(m)
            assert z
            print(
                "nonzero exact",
                i,
                [(j // 84, ts[j % 84]) for j in (*pairs[a], *pairs[b])],
                "coefficient",
                K.to_sympy(z.const()) if set(z) == {(0,)} else z,
                "prime",
                p,
                flush=True,
            )
            active.remove(i)
            if not active:
                break
        M *= p
        print("Pass prime", p, "CRT bits", M.bit_length(), "remaining", sorted(active), flush=True)
    assert active == {2, 5, 8} and M > 2 * bound
    print("Exact zero fourth jet", sorted(active), flush=True)


if __name__ == "__main__":
    main()
