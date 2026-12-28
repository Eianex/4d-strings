# ruff: noqa: E501, E741, N803, N806
r"""One discrete symmetry Z_N and one ratio x for family masses, quark mixing, extra pairs and forces, without superpartners (task relations-5).

Charges are integers modulo N, the vev has charge -1, a term of charge p costs min(p, N - p) powers of x; N = 0 means U(1), cost |p|.  Coefficients are one up to a stated factor; nothing is drawn.
light      charges (q, u, d) of the three families, q_3 = 0, whose six quark masses and three mixings lie within the factor (orders of the masses: least weight of the minors; mixing: |q_i - q_j|)
extra      charges (b of R-bar, a of R) of the extra pairs with the orders that close the forces.  R-bar also couples to the light R: an order n survives only if every light R stays at distance n or more from -b,
           so N >= 2 n + spread of the light charges (`arc`)
full       orders of the light quark masses again with the extra pairs in the matrix
identities both, modulo N, with the signed charges; the second one fixes the sum of the three QQQL charges
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE   (output data/relations5_joint.json)
"""

import itertools
import json
import sys
from collections import Counter
from functools import lru_cache
from math import exp, log
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import relations5 as r5  # noqa: E402

DATA = Path(__file__).resolve().parents[1] / "data" / "relations5_joint.json"
CKM = {(0, 1): 0.225, (1, 2): 0.042, (0, 2): 0.0037}                           # usual values, no source opened
PERM = list(itertools.permutations(range(3)))


def cost(p, N):
    return abs(p) if N == 0 else min(p % N, -p % N)


def minors(M):
    """Orders of the three singular values of a matrix of orders (generic coefficients)."""
    w1 = min(min(r) for r in M)
    w2 = min(M[i][k] + M[j][l] for i in range(3) for j in range(3) if i != j for k in range(3) for l in range(3) if k != l)
    w3 = min(M[0][p[0]] + M[1][p[1]] + M[2][p[2]] for p in PERM)
    return w1, w2 - w1, w3 - w2


def saturate(rows, cols, need, k, table):
    """Least weight of a matching that uses every column in range(need) and k more columns; table[i][j] order or None."""
    @lru_cache(None)
    def go(j, used, left):
        if j == cols:
            return 0 if left == 0 else 999
        best = go(j + 1, used, left) if j >= need else 999
        if j < need or left:
            for i in range(rows):
                if not used >> i & 1 and table[i][j] is not None:
                    best = min(best, table[i][j] + go(j + 1, used | 1 << i, left - (j >= need)))
        return best
    return go(0, 0, k)


def within(order, value, lx, s):
    return abs(order * lx - value) <= s


def light(N, lx, s, span=None):
    """[(q, u, d)] with orders within the factor; charges of u and d sorted."""
    m = r5.measured()
    R = range(N) if N else range(-span, span + 1)
    out = []
    for q1, q2 in itertools.product(R, repeat=2):
        q = (q1, q2, 0)
        if not all(within(cost(q[i] - q[j], N), -log(v), lx, s) for (i, j), v in CKM.items()):
            continue
        side = []
        for names in ("tcu", "bsd"):
            side.append([c for c in itertools.combinations_with_replacement(R, 3) if all(within(n, m[k], lx, s) for n, k in zip(sorted(minors([[cost(a + b, N) for b in c] for a in q])), names, strict=True))])
        out.append((q, *side))
    return out


def extra(N, lights, orders, span=0):
    """Charges [(b, a)] for extra pairs of one kind with these orders next to light fields of charges `lights`: every coupling of a b to another field costs no less than its own mass."""
    R = range(N) if N else range(-span, span + 1)
    n0 = Counter(orders)
    one = {n: [(b, p - b) for b in R for p in {n, -n} if all(cost(b + c, N) >= n for c in lights)] for n in n0}
    for c in itertools.product(*(one[n] for n in n0)):
        pairs = [(z, n) for z, n in zip(c, n0, strict=True) for _ in range(n0[n])]
        if all(cost(b + a2, N) >= n for (b, _), n in pairs for (_, a2), _ in pairs):
            yield [z for z, _ in pairs]


def signed(b, a, n, N):
    """Signed charge of a mass term, |p| = n."""
    p = a + b
    return p if N == 0 else (p % N if p % N == n else -(-p % N))


def full(N, q, u, d, Q, D, U):
    """Orders of the three up and the three down masses with the extra pairs (lists of (b, a)) in the matrices; the couplings of two extra conjugates to the Higgs are left out."""
    out = []
    for c, E in ((u, U), (d, D)):
        rows = [("R", z) for z in (*q, *(a for _, a in Q))] + [("B", b) for b, _ in E]
        cols = [("B", b) for b, _ in Q] + [("R", z) for z in (*c, *(a for _, a in E))]
        # heavy masses first: Q-bar columns must be used, and every conjugate row of E: add its weight by putting it as a needed column of the transpose
        t = [[None if (r[0], z[0]) == ("B", "B") else cost(r[1] + z[1], N) for z in cols] for r in rows]
        nb, ne = len(Q), len(E)
        W = []
        for k in range(4):
            best = 999
            for use in itertools.combinations(range(nb, len(cols)), ne):       # columns taken by the conjugates of E
                head = min((sum(t[len(rows) - ne + i][j] for i, j in enumerate(p)) for p in itertools.permutations(use)), default=0)
                rest = [j for j in range(len(cols)) if j not in use]
                tt = [[t[i][j] for j in rest] for i in range(len(rows) - ne)]
                best = min(best, head + saturate(len(tt), len(rest), nb, k, tt))
            W.append(best)
        out.append(tuple(sorted(W[i + 1] - W[i] for i in range(3))))
    return out


def closing(lx, h, most, tol, factor=1.):
    """[(content, orders, miss)] with the forces closed; each mass free within the factor."""
    out = []
    for c in r5.small(most):
        n = np.array(list(r5.orders(c, h)))
        K, Lam = (n @ np.array([r5.KL[t][i] for t in c]) for i in (0, 1))
        n = n[(n.min(1) > 0) & (n.max(1) * lx < 33.7) & (K * lx > 70) & (K * lx < 170) & (Lam <= 0.1 * K) & (Lam >= -.4 * K)]
        if len(n):
            e, _ = r5.missed(n @ np.array([r5.B[t] for t in c]) * lx)
            for i in np.flatnonzero(e <= tol + sum(np.abs(r5.B[t]).max() for t in c) * log(factor) * 2 / 3 / 2 / np.pi):
                z = e[i] if e[i] <= tol or factor == 1 else r5.slack_miss(list(zip(c, n[i].tolist(), strict=True)), lx, factor)[0]
                if z <= tol:
                    out.append((c, tuple(n[i].tolist()), round(float(e[i]), 2)))
    return out


def search(N, factor, most=5, tol=0.4, step=0.1, first=True, span=14, hmax=None):
    """Joint solutions for one N: counts of the steps and the first solution of each content."""
    s = log(factor)
    count, found = Counter(), {}
    for lx in np.arange(1.0, 7.0, step):
        L = [z for z in light(N, lx, s, span) if z[1] and z[2]]
        if not L:
            continue
        count["values of x with quark masses and mixing"] += 1
        m = r5.measured()
        h = N // 2 if N else hmax
        lep = [[n for n in range(h + 1) if within(n, m[k], lx, s)] for k in ("tau", "mu", "e")]
        if not all(lep):
            continue
        count["and lepton masses"] += 1
        close = closing(lx, h, most, tol, factor)
        count["contents with orders that close the forces"] += len(close)
        for c, n, e in close:
            if "".join(c) in found:
                continue
            by = {t: [k for x, k in zip(c, n, strict=True) if x == t] for t in set(c)}
            hit = joint(N, L, lep, by, lx, s, span)
            for k in hit[0]:
                count[k] += 1
            if hit[1]:
                found["".join(c)] = {"ln(1/x)": round(float(lx), 2), "orders": n, "miss": e, **hit[1]}
    return {"N": N, "factor": factor, **count, "solutions": found}


def joint(N, L, lep, by, lx, s, span):
    m, passed = r5.measured(), set()
    for q, us, ds in L:
        Qs = list(extra(N, q, by["Q"], 2 * span)) if "Q" in by else [[]]
        if not Qs:
            continue
        passed.add("extra Q pairs fit beside the light Q")
        for d in ds:
            Ds = list(extra(N, d, by["d"], 2 * span)) if "d" in by else [[]]
            for u in us:
                Us = list(extra(N, u, by["u"], 2 * span)) if "u" in by else [[]]
                for Q, D, U in itertools.product(Qs, Ds, Us):
                    f = full(N, q, u, d, Q, D, U)
                    if not all(within(n, m[k], lx, s) for v, names in zip(f, ("tcu", "bsd"), strict=True) for n, k in zip(v, names, strict=True)):
                        continue
                    passed.add("light masses kept with the extra pairs")
                    p = [("Q", signed(b, a, n, N)) for (b, a), n in zip(Q, sorted(by.get("Q", [])), strict=True)] + [("d", signed(b, a, n, N)) for (b, a), n in zip(D, sorted(by.get("d", [])), strict=True)] + [("u", signed(b, a, n, N)) for (b, a), n in zip(U, sorted(by.get("u", [])), strict=True)]
                    rest = [(t, n) for t in "LeTO" for n in by.get(t, [])]
                    Nd = sum(q) + sum(d)
                    for z in itertools.product((1, -1), repeat=len(rest)):
                        pp = p + [(t, w * n) for (t, n), w in zip(rest, z, strict=True)]
                        K = sum(r5.KL[t][0] * v for t, v in pp)
                        for le in itertools.product(*lep):
                            for w in itertools.product((1, -1), repeat=3):
                                x = K - sum(a * b for a, b in zip(le, w, strict=True)) + Nd
                                if x == 0 or (N and x % N == 0):
                                    passed.add("first identity")
                                    S = sum(q) + sum(u) + Nd - sum(r5.KL[t][1] * v for t, v in pp)
                                    return passed, {"q": q, "u": u, "d": d, "masses up": f[0], "down": f[1], "signed charges of the lepton masses": [a * b for a, b in zip(le, w, strict=True)], "extra (b, a)": {"Q": Q, "d": D, "u": U}, "signed charges of the extra masses": pp, "sum of 3 q + l over the families": S % N if N else S}
    return passed, None


def arc(rows, N):
    """The bound N >= 2 n + spread for a list of (order of the extra pair, spread of the light charges)."""
    return all(N >= 2 * n + s for n, s in rows)


def main():
    out = {"note": __doc__, "runs": []}
    for factor, tops in ((3, (6, 8, 9, 12, 16, 18)), (5, (4, 6, 8, 9, 12))):
        for N in tops:
            z = search(N, factor)
            out["runs"].append(z)
            print({k: v for k, v in z.items() if k != "solutions"}, len(z["solutions"]), flush=True)
            for k, v in list(z["solutions"].items())[:3]:
                print("   ", k, v, flush=True)
            DATA.write_text(json.dumps(out, indent=0) + "\n")


if __name__ == "__main__":
    main()
    _ = exp
