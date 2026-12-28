# ruff: noqa: E501, E741, N803, N806
r"""One discrete symmetry Z_N and one ratio x for family masses, quark mixing, extra pairs and forces, without superpartners (task relations-5).

Charges are integers modulo N, the vev has charge -1, a term of charge p costs min(p, N - p) powers of x; N = 0 means U(1), cost |p|.  Coefficients are one up to a stated factor; nothing is drawn.
light      charges (q, u, d) of the three families, q_3 = 0, whose six quark masses and three mixings lie within the factor (orders of the masses: least weight of the minors; mixing: |q_i - q_j|)
extra      charges (b of R-bar, a of R) of the extra pairs with the orders that close the forces.  R-bar also couples to the light R: an order n survives only if every light R stays at distance n or more from -b,
           so N >= 2 n + spread of the light charges; if the mixing is to stay, a tie is allowed only with the charge a itself and N >= 2 n + spread + 1
full       orders of the light quark masses again with the extra pairs in the matrix
identities both, modulo N, with the signed charges; the second one fixes the sum of the three QQQL charges
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE   (output data/relations5_joint.json)
"""

import itertools
import json
import sys
from collections import Counter
from functools import lru_cache
from math import log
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


def extra(N, lights, orders, span=0, strict=False):
    """Charges [(b, a)] for extra pairs of one kind with these orders next to light fields of charges `lights`: every coupling of a b to another field costs no less than its own mass; strict: and more, unless the light field has the charge a."""
    R = range(N) if N else range(-span, span + 1)
    n0 = Counter(orders)                                                       # keeps the order of appearance
    one = {n: [(b, p - b) for b in R for p in {n, -n} if all(cost(b + c, N) >= n + (strict and (c - p + b) % (N or 10**6) != 0) for c in lights)] for n in n0}
    for c in itertools.product(*(one[n] for n in n0)):
        pairs = [(z, n) for z, n in zip(c, n0, strict=True) for _ in range(n0[n])]
        if all(cost(b + a2, N) >= n for (b, _), n in pairs for (_, a2), _ in pairs):
            yield [z for z, _ in pairs]


def signed(b, a, n, N):
    """Signed charge of a mass term, |p| = n."""
    p = a + b
    return p if N == 0 else (p % N if p % N == n else -(-p % N))


def dressed(q, c, Q, E, N):
    """Orders of the three light masses of one kind (light charges q and c) with the extra pairs Q and E (lists of (b, a)) in the matrix; the couplings of two extra conjugates to the Higgs are left out."""
    rows = [*q, *(a for _, a in Q)]
    cols = [*(b for b, _ in Q), *c, *(a for _, a in E)]
    t = [[cost(r + z, N) for z in cols] for r in rows]
    nb, W = len(Q), []
    for k in range(4):
        best = 999
        for use in itertools.combinations(range(nb, len(cols)), len(E)):       # columns taken by the conjugates of E
            head = min((sum(cost(E[i][0] + cols[j], N) for i, j in enumerate(p)) for p in itertools.permutations(use)), default=0)
            rest = [j for j in range(len(cols)) if j not in use]
            best = min(best, head + saturate(len(rows), len(rest), nb, k, [[t[i][j] for j in rest] for i in range(len(rows))]))
        W.append(best)
    return tuple(sorted(W[i + 1] - W[i] for i in range(3)))


def full(N, q, u, d, Q, D, U):
    return [dressed(q, u, Q, U, N), dressed(q, d, Q, D, N)]


def closing(lx, h, most, tol, factor=1., cap=99, known=()):
    """[(content, orders, miss)] with the forces closed; each mass free within the factor; orders of the Q pairs at most cap; contents in known are skipped."""
    out = []
    for c in r5.small(most):
        if "".join(c) in known:
            continue
        n = np.array(list(r5.orders(c, h)))
        n = n[n[:, [t == "Q" for t in c]].max(1) <= cap]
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
        cap = max((N - max(q) + min(q)) // 2 if N else 99 for q in (tuple((v + N // 2) % N - N // 2 if N else v for v in z[0]) for z in L))
        close = closing(lx, h, most, tol, factor, cap, found)                  # every content has a Q pair: N >= 2 n + spread
        count["contents with orders that close the forces, Q pairs within the arc"] += len(close)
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
    """(steps passed, first solution) for one content with orders `by` = {type: orders}."""
    m, passed = r5.measured(), set()
    lepton = {sum(z): z for le in itertools.product(*lep) for z in itertools.product(*((n, -n) for n in le))}
    for q, us, ds in L:
        for Q in extra(N, q, by["Q"], 2 * span, strict=True):
            passed.add("extra Q pairs fit beside the light Q")

            def side(cs, t, names, Q=Q, q=q):
                for c in cs:
                    for E in extra(N, c, by[t], 2 * span) if t in by else [[]]:
                        f = dressed(q, c, Q, E, N)
                        if all(within(n, m[k], lx, s) for n, k in zip(f, names, strict=True)):
                            yield c, E, f
            up = next(side(us, "u", "tcu"), None)
            if up is None:
                continue
            for d, D, fd in side(ds, "d", "bsd"):
                passed.add("light masses kept with the extra pairs")
                u, U, fu = up
                V = direct({"q": q, "u": u, "d": d, "extra (b, a)": {"Q": Q, "d": D, "u": U}}, N)[1]
                if not all(within(round(o), -log(v), lx, s) for o, v in zip(V, (0.225, 0.042, 0.0037), strict=True)):
                    continue
                passed.add("mixing read from the matrices")
                p = [(t, signed(b, a, n, N)) for t, E in (("Q", Q), ("d", D), ("u", U)) for (b, a), n in zip(E, sorted(by.get(t, []), key=list(Counter(by.get(t, []))).index), strict=True)]
                rest = [(t, n) for t in "LeTO" for n in by.get(t, [])]
                Nd = sum(q) + sum(d)
                for z in itertools.product((1, -1), repeat=len(rest)):
                    pp = p + [(t, w * n) for (t, n), w in zip(rest, z, strict=True)]
                    x = sum(r5.KL[t][0] * v for t, v in pp) + Nd                # must be N_e
                    for ne, le in lepton.items():
                        if x == ne or (N and (x - ne) % N == 0):
                            passed.add("first identity")
                            S = sum(q) + sum(u) + Nd - sum(r5.KL[t][1] * v for t, v in pp)
                            return passed, {"orders of V_us, V_cb, V_ub": V, "q": q, "u": u, "d": d, "masses up": fu, "down": fd, "signed charges of the lepton masses": le, "extra (b, a)": {"Q": Q, "d": D, "u": U}, "signed charges of the extra masses": pp, "sum of 3 q + l over the families": S % N if N else S}
    return passed, None


def direct(z, N, big=16, digits=130):
    """Orders of the up and down masses and of |V_us|, |V_cb|, |V_ub| read from the matrices themselves at x = 10^-big, with fixed complex coefficients of size one: a check of the counting of weights."""
    import mpmath as mp
    mp.mp.dps = digits
    k = itertools.count(1)
    coef = lambda: mp.expjpi(mp.sqrt(2) * next(k) ** 2) * (1 + mp.frac(mp.sqrt(3) * next(k))) / 2  # noqa: E731
    x = mp.mpf(10) ** -big
    E = {t: v for t, v in z["extra (b, a)"].items()}
    allof = lambda light, t: [*light, *(a for _, a in E[t])]  # noqa: E731
    mat = lambda r, c: mp.matrix([[coef() * x ** cost(i + j, N) for j in c] for i in r])  # noqa: E731

    def null(M, n):
        """Orthonormal basis of the vectors v with v^T M = 0 (n of them)."""
        if M is None:
            return mp.eye(n)
        w, v = mp.eighe(M.conjugate() * M.T)
        return v[:, :n]                                                        # increasing eigenvalues
    q = allof(z["q"], "Q")
    qn = null(mat(q, [b for b, _ in E["Q"]]) if E["Q"] else None, 3)
    left, orders = [], []
    for t in "ud":
        c = allof(z[t], t)
        cn = null(mat(c, [b for b, _ in E[t]]) if E[t] else None, 3)
        Y = qn.T * mat(q, c) * cn
        w, v = mp.eighe(Y * Y.H)
        left.append(v)
        orders.append(sorted(round(float(mp.log10(abs(e))) / -2 / big, 2) for e in w))
    V = left[0].H * left[1]                                                    # rows and columns from the lightest to the heaviest
    return orders, [round(-float(mp.log10(abs(V[i, j]))) / big, 2) for i, j in ((0, 1), (1, 2), (0, 2))]


def main():
    out = {"note": __doc__, "runs": []}
    for factor, tops in ((5, (4, 6, 8, 9)), (3, (6, 8, 9, 12, 16))):
        for N in tops:
            z = search(N, factor, step=0.2 if N > 12 else 0.1)
            out["runs"].append(z)
            print({k: v for k, v in z.items() if k != "solutions"}, len(z["solutions"]), flush=True)
            for k, v in list(z["solutions"].items())[:3]:
                print("   ", k, v, flush=True)
            DATA.write_text(json.dumps(out, indent=0) + "\n")


if __name__ == "__main__":
    main()
