"""Exact right-momentum reconstruction and the weighted F8/F9 repair screen.

Run with Opus-b R5031 src; --output saves the exact right-momentum dictionary.
Local picture-changing tests are necessary on-shell correlator screens only.
The extra fourteen physical quartics have the full cut certificate documented
in OPUS-E6-4-F9.md. No all-order or F9 flatness is asserted.
"""

import argparse
import ast
import pickle
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path

import numpy as np
import sympy as sp
from opus_e6_monodromy4_quartic_physical import (
    M,
    conv,
    coord,
    cut_norms,
    delta,
    m,
    right_candidates,
    right_frame,
    s,
)
from opus_e6_repetition_embeddings import decomp as sm_decomp
from opus_e6_repetition_embeddings import one
from strings4d import front_b25 as f

VEVS = (0, 1, 3, 7, 18, 33, 37, 38, 42, 46, 50, 51, 54, 76, 80, 84, 87, 104, 106)
REPAIR = ((74, 4), (70, 4), (91, 5))
PROPOSED = ((45, 3), (49, 3), (53, 3), (69, 6), (73, 6), (77, 6), (81, 6))
SOURCES9 = {16, 55, 58, 59, 62, 63}
QUARTICS = (
    (46, 76, 59, 81),
    (46, 77, 59, 80),
    (46, 73, 63, 80),
    (50, 76, 55, 81),
    (50, 77, 55, 80),
    (50, 69, 63, 80),
    (58, 73, 51, 80),
    (62, 69, 51, 80),
    (54, 73, 55, 80),
    (54, 69, 59, 80),
    (74, 45, 63, 80),
    (70, 49, 63, 80),
    (74, 53, 55, 80),
    (70, 53, 59, 80),
)


def all_right(j):
    a, spec, gram, F = j
    G = sp.Matrix(gram.tolist())
    o = f.orbifold(m, a, "Z6-II")
    hh = sp.Matrix([o.h]) * m.coords
    hh[:, 6:12] = sp.zeros(1, 6)
    H0 = (hh + delta) * conv + s
    Q, H, J, K = right_frame(H0)
    v = sp.Matrix([o.v])
    ns = (H * M * H.T)[0] - (v * v.T)[0]
    assert ns == 157
    c1, c3 = right_candidates(1), right_candidates(3)
    D, count, gs = {}, Counter(), Counter()
    for k, S in spec.items():
        for (q, r, _), n in S.items():
            if r[0] != -sp.S.Half:
                continue
            q, r = tuple(map(sp.Rational, q)), tuple(map(sp.Rational, r))
            p = sp.Matrix([q]) * G.inv() * F
            if k == 0:
                assert sum(t * t for t in r) == 1
                pp = (0,) * 6
            else:
                assert k in (1, 3)
                found = [
                    (aa, dd, u)
                    for aa, dd, u in (c1 if k == 1 else c3)
                    if all(t.q == 1 for t in (p + u - k * H) * M * J.T)
                ]
                good = [
                    (aa, dd, u)
                    for aa, dd, u in found
                    if ((2 * (p + u) * M * H.T)[0] + 2 * (sp.Matrix([r]) * v.T)[0] - k * ns)
                    % 1
                    == 0
                ]
                assert len(good) == 1
                aa, dd, u = good[0]
                pp = tuple(int(x * 6) for x in (*aa, *dd))
                assert -(u * M * u.T)[0] + sum(t * t for t in r) == 1
                gs[k, len(found), len(good)] += n
            if (k, r, q) in D:
                assert D[k, r, q] == pp
            D[k, r, q] = pp
            count[k] += n
    assert len(D) == 393 and count == {0: 160, 1: 81, 3: 179}
    assert gs == {(1, 1, 1): 81, (3, 2, 1): 179}
    print("all right momenta (multiplicities)", count, gs, flush=True)
    return D, Q, H, K


def sm_fields(j):
    _, groups, *_ = one(j, expected_roots=30)
    Y = sp.Matrix(
        [0, -sp.Rational(5, 3), -sp.S.Half, -sp.Rational(1, 3), -sp.Rational(2, 3),
         sp.Rational(3, 2), -1, -1, 1, 0, 0, 0, 0, 0]
    )
    G = sp.Matrix(j[2].tolist())
    R = sp.Matrix.vstack(groups[3][2][::-1, :], groups[2][2][0, :])
    N = sp.Matrix.hstack(*(R * G).nullspace())
    inv = sp.Matrix.vstack(R, N.T).inv()
    T8 = groups[2][2][0, :] + 2 * groups[2][2][1, :]
    fields = []
    for sec, S in j[1].items():
        hist = defaultdict(Counter)
        for (q, r, _), n in S.items():
            if r[0] != -sp.S.Half or all(t == -sp.S.Half for t in r):
                continue
            q = sp.Matrix(q)
            if (Y.T * q)[0]:
                continue
            cen = tuple(N.T * q)
            lab = tuple(map(int, R * q))
            hist[tuple(map(sp.Rational, r)), cen][lab] += n
        for (r, cen), dist in hist.items():
            n = sm_decomp(dist)[0, 0, 0]
            if n:
                q = inv * sp.Matrix([0, 0, 0, *cen])
                fields.append((sec, r, tuple(q), (T8 * q)[0], n))
    fixture = next(
        ast.literal_eval(stmt.value)
        for stmt in ast.parse(Path(__file__).with_name("opus_e6_monodromy4_SM_D7.py").read_text()).body
        if isinstance(stmt, ast.Assign)
        and any(isinstance(t, ast.Name) and t.id == "FIXTURE" for t in stmt.targets)
    )
    I = []
    for sec, r6, q3, _ in fixture:
        r = tuple(sp.Rational(t, 6) for t in r6)
        q = tuple(sp.Rational(t, 3) for t in q3)
        idx = next(i for i, f0 in enumerate(fields) if f0[:3] == (sec, r, q))
        I.append(idx)
    assert len(fields) == 111 and tuple(I) == VEVS
    return fields


def sums(vs):
    return tuple(map(sum, zip(*vs)))


def local_options(pr, h):
    # All height-allowed roots (even if a particular current coefficient
    # were zero). Hence a veto from this superset is conservative.
    roots = [[], [], []]
    for a in ((1, 0), (0, 1), (1, 1), (-1, 0), (0, -1), (-1, -1)):
        if sum(a) % 3 == 1:
            roots[1].append(tuple(t * 6 for t in a) + (0,) * 4)
    for d in product((-1, 0, 1), repeat=4):
        if sum(x * x for x in d) != 2:
            continue
        ht = sum(x * y for x, y in zip(d, (3, 2, 1, 0))) % 6
        if ht in (1, 3):
            roots[0 if ht == 1 else 2].append((0, 0) + tuple(6 * t for t in d))

    def dot(p, r):
        return (
            2 * p[0] * r[0] + 2 * p[1] * r[1] - p[0] * r[1] - p[1] * r[0]
            + sum(x * y for x, y in zip(p[2:], r[2:]))
        )

    # No individual grade-allowed term has a stronger pole that could
    # feed the simple pole through spacetime-momentum descendants.
    assert all(dot(p, a) + 6*h[i][k] >= -36
               for i,p in enumerate(pr) for k in range(3) for a in roots[k])
    opts = []
    for i, p in enumerate(pr):
        opts.append(
            tuple(
                tuple(int(j == k) for j in range(3)) + a
                for k in range(3)
                for a in roots[k]
                if dot(p, a) == -36 - 6 * h[i][k]
            )
        )
    assert all(opts)
    if len(opts)==111:
        assert Counter(len(x) for x in opts) == {3: 21, 5: 58, 6: 32}
    return opts


class Screen:
    def __init__(self, fields, right):
        self.fields = fields
        self.pr = [right[k, tuple(map(sp.Rational, r)), q] for k, r, q, *_ in fields]
        self.h = np.array([tuple(int((t - sp.S.Half) * 6) for t in f0[1][1:]) for f0 in fields])
        self.q = np.array([tuple(int(t * 3) for t in f0[2]) for f0 in fields])
        assert all((3 * x).q == 1 for f0 in fields for x in f0[2])
        self.secs = np.array([f0[0] for f0 in fields])
        self.r = np.array([int((k == 1 and self.pr[i][:2] == (2, 2)) or r[2] == -sp.S.Half)
                           for i, (k, r, *_rest) in enumerate(fields)])
        self.ext = defaultdict(list)
        for i, q in enumerate(self.q):
            self.ext[tuple(q)].append(i)
        self.opt = local_options(self.pr, self.h)

    @lru_cache(None)
    def possible(self, mon):
        """One failing local picture distribution suffices for on-shell veto.

        H sum of each chiral scalar is -1, so only +1 internal steps can
        contribute. No spacetime-momentum term can evade this test.
        """
        n = len(mon)
        H = self.h[list(mon)].sum(axis=0)
        P = sums([self.pr[i] for i in mon])
        assert n >= 3
        if any(t % 6 or t > -6 for t in H):
            return False, None
        net = tuple(-1 - t // 6 for t in H)
        assert sum(net) == n - 3
        target = net + tuple(-t for t in P)
        if n == 3:
            return target == (0,) * 9, tuple(mon)
        patterns = {
            tuple(mon[i] for i in range(n) if i not in ix)
            for ix in combinations(range(n), 3)
        }
        for rest in sorted(patterns, key=lambda a: (sum(len(self.opt[j]) for j in a), a)):
            cur = {(0,) * 9}
            for j in rest:
                cur = {
                    tuple(a + b for a, b in zip(x, y))
                    for x in cur
                    for y in self.opt[j]
                    if all(x[i] + y[i] <= net[i] for i in range(3))
                }
                if not cur:
                    break
            if target not in cur:
                return False, rest
        return True, None

    def sources(self, weight, extras):
        """All Cartan+giro+H+R monomials at weighted F order."""
        out = defaultdict(list)
        I = list(VEVS)
        qq, hh, ss, rr = self.q[I], self.h[I], self.secs[I], self.r[I]
        minw = min(w for _, w in extras)
        for n in range(weight // minw + 1):
            for ex in combinations_with_replacement(range(len(extras)), n):
                wx = sum(extras[i][1] for i in ex)
                if wx > weight:
                    continue
                nm = weight - wx
                if nm + n < 2:
                    continue
                exs = [extras[i][0] for i in ex]
                qe = self.q[exs].sum(axis=0)
                he = self.h[exs].sum(axis=0)
                se, re = self.secs[exs].sum(), self.r[exs].sum()
                for ix in combinations_with_replacement(range(len(I)), nm):
                    xx = list(ix)
                    Q = tuple(-(qq[xx].sum(axis=0) + qe))
                    if Q not in self.ext:
                        continue
                    H = hh[xx].sum(axis=0) + he
                    T, RR = ss[xx].sum() + se, rr[xx].sum() + re
                    for i in self.ext[Q]:
                        if (
                            (T + self.secs[i]) % 6
                            or (RR + self.r[i]) % 3 != 1
                            or any((H + self.h[i]) % 6)
                            or any(H + self.h[i] > -6)
                        ):
                            continue
                        mon = (i, *[I[j] for j in ix], *exs)
                        hit, why = self.possible(tuple(sorted(mon)))
                        out[len(mon), len(exs), hit].append((i, mon, why))
        print("F weight", weight, [(key, len(v), sorted({i for i,*_ in v})) for key,v in sorted(out.items())], flush=True)
        return out

    def hessian(self, cols, degree):
        tar = defaultdict(list)
        for j in cols:
            for i in range(len(self.fields)):
                tar[tuple(-self.q[i]-self.q[j]),(-self.secs[i]-self.secs[j])%6,(1-self.r[i]-self.r[j])%3].append((i,j))
        ans = []
        for n in range(1,degree-1):
            for ix in combinations_with_replacement(VEVS,n):
                xx = list(ix)
                Q = tuple(self.q[xx].sum(axis=0))
                T, R0 = self.secs[xx].sum()%6,self.r[xx].sum()%3
                if (Q,T,R0) not in tar:
                    continue
                H = self.h[xx].sum(axis=0)
                for i,j in tar[Q,T,R0]:
                    if any((H+self.h[i]+self.h[j])%6) or any(H+self.h[i]+self.h[j]>-6):
                        continue
                    hit,why=self.possible(tuple(sorted((i,j,*ix))))
                    ans.append((n+2,i,j,ix,hit,why))
        return ans


def prove_quartics(j, screen, Q, H, K):
    G = sp.Matrix(j[2].tolist())
    F = j[3]
    for mon in QUARTICS:
        mon = tuple(sorted(mon,key=lambda i:(screen.fields[i][0],screen.pr[i][2:]!=(0,-1,-2,-3))))
        p = sp.Matrix([screen.fields[i][2] for i in mon])*G.inv()*F
        assert p*M*p.T == sp.eye(4)*sp.Rational(4,3)-sp.ones(4)/3
        r = [screen.pr[i] for i in mon]
        assert [x[2:] for x in r] == [(0,-1,-2,-3)]*2+[(-3,2,1,0),(-3,0,3,0)]
        assert set(x[:2] for x in r[:3]) == {(0,-2),(2,2),(-2,0)}
        p += sp.Matrix.vstack(*(coord([sp.Rational(t,6) for t in x[:2]], [sp.Rational(t,6) for t in x[2:]]) for x in r))
        alpha = coord((0,0),(1,0,0,1))
        assert not any(sp.ones(1,4)*p+alpha)
        p += sp.Matrix.vstack(sp.zeros(3,28),alpha)
        cut_norms(Q,H,K,p)
        print("certified physical quartic (same proof)",mon,flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("input", help="trusted toral output")
    parser.add_argument("--output", help="optional right momentum/jet pickle")
    args = parser.parse_args()
    with open(args.input,"rb") as f0:
        data=pickle.load(f0)
    j=next(j for j in data if j[0]==(0,0,1,0,1,1))
    D,Q,H,K=all_right(j)
    fields=sm_fields(j)
    screen=Screen(fields,D)
    for mon in ((57,74,51,80),(61,70,51,80),(100,91,38)):
        assert screen.possible(tuple(sorted(mon)))[0]
    jets={}
    for w in (6,7,8):
        jets[w]=screen.sources(w,REPAIR+PROPOSED)
    assert {k:len(v) for k,v in jets[6].items()} == {(7,0,True):3,(4,1,True):2,(3,1,True):1}
    assert {k:len(v) for k,v in jets[7].items()} == {(8,0,False):1}
    assert jets[7][8,0,False][0][0]==65
    assert {k: len(v) for k, v in jets[8].items()} == {
        (4,1,True):10,(4,2,True):4,(6,1,False):2,(6,1,True):6,
        (7,1,True):10,(9,0,False):2,(9,0,True):6,
    }
    surviving={i for k,v in jets[8].items() if k[2] for i,*_ in v}
    assert surviving==SOURCES9
    # For proposed t^3 columns, no lower-order entries even before right sieve.
    hs=screen.hessian([45,49,53],7)
    assert len(hs)==10 and all(d==7 and hit for d,i,j0,ix,hit,why in hs)
    assert {i for d,i,j0,ix,hit,why in hs}==SOURCES9
    print("t^3 columns:",hs,flush=True)
    # Ward charge links at F9, with unique root from the support.
    roots={tuple(map(sp.Rational,q)) for (q,r,_),n in j[1][0].items() if r[0]==1 and not any(r[1:]) and any(q)}
    ward=defaultdict(list)
    for i in SOURCES9:
        for j0 in VEVS:
            if fields[i][:2]!=fields[j0][:2]:
                continue
            r=tuple(x-y for x,y in zip(fields[i][2],fields[j0][2]))
            if r in roots:
                ward[r].append((i,j0))
    assert len(ward)==1 and set(next(iter(ward.values())))=={(16,38),(58,46),(62,50),(63,51)}
    print("Ward",dict(ward),flush=True)
    prove_quartics(j,screen,Q,H,K)
    if args.output:
        with open(args.output,"wb") as f0:
            pickle.dump((D,jets,hs,dict(ward)),f0)


if __name__=="__main__":
    main()
