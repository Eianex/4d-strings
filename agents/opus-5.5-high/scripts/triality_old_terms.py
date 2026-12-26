# ruff: noqa: E501
"""All real terms of a class of baryon triality, as 64-bit masks of the invariant neutral components that must be on (triality-old).

Entries: every mass H_u L, Qb Q, ub u, db d, eb e, W W and every Yukawa Q u H_u, Q d L, L L e that the symmetry allows, with at most K vevs. Kept: the minimal
supports (a smaller support at the same or a lower order replaces the larger one). Several components of one multiplet may be on (protected_two_real.Terms drops them).
W: every term with 3 to DEG neutral fields: mask of its fields, mask of those with a power above 1, and the fields with repetitions.
Run: python FILE ROW|KEY CLASSES.json|chi:c1,c2,... CLASS K DEG OUT.npz [Q: only the masses of the Q pairs | W: only W]
"""

import itertools
import sys
import time

import a2cubed_51_cone as co
import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_proton_vacuum as pv
import a2cubed_rank_fields as rf
import numpy as np
import protected_two_all_on as ao
import triality_old_ceiling as tl
import triality_old_classes as tc

Q, U, D, L, E, HU = ps.Q, ps.U, ps.D, ps.L, ps.E, ps.HU
W3 = (0, 0, 2, 0)


class Terms:
    def __init__(self, m, k):
        self.m, g = m, m.g
        rf.FULL, rf.EVEN, rf.ODD = rf.sums()
        self.v = pv.Vacuum(m.f, g, [g.s.index(i) for i in m.vev], np.ones(len(m.vev)), min(k, 4))
        st, n = self.v.st, len(m.vev)
        for r in range(len(st.S), (k + 1) // 2 + 1):  # the tables of ao.deeper without its long Python list
            i = np.fromiter(itertools.chain.from_iterable(itertools.combinations_with_replacement(range(n), r)), np.int8 if r > 4 else np.int32).reshape(-1, r)
            with np.errstate(over="ignore"):
                st.S.append((sum(st.S[1][0][x] for x in i.T), i))
            st.O.append(np.argsort(st.S[r][0], kind="stable").astype(np.int32))
        ao.deeper(st, k)
        self.tried = 0

    def small(self, most=3000):
        t = self.v.st.ten
        if len(t.val) > most:
            t.val.clear()

    def __call__(self, ids, kmax):
        """[(order, mask)] minimal supports."""
        v, f, comp = self.v, self.m.f, self.m.g.comp
        c = [comp[i] for i in ids]
        base, hs, q = tuple(a for a, _ in c), tuple(h for _, h in c), None
        if len(ids) == 2:
            q = [f.mult[c[0][0]]["high"][c[0][1]], f.mult[c[1][0]]["low"][c[1][1]]]
            goal = -(q[0] + q[1])
        else:
            p = sum(f.mult[a]["perp"][h] for a, h in c)
            if (p % 6).any():
                return []
            goal = -(p // 6)
        ks, ms = [], np.zeros(0, np.uint64)
        for k in range(kmax + 1):
            t = v.st.monomials(base, goal, k, k)
            new = {}
            for z in t:
                s = 0
                for n in z:
                    s |= 1 << n
                new.setdefault(s, []).append(z)
            for s in sorted(new, key=lambda s: (s.bit_count(), s)):
                if len(ms) and ((ms & np.uint64(s)) == ms).any():
                    continue
                for z in new[s]:
                    self.tried += 1
                    if (z or q is not None or v.st.sm_n(base, hs)) and v.term(base, hs, z, q):
                        ks.append(k)
                        ms = np.append(ms, np.uint64(s))
                        break
            self.small()
        return list(zip(ks, ms.tolist(), strict=True))

    def w(self, deg):
        out = []
        for d in range(3, deg + 1):
            n = 0
            for z in self.v.st.monomials((), np.zeros(22, int), d, d):
                if self.v.term((), (), z, []):
                    a = b = 0
                    for i in z:
                        b |= a & 1 << i
                        a |= 1 << i
                    out.append((d, a, b, z))
                    n += 1
                if n % 500 == 0:
                    self.small()
            self.v.st.ten.val.clear()
            print("  W degree", d, "terms", n, round(cm.memory()), "MB", flush=True)
        return out


def entries(m, only=None):
    s = lambda t: co.sets(m, t)  # noqa: E731
    for t in (only,) if only else (L, Q, U, D, E, W3):
        for i in s(ps.bar(t)):
            for j in s(t):
                if m.ok(i, j) and (t != W3 or i <= j):
                    yield (i, j)
    if only:
        return
    for a, b, c in ((Q, U, HU), (Q, D, L)):
        for i in s(a):
            for j in s(b):
                for h in s(c):
                    if m.ok(i, j, h):
                        yield (i, j, h)
    for n, i in enumerate(s(L)):
        for j in s(L)[n + 1 :]:
            for e in s(E):
                if m.ok(i, j, e):
                    yield (i, j, e)


def main(row, path, c, k, deg, out, only=""):
    only, solo = (only, False) if only != "W" else ("", True)
    tc.watch()
    t0 = time.time()
    m = tc.model(row)
    m.symmetry([(np.array([int(v) for v in path[4:].split(",")] if path.startswith("chi:") else tl.representatives(path)[int(c)][0], dtype=object), 3)])
    assert len(m.vev) < 64
    k, deg = int(k), int(deg)
    t = Terms(m, max(k, (deg + 1) // 2))
    w = t.w(deg)
    at, ids, ks, ms = [], [], [], []
    for n, e in enumerate([] if solo else entries(m, Q if only == "Q" else None)):
        x = t(e, k)
        ids.append([*e, -1][:3])
        at += [n] * len(x)
        ks += [a for a, _ in x]
        ms += [a for _, a in x]
        if n % 100 == 0:
            print("  entry", n, "supports", len(ms), round(time.time() - t0), "s", round(cm.memory()), "MB", flush=True)
    np.savez_compressed(out, row=row, cls=int(c), k=k, deg=deg, vev=np.array(m.vev), ids=np.array(ids), at=np.array(at, np.int32), order=np.array(ks, np.int8), mask=np.array(ms, np.uint64),
                        wd=np.array([a for a, *_ in w], np.int8), w=np.array([a for _, a, *_ in w], np.uint64), w2=np.array([a for _, _, a, _ in w], np.uint64),
                        wm=np.array([[*a, *[-1] * (deg - len(a))] for *_, a in w], np.int8))
    print("content", row, "class", c, "invariant", len(m.vev), "entries", len(ids), "supports", len(ms), "terms of W", len(w), "| checked", t.tried, round(time.time() - t0), "s", round(cm.memory()), "MB", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
