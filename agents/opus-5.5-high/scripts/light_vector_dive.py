# ruff: noqa: E501, E741
"""Random dives for a set of step 1 where every extra pair has an allowed mass term (task light-vector).

One pair after another gets a monomial of at most `kmax` vevs, chosen at random among those that keep three linear programs feasible:
a covector y1 (H_u of the top, all L, both small vevs), a covector y2 (chi' with all l^c), and D = 0 with the Fayet-Iliopoulos term.
Then the set is filled with the singlets that both covectors allow. A failure means "not found". Peak about 130 MB.
Run: python FILE MODEL WIDE.json SECONDS OUT.json [kmax] [H id] [chi id] [N id] [number of d pairs that may miss:ids of their anti-d] [repair SECONDS_EACH [yukawa | quarks | no [bias as d=-0.5,L=1]]]
"""

import json
import sys
import time

import a2cubed_check_models as cm
import light_vector_lib as lv
import numpy as np
from light_vector_orders import Orders
from scipy.optimize import linprog


class Dive:
    def __init__(self, M, kmax=4):
        self.M, self.V = M, M.vevs()
        self.q = {k: v / M.sc for k, v in M.q.items()}
        self.a = np.array([self.q[v] for v in self.V])
        self.mult = np.array([v[0] for v in self.V])
        self.t = M.t / M.sc
        O = self.O = Orders(M, self.V, kmax)
        self.kmax = kmax
        self.fail, self.skip, self.only = {}, 0, ()  # skip: d pairs that may stay without a term of at most kmax vevs
        self.mons = {}
        for nm, (a, b) in M.blocks().items():
            for i in a:
                for j in b:
                    if nm == "Phi" and i[0] > j[0]:
                        continue
                    sets = {}
                    for k in range(kmax + 1):
                        for m, _ in O.terms((i, j), k, (1,)):
                            s = frozenset(m)
                            if len({self.V[n][0] for n in s}) == len(s) and not any(u <= s for u in sets):
                                sets[s] = k
                    if sets:
                        self.mons[nm, i, j] = sets

    def triple(self, comps, kmax=None):
        """{set of vevs: k} of the terms (three charged components) v^k; the Standard Model indices are left to the reader."""
        f, O, sets = self.M.f, self.O, {}
        if len(self.M.st.v) != len(self.V):  # a check of a set left other vevs in the shared tables
            self.M.st.set_vevs(self.V)
        ids = [c[0] for c in comps]
        p = sum(f.mult[i]["perp"][c] for i, c in comps)
        if (p % 6).any():
            return sets
        for k in range((self.kmax if kmax is None else kmax) + 1):
            for m in O.monomials(ids, -(p // 6), k):
                s = frozenset(int(n) for n in m)
                if len({self.V[n][0] for n in s}) < len(s) or any(u <= s for u in sets):
                    continue
                if k <= 3:
                    full = (*ids, *(self.V[n][0] for n in m))
                    cc = (*(c for _, c in comps), *(self.V[n][1] for n in m))
                    o = sorted(range(len(full)), key=lambda j: full[j])
                    if not self.M.st.ten(tuple(full[j] for j in o), tuple(cc[j] for j in o)):
                        continue
                sets[s] = k
        return sets

    def cone(self, targets, hard, extra, soft=None):
        """y with y.v >= 0 on hard and extra, y.t >= 0.01 on targets, y.(-Tr q) >= 0; with `soft` the hinge loss on the rest is least."""
        n = self.M.n
        rest = [i for i in (soft if soft is not None else ()) if i not in hard]
        m = len(rest)
        A = [np.hstack([-np.vstack([self.a[sorted(hard)].reshape(-1, n), *(self.q[c][None] for c in extra), self.t[None] * -1]), np.zeros((len(hard) + len(extra) + 1, m))]),
             np.hstack([-np.array(targets), np.zeros((len(targets), m))])]
        b = [np.zeros(len(hard) + len(extra) + 1), np.full(len(targets), -0.01)]
        if m:
            A.append(np.hstack([-self.a[rest], -np.eye(m)]))
            b.append(np.zeros(m))
        r = linprog(np.r_[np.zeros(n), self.w[rest]] if m else np.zeros(n), A_ub=np.vstack(A), b_ub=np.concatenate(b), bounds=[(-1, 1)] * n + [(0, None)] * m, method="highs")
        return r.x[:n] if r.status == 0 else None

    def fi(self, on, hard=()):
        """|v|^2 >= 0 on `on`, positive on hard: max-min point or None."""
        on = sorted(on)
        n = len(on)
        A = np.c_[-np.eye(n), [1.0 if i in hard else 0.0 for i in on]]
        r = linprog(np.r_[np.zeros(n), -1], A_ub=A, b_ub=np.zeros(n), A_eq=np.c_[self.a[on].T, np.zeros(self.M.n)], b_eq=-self.t, bounds=[(0, None)] * n + [(0, 50)], method="highs")
        return None if r.status or (len(hard) and r.x[-1] < 1e-6) else dict(zip(on, r.x[:n], strict=True))

    def dive(self, h, chi, N, rng, light_u, tries=40):
        M, B = self.M, self.M.blocks()
        T1 = [self.q[h] + self.q[x] for x in M.of(lv.L)]
        T2 = [self.q[chi] + self.q[x] for x in M.of(lv.E, M.r(chi))]
        ex = [M.partner(chi)] + ([N] if N else [])
        self.w = rng.random(len(self.V)) + 0.1
        jobs = []
        for nm, (a, b) in B.items():
            short = b if len(b) <= len(a) else a
            jobs += [(nm, x) for x in short if x != chi and not (nm == "Phi" and x[0] == h[0])]
        w = self.fail.setdefault((h, chi, N), {})
        used, C, picks, skipped = set(), set(), [], []
        self.skipped = skipped
        jobs = [j for j in jobs if not (self.skip and j[0] == "d" and j[1][0] in self.only)]
        skipped += [("d", x) for x in self.only]
        jobs = [jobs[i] for i in np.argsort([-rng.gumbel() - np.log(1 + w.get(j, 0)) * 1.5 for j in jobs])]  # hard ones first
        for nm, x in jobs:
            if nm == "Phi" and (nm, x[0]) in used:
                continue
            cand = []
            for (m, i, j), sets in self.mons.items():
                if m != nm or x[0 : 1 if nm == "Phi" else 2] not in ((i[:1], j[:1]) if nm == "Phi" else (i, j)) or (nm == "Phi" and h[0] in (i[0], j[0])):
                    continue
                y = (j if x[0] == i[0] else i) if nm == "Phi" else (j if x == i else i)
                if (nm, y if nm != "Phi" else y[0]) in used or y in light_u or (N and nm == "l^c" and y[0] == N[0]):
                    continue
                cand += [(s, k, y) for s, k in sets.items()]
            if not cand:
                w[nm, x] = w.get((nm, x), 0) + 1
                skipped.append((nm, x))
                if len(skipped) > self.skip or nm != "d" or (self.only and x[0] not in self.only):
                    return None, picks
                continue
            sc = np.array([len(s - C) + 0.5 * k for s, k, _ in cand]) + rng.gumbel(size=len(cand)) * rng.choice([0.5, 1.0, 2.0])
            for n in np.argsort(sc)[:tries]:
                s, k, y = cand[n]
                C2 = C | s
                if len({self.V[i][0] for i in C2}) < len(C2):
                    continue
                if s <= C or (self.cone(T1, C2, ex) is not None and self.cone(T2, C2, []) is not None):
                    C = C2
                    used |= {(nm, x), (nm, y)} if nm != "Phi" else {(nm, x[0]), (nm, y[0])}
                    picks.append((nm, x, y, k))
                    break
            else:
                w[nm, x] = w.get((nm, x), 0) + 1
                skipped.append((nm, x))
                if len(skipped) > self.skip or nm != "d" or (self.only and x[0] not in self.only):
                    return None, picks
        # fill
        ok = [i for i in range(len(self.V)) if i in C or self.mult[i] not in {self.mult[j] for j in C}]
        y1 = self.cone(T1, C, ex, ok)
        good = [i for i in ok if y1 is not None and self.a[i] @ y1 > -1e-9]
        y2 = self.cone(T2, C, [], good)
        if y1 is None or y2 is None:
            return None, picks
        S, seen = set(C), {self.mult[j] for j in C}
        for i in rng.permutation(good):
            if self.a[i] @ y2 > -1e-9 and self.mult[i] not in seen:
                S.add(int(i))
                seen.add(self.mult[i])
        # terms of the top u^c, of N or of the skipped anti-d with a heavy field would mix them: take vevs outside C away
        for (nm, i, j), sets in self.mons.items():
            if i in light_u or (nm == "d" and j[0] in self.only) or (N and nm == "l^c" and i[0] == N[0]):
                for s in sets:
                    if s <= S and s - C and sets[s] <= 3:
                        S.discard(sorted(s - C)[0])
        x = self.fi(S, C)
        while x is not None:
            Z = {i for i in S if x[i] > 1e-7}
            if len(Z) == len(S):
                break
            # is each zero one really forced to zero? keep those that a joint point allows
            x2 = self.fi(S, S)
            if x2:
                break
            S, x = Z, self.fi(Z, C)
        if x is None:
            return None, picks + ["FI"]
        S = [self.V[i] for i in sorted(S)]
        return (S if M.left(S) == M.goal else None), picks + [M.left(S)]


class Repair:
    """Local search: take a few picks out, put the missing pairs back with other monomials, keep the result if no worse."""

    def __init__(self, D, h, chi, N, rng, light_u, late=(), yukawa=False, short=0):
        M = D.M
        self.D, self.M, self.h, self.chi, self.N, self.rng, self.lu = D, M, h, chi, N, rng, light_u
        self.T1 = [D.q[h] + D.q[x] for x in M.of(lv.L)]
        self.T2 = [D.q[chi] + D.q[x] for x in M.of(lv.E, M.r(chi))]
        self.ex = [M.partner(chi)] + ([N] if N else [])
        D.w = np.ones(len(D.V))
        self.jobs, self.short = [], short  # short: d pairs that may stay without a mass
        for nm, (a, b) in M.blocks().items():
            if nm == "Phi":
                self.jobs += [(nm, i) for i in dict.fromkeys(x[0] for x in b) if i != h[0]]
            else:
                self.jobs += [(nm, x) for x in (b if len(b) <= len(a) else a) if x not in (chi, h) and x not in late]
        self.mem = {}
        # terms that would mix the top u^c or N with heavy fields: not allowed inside the set
        self.no = [m for (nm, i, j), sets in D.mons.items() for m, k in sets.items()
                   if (i in light_u and k <= 3) or (N and nm == "l^c" and i[0] == N[0] and k <= 3)]
        self.cands = {j: [(s, k, y, ((j[0], j[1]), (j[0], y))) for s, k, y in self.candidates(*j)] for j in self.jobs}
        if yukawa:  # rank 3 with the light bidoublet: Q x light q^c, L x light l^c, all rows and columns different
            hd = M.partner(h) if M.r(h) else None  # without it only the up matrix is asked for
            tops = {st_q for st_q in M.of(lv.Q) for u in light_u if frozenset() in D.triple((st_q, u, h), 0)}
            for q in M.of(lv.Q):
                if q not in tops:
                    self.jobs.append(("Yq", q))
                    self.cands["Yq", q] = [(s, k, u, (("Yq", q), ("q^c" if M.r(u) else "u", u))) for u in M.of(lv.U) if u not in light_u for s, k in D.triple((q, u, h)).items()]
            lep = [(s, k, (x, e), (("L", x), ("l^c", e))) for x in M.of(lv.L, 0) for e in M.of(lv.E, 1) if hd and (not N or e[0] != N[0]) for s, k in D.triple((x, e, hd)).items()]
            if yukawa.startswith("H_d="):  # H_d an SU(2)_R singlet: down and lepton matrices of rank 3 with it
                hd = (int(yukawa[4:]), 0)
                rows = {"Yd": [(s, k, (q, d), (("Q", q), ("d", d))) for q in M.of(lv.Q) for d in M.of(lv.D, 0) for s, k in D.triple((q, d, hd)).items()],
                        "Ye": [(s, k, (x, e), (("L", x), ("l^c" if M.r(e) else "e", e))) for x in M.of(lv.L) if x != hd for e in M.of(lv.E) if not N or e[0] != N[0] for s, k in D.triple((x, e, hd)).items()]}
                for nm, c in rows.items():
                    for n in range(3):
                        self.jobs.append((nm, n))
                        self.cands[nm, n] = [(s, k, y, ((nm, n), ("L", hd, nm, n), *z)) for s, k, y, z in c]
                for j, c in self.cands.items():  # hd itself gets no mass from the vevs
                    if j[0] == "L":
                        self.cands[j] = [z for z in c if z[2] != hd]
                hd = None
            for n in range(0 if yukawa == "quarks" or not hd else 3):
                self.jobs.append(("Yl", n))
                self.cands["Yl", n] = [(s, k, y, (("Yl", n), *z)) for s, k, y, z in lep]

    bias = {}  # weight of the order of each kind of pair in the score

    def candidates(self, nm, x):
        out = []
        for (m, i, j), sets in self.D.mons.items():
            if m != nm:
                continue
            if nm == "Phi":
                if x not in (i[0], j[0]) or self.h[0] in (i[0], j[0]):
                    continue
                y = j[0] if x == i[0] else i[0]
            else:
                if x not in (i, j) or self.h in (i, j) or i in self.lu or (self.N and nm == "l^c" and i[0] == self.N[0]):
                    continue
                y = j if x == i else i
            out += [(s, k, y) for s, k in sets.items()]
        return out

    def ok(self, C):
        """Both covectors for the vevs C, and one component of each multiplet (memoised)."""
        C = frozenset(C)
        if C not in self.mem:
            D = self.D
            self.mem[C] = len({D.V[i][0] for i in C}) == len(C) and not any(m <= C for m in self.no) and D.cone(self.T1, C, self.ex) is not None and D.cone(self.T2, C, []) is not None
            if len(self.mem) > 30000:
                self.mem.clear()
                return self.ok(C)
        return self.mem[C]

    def fill(self, picks, tries=25):
        C = set().union(*(p[4] for p in picks))
        used = {z for p in picks for z in p[5]}
        miss = [j for j in self.jobs if j not in used]
        for nm, x in [miss[i] for i in self.rng.permutation(len(miss))]:
            if (nm, x) in used:
                continue
            c = [z for z in self.cands[nm, x] if not used.intersection(z[3])]
            if not c:
                continue
            sc = np.array([len(z[0] - C) + 0.7 * z[1] for z in c]) + self.rng.gumbel(size=len(c)) * self.rng.choice([0.3, 1.0, 2.0])
            for n in np.argsort(sc)[:tries]:
                s, k, y, keys = c[n]
                if s <= C or self.ok(C | s):
                    C |= s
                    used |= set(keys)
                    picks.append((nm, x, y, k, s, keys))
                    break
        return picks

    def score(self, picks):
        n = sum(1 + (p[0] == "Phi" and p[1] != p[2]) for p in picks)
        return len(self.jobs) - n + 0.02 * sum((p[3] - 1) * {"q^c": 2, "l^c": 2, "u": 2, "e": 2, "L": -0.5, "Phi": -0.5, "Yq": 0.2, "Yl": 0.2, "Yd": 0.2, "Ye": 0.2, **self.bias}.get(p[0], 1) for p in picks)

    def run(self, seconds, temp=0.25):
        t0, rng = time.time(), self.rng
        cur = self.fill([])
        best = cur
        while time.time() - t0 < seconds:
            n = min(len(cur), int(rng.integers(1, 6)))
            out = set(rng.choice(len(cur), n, replace=False).tolist()) if n else set()
            new = self.fill([p for i, p in enumerate(cur) if i not in out])
            if self.score(new) <= self.score(cur) + temp * rng.exponential() * (rng.random() < 0.3):
                cur = new
            if self.score(cur) < self.score(best):
                best = cur
                got = {(p[0], p[1]) for p in best} | {(p[0], p[2]) for p in best if p[0] == "Phi"}
                miss = [j for j in self.jobs if j not in got]
                if len(miss) <= self.short and all(j[0] == "d" for j in miss):
                    S = self.close(best)
                    if S:
                        yield self.score(best), best, S
        yield self.score(best), best, None

    def close(self, picks, tries=20):
        """Fill the set with other singlets until D = 0 has a point; None if no filling works."""
        D, M, rng = self.D, self.M, self.rng
        C = set().union(*(p[4] for p in picks))
        busy = {D.mult[j] for j in C}
        ok = [i for i in range(len(D.V)) if i in C or D.mult[i] not in busy]
        for _ in range(tries):
            D.w = rng.random(len(D.V)) ** 3 + 0.01
            y1 = D.cone(self.T1, C, self.ex, ok)
            good = [i for i in ok if D.a[i] @ y1 > -1e-9]
            y2 = D.cone(self.T2, C, [], good)
            S, seen = set(C), set(busy)
            for i in rng.permutation(good):
                if D.a[i] @ y2 > -1e-9 and D.mult[i] not in seen:
                    S.add(int(i))
                    seen.add(D.mult[i])
            for m in self.no:
                if m <= S:
                    S.discard(sorted(m - C)[0])
            x = D.fi(S, C)
            if x is None:
                continue
            S = {i for i in S if x[i] > 1e-7}
            T = [D.V[i] for i in sorted(S)]
            if M.left(T) == M.goal and M.flat(T):
                return T
        return None


def main(name, wide, seconds, out, kmax="4", hid="", cid="", nid="", skip="0", mode="dive", each="60", yukawa="", bias="", only=""):
    Repair.bias = {k: float(v) for k, v in (z.split("=") for z in bias.split(",") if z)}
    M = lv.LR(lv.load(name, wide))
    if only:  # FILE:n, the vevs neutral under character n of light_vector_parity.py
        fn, n = only.rsplit(":", 1)
        with open(fn, encoding="utf8") as fo:
            row = json.load(fo)[int(n)]
        keep = {tuple(c) for c in row["neutral"]}
        M.vevs = lambda full=M.vevs: [c for c in full() if c in keep]
        print("character", {k: v for k, v in row.items() if k not in ("neutral", "g")}, "vevs", len(keep), flush=True)
    D = Dive(M, int(kmax))
    D.skip, *D.only = map(int, skip.split(":"))
    st = M.st
    print("terms", sum(map(len, D.mons.values())), "entries", len(D.mons), round(cm.memory()), "MB", flush=True)
    tops = [st.H[h] for h in st.top if not hid or st.H[h][0] == int(hid)]
    chis = [c for c in M.of(lv.EB, 1) if not cid or c[0] == int(cid)]
    Ns = [None] if nid == "0" else [M.partner(e) for e in M.of(lv.E, 1) if not nid or e[0] == int(nid)]
    rng, t0, res, stat = np.random.default_rng(1), time.time(), [], {}
    combos = []
    D.w = np.ones(len(D.V))
    for h in tops:
        for c in chis:
            for N in Ns:
                ok = D.cone([D.q[h] + D.q[x] for x in M.of(lv.L)], set(), [M.partner(c)] + ([N] if N else [])) is not None
                ok = ok and D.cone([D.q[c] + D.q[x] for x in M.of(lv.E, M.r(c))], set(), []) is not None
                if ok:
                    combos.append((h, c, N))
                else:
                    print("no covector even without vevs:", h, c, N)
    if mode == "repair":
        for n in range(10**6):
            if time.time() - t0 > float(seconds):
                break
            h, c, N = combos[n % len(combos)]
            us = {st.u[b] for b in np.flatnonzero(abs(st.Y[st.H.index(h)]).max(0) > 0)}
            late = [x for x in M.of(lv.DB, 0) if x[0] in D.only]
            for sc, picks, S in Repair(D, h, c, N, rng, us, late, "" if yukawa == "no" else yukawa, 0 if D.only else D.skip).run(float(each)):
                print(n, h, c, N, "score", round(sc, 2), [(p[0], p[3]) for p in picks], "set" if S else "", S and len(S), round(time.time() - t0), "s", round(cm.memory()), "MB", flush=True)
                if S:
                    res.append({"H": h, "chi": c, "N'": M.partner(c), "N": N, "S": S, "k": sc, "skipped": late})
                    with open(out, "w", encoding="utf8") as fo:
                        json.dump(res, fo)
        return
    while combos and time.time() - t0 < float(seconds):
        h, c, N = combos[rng.integers(len(combos))]
        us = {st.u[b] for b in np.flatnonzero(abs(st.Y[st.H.index(h)]).max(0) > 0)}
        S, picks = D.dive(h, c, N, rng, us)
        done = sum(isinstance(p, tuple) and len(p) == 4 for p in picks)
        z = stat.setdefault(str((h, c, N)), {})
        z[done] = z.get(done, 0) + 1
        if len(picks) > done:
            z[str(picks[-1])] = z.get(str(picks[-1]), 0) + 1
        if S:
            res.append({"H": h, "chi": c, "N'": M.partner(c), "N": N, "S": S, "k": sum(p[3] for p in picks[:-1]), "skipped": D.skipped})
            with open(out, "w", encoding="utf8") as fo:
                json.dump(res, fo)
    for k, v in sorted(stat.items()):
        print(k, dict(sorted(v.items(), key=str)), "hardest", sorted(D.fail[combos[[str(c) for c in combos].index(k)]].items(), key=lambda t: -t[1])[:3])
    print(len(res), "sets,", round(cm.memory()), "MB")


if __name__ == "__main__":
    lv.guard()
    main(*sys.argv[1:])
