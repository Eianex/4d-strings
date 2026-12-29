# ruff: noqa: E501, E741
r"""One string written in multiplets: names, representations, all terms with three and four fields as sparse tensors, D-term generators  (task flavor-forces)

Every state = (species, multiplet, component, copy).  Multiplets are the orbits of the hidden roots.  Terms: neutral W, extra-pair masses, and the Yukawa terms Q u H_u, Q d L, L L e, plus the couplings that move protons.
Coefficients inside a multiplet term come from the hidden gauge invariance (relations15_masses, relations15_vacuum), size 1 or 1/2; the sign of every invariant is free (`sign`) unless given.
"""
import functools
import itertools
import json
from collections import Counter

import numpy as np
from asym_planes2_strings import NAME, tensor
from relations15_flat import Gauge
from relations15_masses import Fields, size
from relations15_strings import Neutral, key

SHORT = {"L or H_d": "L", "H_u": "H", "(1,1) 3.0": "S+", "(1,1) -3.0": "S-", "(1,2) 0.0": "D", "(1,2) -0.0": "D", "~u": "ut", "~d": "dt", "~e": "et"}
PATTERNS = [("N", "N", "N"), ("u", "~u"), ("d", "~d"), ("e", "~e"), ("L or H_d", "H_u"), ("Q", "u", "H_u"), ("Q", "d", "L or H_d"), ("L or H_d", "L or H_d", "e"), ("u", "d", "d"), ("Q", "Q", "~d"), ("u", "e", "~d"), ("(1,1) 3.0", "(1,1) -3.0"), ("(1,2) 0.0", "(1,2) 0.0"), ("(1,1) 3.0", "(1,2) 0.0", "L or H_d"), ("(1,1) -3.0", "(1,2) 0.0", "H_u")]


class Model:
    def __init__(self, case, x, w, all_on=False):
        self.N = N = Neutral(case, x, w, all_on)
        if "(1,2) -0.0" in N.s.st:                                     # one kind with two spellings
            N.s.st.setdefault("(1,2) 0.0", []).extend(N.s.st.pop("(1,2) -0.0"))
        self.g = g = Gauge(N)
        F = self.F = Fields(N, g)
        self.st = {a: (N.X if a == "N" else t) for a, t in N.s.st.items()}
        self.state = {a: [(v[2], v[1], v[3]) for v in t] for a, t in self.st.items()}  # sector, charge without the Standard Model part, full charge
        self.act = {a: F.act("N" + str(len(N.X)) if a == "N" else a, t) for a, t in self.st.items()}
        self.mult, self.of = {}, {}
        for a, t in self.st.items():
            left, k = set(range(len(t))), Counter()
            while left:
                orb, fr = [], [min(left)]
                left -= {fr[0]}
                while fr:
                    j = fr.pop()
                    orb.append(j)
                    for E in self.act[a]:
                        if j in E and E[j][0] in left:
                            left -= {E[j][0]}
                            fr.append(E[j][0])
                s = t[orb[0]][2]
                n = f"{SHORT.get(a, a)}{'P012'[s + 1]}{'abcdefghijkl'[k[s]]}"
                k[s] += 1
                self.mult[n] = (a, sorted(orb))
                for j in orb:
                    self.of[a, j] = n
        self.off = {}                                                  # first index of every multiplet in the vector of its species
        self.terms = {}

    def reps(self):
        """Dynkin labels of every multiplet under the hidden simple factors."""
        from asym_planes_lattice import algebra
        out = {}
        al = algebra(np.vstack([self.F.roots])) if len(self.F.roots) else []
        for n, (a, orb) in self.mult.items():
            w = np.array([self.state[a][j][2] for j in orb])
            lab = []
            for name, S in al:
                D = np.round(w @ S.T).astype(int)
                hi = [d.tolist() for d in D if (d >= 0).all()]
                lab.append((name, "".join(map(str, hi[0])) if hi else "?"))
            out[n] = (len(orb), " ".join(f"{k}#{z}:{v}" for z, (k, v) in enumerate(lab) if set(v) - {"0"}))
        return [k for k, _ in al], out

    def monomials(self, pattern, top):
        """All charge-neutral products of the pattern with neutral fields, 3 or 4 fields in all: list of ((species, state), ...)."""
        S = self.state
        look = {}
        for i, (_, q, _) in enumerate(S["N"]):
            look.setdefault(key(q), []).append(i)
        out = set()
        core = [a for a in pattern if a != "N"]
        for ch in itertools.product(*[range(len(S[a])) for a in core]):
            r = sum((S[a][i][1] for a, i in zip(core, ch, strict=True)), np.zeros(len(S["N"][0][1])))
            for n in range(5 - len(core)):
                if len(core) + n not in (3, 4):
                    continue
                if n == 0:
                    c = [()] if np.abs(r).max() < 1e-5 else []
                elif n == 1:
                    c = [(k,) for k in look.get(key(-r), [])]
                else:
                    c = []
                    for h in itertools.combinations_with_replacement(range(len(S["N"])), n - 1):
                        c += [(*h, m) for m in look.get(key(-r - sum(S["N"][z][1] for z in h)), []) if m >= h[-1]]
                for t in c:
                    f = [*zip(core, ch, strict=True), *[("N", k) for k in t]]
                    if tensor([S[a][i][0] for a, i in f]) is None:
                        continue
                    out.add(tuple(sorted(f)) if top else tuple(f))
        return sorted(out)

    def expected(self, m):
        """|coefficient| of a four-field term from the full charges; the colour and weak parts of the state with the first plane close the sum."""
        if len(m) == 3:
            return 1.
        f = [self.state[a][i] for a, i in m]
        u = next(k for k, v in enumerate(f) if v[0] == -1)
        p = [v[2] for v in f]
        k = next(z for z in range(4) if z != u)
        for z in range(4):                                             # a neutral point is safe as it is: move the closing weight to a charged one
            if z != u and m[z][0] != "N":
                k = z
        charged = [z for z in range(4) if m[z][0] != "N"]
        if len(charged) == 1:
            raise AssertionError(m)
        p[k] = -sum(p[z] for z in range(4) if z != k)
        return size([p[u], *[p[z] for z in range(4) if z != u]])

    @functools.cached_property
    def all(self):
        """{pattern: {name of the invariant (multiplets): [(monomial, coefficient)]}}."""
        return {pt: self.invariants(self.monomials(pt, True)) for pt in PATTERNS if all(a in self.st for a in pt)}

    def invariants(self, mon):
        groups = {}
        for m in mon:
            groups.setdefault(tuple(sorted(self.of[f] for f in m)), []).append(m)
        out = {}
        for name, K in groups.items():
            ix = {m: k for k, m in enumerate(K)}
            anti = len(K[0]) == 3
            eqs = {}
            for m, k in ix.items():
                for r in range(len(self.F.roots)):
                    for a in {f[0] for f in m}:
                        for src, (dst, e) in self.act[a][r].items():
                            c = sum(f == (a, dst) for f in m)
                            if not c:
                                continue
                            q = list(m)
                            q[q.index((a, dst))] = (a, src)
                            sg, q = order(q, anti)
                            if sg:
                                eqs.setdefault((r, q), []).append((k, sg * e * c))
            M = np.zeros((max(1, len(eqs)), len(K)))
            for z, v in enumerate(eqs.values()):
                for k, e in v:
                    M[z, k] += e
            sv, vt = np.linalg.svd(M)[1:]
            null = vt[(sv > 1e-9).sum():]
            assert len(null) == 1, (name, len(null), len(K))
            w = np.array([self.expected(m) for m in K])
            z = null[0] / np.abs(null[0]).max() * w.max()
            z = z * np.sign(z[np.flatnonzero(np.abs(z) > 1e-9)[0]])
            assert np.abs(np.abs(z) - w).max() < 1e-6, (name, np.abs(z), w)
            out[" ".join(name)] = [(m, float(c)) for m, c in zip(K, z, strict=True)]
        return out

    def index(self):
        """Position of every state in the vector of its species: 3 * state + copy."""
        return {a: 3 * len(t) for a, t in self.st.items()}


def order(q, anti):
    if not anti:
        return 1, tuple(sorted(q))
    if len(set(q)) < 3 and not any(f[0] in ("Q", "L or H_d", "H_u") for f in q):
        return 0, None
    s = 1
    for i, j in itertools.combinations(range(3), 2):
        if q[i] > q[j]:
            s = -s
    return s, tuple(sorted(q))


def load(scan, case, kind, kY, confining, which=0):
    from relations15_strings import chosen
    rows = [r for r in chosen("/tmp/asym-planes-2/forces.json") if (r["case"], r["kind"], r["kY"], r["confining"]) == (case, kind, kY, confining)]
    r = rows[which]
    return Model(case, json.loads(open(scan).read())[case][kind]["x"], r["w"]), r


if __name__ == "__main__":
    import sys
    m, r = load(sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4]), sys.argv[5])
    al, rep = m.reps()
    print("hidden simple factors that act:", al, "neutral", len(m.st["N"]), "anomalous U(1)", np.linalg.norm(m.N.A) > 1e-6)
    X = m.g.xi
    del X
    for n, (d, l) in rep.items():
        print(f"  {n:5s} {d:3d} {l}")
    for pt, inv in m.all.items():
        print(" ".join(pt), ":", len(inv))
        for n, K in inv.items():
            print("    ", n, "terms", len(K), "sizes", sorted({abs(round(c, 3)) for _, c in K}))
    assert NAME
