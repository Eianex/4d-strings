# ruff: noqa: E501
"""Every family-independent gauge symmetry Z2, Z3 (and the product Z6) of the A2^3 models with the Standard Model as a factor.

X is a homomorphism of the charge lattice to Z_p, 0 on the colour and weak roots, W neutral. Kept if, after all mass terms:
three Q of one class (put to 0 with hypercharge), three u of -h, three d of h, three L of l, three e of h - l, and an H of class h.
Then the X-neutral singlets must contain a D = 0 point with the Fayet-Iliopoulos term that breaks all but the Standard Model
(one component per hidden multiplet, random choices: "flat" is a proof, "not found" is not). Complete in the characters.
Run: PYTHONPATH=<rank_fields>:agents/opus-5.5-high/scripts python FILE CHECK.jsonl OUT.jsonl [row ...]
"""

import itertools
import json
import sys
import time
from collections import Counter

import a2cubed_51_neutrinos_models as mo
import numpy as np
from a2cubed_51_check_rules import NAMES
from a2cubed_51_check_symmetry import short
from scipy.optimize import linprog

KNOWN = {(2, 1, 0): "matter parity", (3, 0, 1): "lepton triality", (3, 1, 2): "baryon triality", (3, 1, 1): "B+L-2Y", (3, 1, 0): "R3",
         (3, 0, 2): "lepton triality", (3, 2, 1): "baryon triality", (3, 2, 2): "B+L-2Y", (3, 2, 0): "R3"}


def nullspace(c, p):
    """Basis (rows) of {x: c x = 0 mod p}."""
    c, n = np.array(c, dtype=int) % p, len(c[0])
    piv, r = [], 0
    for j in range(n):
        k = next((i for i in range(r, len(c)) if c[i, j]), None)
        if k is None:
            continue
        c[[r, k]] = c[[k, r]]
        c[r] = c[r] * pow(int(c[r, j]), -1, p) % p
        for i in range(len(c)):
            if i != r:
                c[i] = (c[i] - c[i, j] * c[r]) % p
        piv.append(j)
        r += 1
    out = []
    for j in (j for j in range(n) if j not in piv):
        x = np.zeros(n, int)
        x[j] = 1
        for i, q in enumerate(piv):
            x[q] = -c[i, j] % p
        out.append(x)
    return np.array(out)


class Case:
    def __init__(self, row, order, torsion):
        m = self.m = mo.Model(row, order, torsion)
        self.row, self.at = row, {}
        for i, k in enumerate(m.id):
            self.at.setdefault(k, []).append(i)
        self.top = {k: next(i for i in v if min(m.sm[i][:3]) >= 0 and sum(m.sm[i][:3]) == max(sum(m.sm[j][:3]) for j in v if min(m.sm[j][:3]) >= 0))
                    for k, v in self.at.items()}
        # Q is the orientation with positive net number: counting Q >= 3 fails with three or more extra pairs of Q
        q3 = sum((tuple(m.sm[i]) == (0, 1, 1, 1)) - (tuple(m.sm[i]) == (1, 0, 1, -1)) for i in self.top.values())
        sm = m.sm if q3 > 0 else np.c_[m.sm[:, 1], m.sm[:, 0], m.sm[:, 2], -m.sm[:, 3]]
        self.y = sm[:, 3]
        self.name = {k: NAMES.get(tuple(int(x) for x in sm[i]), "?") for k, i in self.top.items()}
        self.by = {}
        for k, r in self.name.items():
            self.by.setdefault(r, []).append(self.top[k])
        self.q = m.lab[:, :22]
        rows = [*self.q.tolist(), *(r.tolist() for r in m.f.roots)]
        b = short(np.array(rows, dtype=object))
        piv = [next(j for j, x in enumerate(r) if x) for r in b]

        def coord(x):
            x, o = list(x), []
            for r, p in zip(b, piv, strict=True):
                k = x[p] // r[p]
                o.append(k)
                x = [s - k * t for s, t in zip(x, r, strict=True)]
            assert not any(x)
            return o
        self.co = np.array([coord(x) for x in self.q.tolist()], dtype=np.int64)
        self.rk = len(b)
        self.smr = [coord([int(v) for v in r]) for r in m.f.sm]
        a = self.q.astype(float) / 432 @ np.linalg.cholesky(m.f.lat.gram)
        t = a.sum(0)                                                   # all states: the octet has two of zero weight, and the list keeps one
        for i, z in enumerate(m.sm):
            if not any(z[:2]) and tuple(m.sm[self.top[m.id[i]]][:2]) == (1, 1):
                t = t + a[i]
        self.states = len(a) + sum(1 for i, z in enumerate(m.sm) if not any(z[:2]) and tuple(m.sm[self.top[m.id[i]]][:2]) == (1, 1))
        exact = np.array(m.f.t, float) / 432 @ np.linalg.cholesky(m.f.lat.gram)
        self.trace_error = float(min(np.abs(t - exact).max(), np.abs(t + exact).max()))
        u, s, _ = np.linalg.svd(a.T, full_matrices=False)
        u = u[:, s > 1e-8 * s[0]]
        self.a, self.t = a @ u, t @ u
        self.rootsf = m.f.roots.astype(float) / 432 @ np.linalg.cholesky(m.f.lat.gram) @ u
        self.neutral = [(k, i) for k, i in self.top.items() if self.name[k] == "1"]

    def characters(self, p):
        """Blocks of (chi, X of all components mod p) with X(first Q) = 0."""
        c = [r for r in self.smr]
        first = self.by["Q"][0]
        ns = nullspace([*c, self.co[first].tolist()], p)
        if len(self.by["Q"]) == 3 and not any(k in self.by for k in ("Qb",)):
            ns = nullspace([*c, *(self.co[i].tolist() for i in self.by["Q"])], p)
        n = len(ns)
        for lo in range(0, p**n, 1 << 15):
            d = np.array(np.unravel_index(np.arange(lo, min(p**n, lo + (1 << 15))), (p,) * n)).T
            yield d @ ns % p

    def light(self, chi, p):
        """Rows of chi that pass; list of (chi, h, l)."""
        def cnt(r):
            x = chi @ self.co[self.by[r]].T % p if r in self.by else np.zeros((len(chi), 0), int)
            return np.stack([(x == v).sum(1) for v in range(p)], 1)

        def diff(a, b):
            return cnt(a) - cnt(b)[:, (-np.arange(p)) % p]
        dq, du, dd, de, dl = diff("Q", "Qb"), diff("u", "ub"), diff("d", "db"), diff("e", "eb"), diff("L", "H")
        hh = cnt("H")
        ex = np.zeros(len(chi), int)                                  # exotic pairs that stay massless
        for r in ("W3", "octet"):
            z = cnt(r)
            ex += np.abs(z - z[:, (-np.arange(p)) % p]).sum(1)
        ex += np.abs(diff("six", "sixb")).sum(1)
        out = []
        ok = (dq.max(1) == 3) & (np.abs(dq).sum(1) == 3) & (ex == 0)
        for z in (du, dd, de, dl):
            ok &= (z.max(1) == 3) & (np.abs(z).sum(1) == 3)
        for i in np.flatnonzero(ok):
            k = int(dq[i].argmax())
            u, d, e, el = (int(z[i].argmax()) for z in (du, dd, de, dl))
            # shift by hypercharge (6Y mod p) so that Q = 0
            u, d, e, el = (u + 4 * k) % p, (d - 2 * k) % p, (e - 6 * k) % p, (el + 3 * k) % p
            h = -u % p
            if d != h or e != (h - el) % p or not hh[i][(h + 3 * k) % p]:
                continue
            out.append((chi[i], h, el))
        return out

    def joint(self, v, p=6):
        """Massless extra pairs left by the mass terms that the whole Z6 allows (0: exactly three families), -1 if a
        Yukawa matrix or mu of the three families is forbidden."""
        z = {r: Counter(int(v[i]) for i in self.by.get(r, [])) for r in NAMES.values()}
        extra = sum(abs(z[r][k] - z[r][-k % p]) for r in ("W3", "octet") for k in range(p))
        extra += sum(abs(z["six"][k] - z["sixb"][-k % p]) for k in range(p))
        net = {}
        for a, b in (("Q", "Qb"), ("u", "ub"), ("d", "db"), ("e", "eb"), ("L", "H")):
            n = {k: z[a][k] - z[b][-k % p] for k in range(p)}
            extra += sum(map(abs, n.values())) - 3
            net[a] = max(n, key=n.get)
        if extra:
            return extra // 2
        hu = -(net["Q"] + net["u"]) % p
        ok = z["H"][hu] > 0 and (net["Q"] + net["d"] - hu) % p == 0 and (net["L"] + net["e"] - hu) % p == 0
        return 0 if ok else -1

    def flat(self, even, tries=20, rng=None):
        rng = rng or np.random.default_rng(0)
        by = {}
        for k, i in even:
            by.setdefault(k[0], []).append(i)
        need = self.a.shape[1] - 4
        for _ in range(tries if any(len(v) > 1 for v in by.values()) else 1):
            s = [int(rng.choice(v)) for v in by.values()]
            a, n = self.a[s].T, len(s)
            r = linprog(np.r_[-np.ones(n), np.zeros(n + 1)], A_eq=np.c_[a, a, self.t], b_eq=np.zeros(len(a)),
                        bounds=[(0, 1)] * n + [(0, None)] * n + [(1, None)], method="highs")
            if r.status:
                continue
            on = [i for i, x in zip(s, r.x[:n], strict=True) if x > 1e-6]
            if np.linalg.matrix_rank(self.a[on], 1e-8) == need and int((np.abs(self.rootsf @ self.a[on].T).max(1) < 1e-6).sum()) == 8:
                return len(on)
        return 0

    def study(self):
        res, good = {}, {}
        for p in (2, 3):
            seen, good[p] = {}, []
            for chi in self.characters(p):
                for x, h, el in self.light(chi, p):
                    if not h and not el:
                        continue
                    if p == 3 and tuple(x) > tuple(-x % 3):
                        continue
                    v = self.co @ x % p
                    even = [(k, i) for k, i in self.neutral if not v[i]]
                    ty = KNOWN[p, h, el]
                    n = self.flat(even) if len(even) >= self.rk - 4 and np.linalg.matrix_rank(self.a[[i for _, i in even]], 1e-8) == self.rk - 4 else 0
                    c = seen.setdefault(ty, Counter())
                    c["characters"] += 1
                    c["flat"] += bool(n)
                    if p == 3:
                        z = Counter(int(v[i]) for _, i in self.neutral)
                        mod = (int((v == 1).sum()) - int((v == 2).sum())) % 9
                        assert mod == 0, ("mod 9", self.row, mod)
                        # units: charge of l for the types with l != 0
                        s = (z[el] - z[-el % 3]) if el else (z[h] - z[-h % 3])
                        if n:
                            c[f"flat, net singlets with the charge of L {s}"] += 1
                    if n:
                        good[p].append((ty, x))
            res[f"Z{p}"] = {k: dict(v) for k, v in seen.items()}
        hexa = Counter()
        for (a, x), (b, y) in itertools.product(good[2], good[3]):
            v2, v3 = self.co @ x % 2, self.co @ y % 3
            even = [(k, i) for k, i in self.neutral if not v2[i] and not v3[i]]
            hexa[f"{b} x {a}", "pairs"] += 1
            if len(even) >= self.rk - 4 and np.linalg.matrix_rank(self.a[[i for _, i in even]], 1e-8) == self.rk - 4:
                hexa[f"{b} x {a}", "rank enough"] += 1
                left = self.joint((3 * v2 + 2 * v3) % 6)               # generator of Z6: parity and Z3 together
                if left and "baryon" not in b:
                    continue
                n = self.flat(even, 60 if not left else 10)
                hexa[f"{b} x {a}", f"flat, massless extra pairs {left}" if n else f"not found flat, extra {left}"] += 1
        res["Z6"] = {" / ".join(k): v for k, v in hexa.items()}
        return res


def main(check, out, *rows):
    rows = set(map(int, rows))
    with open(out, "a" if rows else "w", encoding="utf8") as fo:
        for line in open(check, encoding="utf8"):
            r = json.loads(line)
            k = next(x for x in r["models"] if x["difference with the author's index, all charges"] == 0)
            if not k["Standard Model a factor of the group"] or (rows and r["row"] not in rows):
                continue
            t0 = time.time()
            c = Case(r["row"], k["order"], k["torsion"])
            z = {"row": r["row"], **c.study()}
            print(json.dumps(z), f"{time.time() - t0:.0f} s", flush=True)
            fo.write(json.dumps(z) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
