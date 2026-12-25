# ruff: noqa: E501
"""B565D9970A05, class 18: second code, part 1 (task b565-second). Fields, parity, terms of W and of the mass and Yukawa tensors.

Written from the field list data/a2cubed_B565D9970A05_fields.json and the rules in words (G, S, H, P, N); it imports nothing of the first code.
  G  the 22 charges add up to zero;                S  sectors add up to 0 mod (6, 3);
  H  m_i = sum r_i / 6 - 1 is an integer >= 0;      P  minus the sum of the right momenta is a sum of m_i roots of plane i (even parts);
  N  if every sector is even under the involution, some choice of signs of the reversed parts closes, left part to zero and right part to the reversed part of those roots.
The hidden-spin shortcut ("I") of the first code is NOT used to select; it is only computed as a flag, and the true hidden invariance is computed from the root operators.
Enumeration: meet in the middle on a 56-bit linear hash of the charges, lower half <= upper half, degree-5 halves in 32 buckets; every hit is verified with exact integers.
Run: python FILE fields CERT.json.gz OUT_DIR | w CERT.json.gz OUT_DIR | tensors CERT.json.gz OUT_DIR
Memory: stops itself above 190 MB of private bytes.
"""

import ctypes
import gzip
import itertools
import json
import os
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np  # noqa: E402

DATA = Path(__file__).resolve().parents[1] / "data"
U = 432
FIELDS = "a2cubed_B565D9970A05_fields.json"                      # set by other scripts to work on another content
PARITIES = lambda: json.loads((DATA / "b565_classes.json").read_text())[18]["parities"]  # noqa: E731
MASK = (1 << 56) - 1
NB, SH = 32, 51
T0 = time.time()
REPS = {(0, 1, 1, 1): "Q", (1, 0, 1, -1): "Qb", (1, 0, 0, -4): "u", (0, 1, 0, 4): "ub", (1, 0, 0, 2): "d", (0, 1, 0, -2): "db", (0, 0, 1, -3): "L", (0, 0, 1, 3): "H",
        (0, 0, 0, 6): "e", (0, 0, 0, -6): "eb", (0, 0, 2, 0): "W3", (1, 1, 0, 0): "octet", (0, 0, 0, 0): "1"}


class Mem(ctypes.Structure):
    _fields_ = [("cb", ctypes.c_ulong), ("faults", ctypes.c_ulong), *((k, ctypes.c_size_t) for k in ("peak", "ws", "a", "b", "c", "d", "pagefile", "peakpage", "private"))]


def private_mb():
    if os.name != "nt":
        import resource

        return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
    m = Mem()
    m.cb = ctypes.sizeof(m)
    k = ctypes.windll.kernel32
    k.GetCurrentProcess.restype = ctypes.c_void_p
    ctypes.windll.psapi.GetProcessMemoryInfo(ctypes.c_void_p(k.GetCurrentProcess()), ctypes.byref(m), m.cb)
    return m.private / 2**20


PEAK = [0.0]


def guard():
    x = private_mb()
    PEAK[0] = max(PEAK[0], x)
    if x > 190:
        sys.exit(f"MEMORY STOP: {x:.0f} MB private")


def say(*a):
    guard()
    print(f"[{time.time() - T0:6.0f} s, {PEAK[0]:4.0f} MB]", *a, flush=True)


class Content:
    def __init__(self):
        d = self.d = json.loads((DATA / FIELDS).read_text())
        f = d["fields"]
        self.q, self.odd, self.pr, self.ro, self.r, self.n = (np.array([x[k] for x in f], dtype=np.int64) for k in ("charge", "odd", "pr", "ro", "r", "n"))
        self.id = [(x["m"], x["h"]) for x in f]
        self.g = np.array(d["gram"], dtype=np.int64)
        a, b, w = (np.array(x, dtype=np.int64) for x in d["sm roots a, b, w"])
        self.smroots = (a, b, w)
        y36 = np.round(36 * np.array(d["6Y functional (6 q gram y / 432)"])).astype(np.int64)
        lam = np.array([self.dynkin(x) for x in (a, b, w)]).T
        y6 = 6 * (self.q @ self.g @ y36)
        assert not (y6 % (36 * U)).any()
        y6 //= 36 * U
        self.flip = int(((lam[:, 0] == 0) & (lam[:, 1] == 1) & (lam[:, 2] == 1) & (y6 == 1)).sum()) < 3
        self.sm = np.c_[lam[:, 1], lam[:, 0], lam[:, 2], -y6] if self.flip else np.c_[lam, y6]
        self.y36 = y36
        self.mult = defaultdict(list)
        for i, k in enumerate(self.id):
            self.mult[k].append(i)
        self.top, self.name, self.by = {}, {}, defaultdict(list)
        for k, v in self.mult.items():
            hi = [i for i in v if self.sm[i, :3].min() >= 0]
            t = max(hi, key=lambda i: self.sm[i, :3].sum())
            self.top[k] = t
            self.name[k] = REPS.get(tuple(int(x) for x in self.sm[t]), "?")
            self.by[self.name[k]].append(k)
        roots = np.array(d["roots"], dtype=np.int64)
        self.allroots = roots
        ortho = [r for r in roots if not any(r @ self.g @ x for x in (a, b, w))]
        self.hroots = [r for r in ortho if tuple(r) > tuple(-r)]                      # includes the roots with hypercharge, as in the first code
        self.hw = np.array([self.dynkin(r) for r in self.hroots]).T
        self.o28 = np.c_[self.odd, self.ro]
        self.has_odd = self.o28.any(1)
        steps = d["right roots of dbar X (even; odd), twelfths"]
        self.steps = [[(tuple(e), tuple(o)) for e, o in zip(p[0], p[1], strict=True)] for p in steps]
        rng = np.random.default_rng(7700)
        rr = [int(x) for x in rng.integers(0, MASK, 22)]
        self.hq = np.array([sum(int(x) * y for x, y in zip(row, rr, strict=True)) % (MASK + 1) for row in self.q.tolist()], dtype=np.int64)
        self._goal, self._signs = {}, {}

    def dynkin(self, a):
        x = 2 * (self.q @ self.g @ a)
        nn = int(a @ self.g @ a)
        assert not (x % nn).any()
        return x // nn

    def comp(self, k, *w):
        return next(i for i in self.mult[k] if tuple(self.sm[i, :3]) == w)

    def goal(self, m, p):
        """Reversed parts of the sums of m_i roots of plane i whose unreversed part is p."""
        key = (m, p)
        if key not in self._goal:
            sums = {((0,) * 6, (0,) * 6)}
            for i in range(3):
                new = set()
                for c in itertools.combinations_with_replacement(self.steps[i], m[i]):
                    e = tuple(sum(x[0][j] for x in c) for j in range(6))
                    o = tuple(sum(x[1][j] for x in c) for j in range(6))
                    new |= {(tuple(a + b for a, b in zip(s[0], e, strict=True)), tuple(a + b for a, b in zip(s[1], o, strict=True))) for s in sums}
                sums = new
            self._goal[key] = frozenset(o for e, o in sums if e == p)
        return self._goal[key]

    def signs(self, t):
        if t not in self._signs:
            self._signs[t] = np.array([(1, *s) for s in itertools.product((1, -1), repeat=t - 1)], dtype=np.int64)
        return self._signs[t]

    def rules(self, idx):
        """idx: (N, n) state indices. Returns (allowed, flag of the hidden-spin shortcut, counter of the first failing rule)."""
        idx = np.asarray(idx, dtype=np.int64)
        n_rows = len(idx)
        ok, flag, why = np.zeros(n_rows, bool), np.zeros(n_rows, bool), Counter()
        if not n_rows:
            return ok, flag, why
        gq = self.q[idx].sum(1)
        g_ok = ~gq.any(1)
        ns = self.n[idx].sum(1)
        s_ok = (ns[:, 0] % 6 == 0) & (ns[:, 1] % 3 == 0)
        m = self.r[idx].sum(1) - 6
        h_ok = ~(m % 6).any(1) & (m.min(1) >= 0)
        p = -self.pr[idx].sum(1)
        n_even = ~(self.n[idx][:, :, 0] % 2).any(1)
        why["G"] += int((~g_ok).sum())
        why["S"] += int((g_ok & ~s_ok).sum())
        why["H"] += int((g_ok & s_ok & ~h_ok).sum())
        for a in np.flatnonzero(g_ok & s_ok & h_ok):
            row = idx[a]
            mm = tuple(int(x) for x in m[a] // 6)
            goal = self.goal(mm, tuple(int(x) for x in p[a]))
            if not goal:
                why["P"] += 1
                continue
            if n_even[a]:
                vec = self.o28[row[self.has_odd[row]]]
                if len(vec) == 0:
                    good = (0,) * 6 in goal
                else:
                    z = self.signs(len(vec)) @ vec
                    z = z[~z[:, :22].any(1)][:, 22:]
                    good = any(tuple(x) in goal or tuple(-x) in goal for x in z.tolist())
                if not good:
                    why["N"] += 1
                    continue
            ok[a] = True
            flag[a] = self.shortcut(row)
        return ok, flag, why

    def shortcut(self, row):
        """The hidden-spin shortcut of the first code, as stated in words: along some hidden root one multiplet carries more than half of the spin."""
        seen = {}
        for i in row:
            mm = self.id[i][0]
            if mm in seen and tuple(self.sm[seen[mm]]) != tuple(self.sm[i]):
                return False
            seen[mm] = i
        w = np.abs(self.hw[row])
        ms = [self.id[i][0] for i in row]
        for c in range(w.shape[1]):
            spin = defaultdict(int)
            for mm, x in zip(ms, w[:, c], strict=True):
                spin[mm] += int(x)
            if 2 * max(spin.values()) > sum(spin.values()):
                return True
        return False


def hnf(rows):
    """Echelon basis (python integers) of the lattice spanned by the rows, and the pivots."""
    rows = [list(map(int, r)) for r in rows if any(r)]
    basis, piv = [], []
    for c in range(len(rows[0])):
        while True:
            act = [r for r in rows if r[c]]
            if len(act) <= 1:
                break
            act.sort(key=lambda r: abs(r[c]))
            lead = act[0]
            for r in act[1:]:
                k = r[c] // lead[c]
                for j in range(len(r)):
                    r[j] -= k * lead[j]
        act = [r for r in rows if r[c]]
        if act:
            basis.append(act[0])
            piv.append(c)
            rows = [r for r in rows if r is not act[0] and any(r)]
    assert not rows
    return basis, piv


def coords(x, basis, piv):
    x, out = list(map(int, x)), []
    for r, p in zip(basis, piv, strict=True):
        k, rem = divmod(x[p], r[p])
        assert rem == 0
        out.append(k)
        x = [a - k * b for a, b in zip(x, r, strict=True)]
    assert not any(x)
    return out


def gf2(rows, rhs):
    """Solutions of rows . x = rhs mod 2: (one solution or None, number of free unknowns)."""
    a = [[*(v % 2 for v in r), b % 2] for r, b in zip(rows, rhs, strict=True)]
    n, piv, r = len(a[0]) - 1, [], 0
    for c in range(n):
        k = next((i for i in range(r, len(a)) if a[i][c]), None)
        if k is None:
            continue
        a[r], a[k] = a[k], a[r]
        for i in range(len(a)):
            if i != r and a[i][c]:
                a[i] = [x ^ y for x, y in zip(a[i], a[r], strict=True)]
        piv.append(c)
        r += 1
    if any(row[-1] for row in a[r:]):
        return None, 0
    x = [0] * n
    for i, c in enumerate(piv):
        x[c] = a[i][-1]
    return x, n - len(piv)


def load_cert(path):
    with gzip.open(path, "rt", encoding="utf8") as h:
        return json.loads(h.read())


def setup(cert_path):
    """Content, the 74 states in the order of the certificate, parity of every multiplet."""
    c, cert = Content(), load_cert(cert_path)
    neutral = {str(k): c.top[k] for k in c.by["1"]}
    f74 = []
    for fl in cert["fields"]:
        i = neutral[fl["name"]]
        assert c.q[i].tolist() == fl["charges"], fl["name"]
        f74.append(i)
    basis, piv = hnf([*c.q.tolist(), *c.allroots.tolist()])
    co = {i: coords(c.q[i], basis, piv) for i in range(len(c.q))}
    even = set(f74)
    rows = [co[c.top[k]] for k in c.by["1"]] + [coords(r, basis, piv) for r in c.smroots]
    rhs = [0 if c.top[k] in even else 1 for k in c.by["1"]] + [0, 0, 0]
    chi, free = gf2(rows, rhs)
    info = {"rank of the charge lattice": len(basis), "character exists": chi is not None, "free bits left by the neutral fields and the Standard Model roots": free}
    x = {k: sum(a * b for a, b in zip(co[c.top[k]], chi, strict=True)) % 2 for k in c.top}
    info["components with the parity of their multiplet"] = all(sum(a * b for a, b in zip(co[i], chi, strict=True)) % 2 == x[k] for k, v in c.mult.items() for i in v)
    info["parity of the roots (even, odd)"] = [sum(1 for r in c.allroots if sum(a * b for a, b in zip(coords(r, basis, piv), chi, strict=True)) % 2 == s) for s in (0, 1)]
    if free == 1:                                                                       # the other character: this one times (-1)^(6Y), the same symmetry up to hypercharge
        y = {k: (x[k] + int(c.sm[c.top[k], 3])) % 2 for k in c.top}
        sol, _ = gf2([*rows, *(co[c.top[k]] for k in c.top)], [*rhs, *(y[k] for k in c.top)])
        info["the other character is this one times (-1)^(6Y)"] = sol is not None
        rec = PARITIES()                                                               # only to take the same one of the two as the first code
        if sol is not None and dict(Counter(f"{c.name[k]}{y[k]}" for k in c.top if c.name[k] != "1")) == rec:
            x = y
    return c, cert, f74, x, info


def fields(cert_path, out):
    c, cert, f74, x, info = setup(cert_path)
    rec = json.loads((DATA / "b565_classes.json").read_text())[18]
    mine = Counter(f"{c.name[k]}{x[k]}" for k in c.top if c.name[k] != "1")
    res = {"states": len(c.q), "multiplets": len(c.top), "flip": bool(c.flip), "by type": {k: len(v) for k, v in sorted(c.by.items())}, "neutral multiplets": len(c.by["1"]), "even neutral fields in the certificate": len(f74),
           **info, "type and parity, mine": dict(sorted(mine.items())), "type and parity, theirs": dict(sorted(rec["parities"].items())), "type and parity equal": dict(mine) == rec["parities"],
           "hidden positive roots (orthogonal to the Standard Model roots)": len(c.hroots), "of them with hypercharge": int(sum(1 for r in c.hroots if (r @ c.g @ c.y36) != 0)),
           "largest hidden Dynkin label of a state": int(np.abs(c.hw).max()), "largest among the 74": int(np.abs(c.hw[f74]).max()),
           "states with a reversed part": int(c.has_odd.sum()), "of the 74": int(c.has_odd[f74].sum()), "sectors of the 74": dict(Counter(str(tuple(c.n[i])) for i in f74))}
    # phases of the light families
    ph = {}
    for t, (a, b) in {"Q": ("Qb", "Q"), "u": ("ub", "u"), "d": ("db", "d"), "e": ("eb", "e"), "L": ("H", "L")}.items():
        cnt = Counter(x[k] for k in c.by[b])
        cnt.subtract(Counter(x[k] for k in c.by[a]))
        ph[t] = max((0, 1), key=lambda z: cnt[z])
    ph["Hu"] = (ph["Q"] + ph["u"]) % 2
    ph["Hd"] = ph["Hu"]
    res["phases, mine"], res["phases, theirs"] = ph, rec["phases"]
    # D terms and anomalies
    chol = np.linalg.cholesky(c.g.astype(float))
    a = c.q / U @ chol
    t_all = a.sum(0)                                                                  # the list has the 8 states of the octet, both of zero weight
    cos = lambda u, v: float(u @ v / np.linalg.norm(u) / np.linalg.norm(v))             # noqa: E731
    index = {3: {"Q": 1.0, "Qb": 1.0, "u": 0.5, "ub": 0.5, "d": 0.5, "db": 0.5, "octet": 3.0}, 2: {"Q": 1.5, "Qb": 1.5, "L": 0.5, "H": 0.5, "W3": 2.0}}
    res["anomalies"] = {"|Tr q| / 24": float(np.linalg.norm(t_all)) / 24}
    for grp, tab in index.items():
        vec = sum(tab.get(c.name[k], 0) * a[v].mean(0) for k, v in c.mult.items())
        res["anomalies"][f"SU({grp})^2 U(1): cosine with Tr q, and its norm over |Tr q| / 24"] = [cos(vec, t_all), float(np.linalg.norm(vec) / np.linalg.norm(t_all) * 24)]
    hid = [(c.hw[:, ci].astype(float) ** 2)[:, None] * a for ci in range(len(c.hroots))]
    res["anomalies"]["hidden roots (sum of weight^2 q / 4): cosine with Tr q, norm over |Tr q| / 24"] = [[cos(h.sum(0) / 4, t_all), float(np.linalg.norm(h.sum(0) / 4) / np.linalg.norm(t_all) * 24)] for h in hid]
    res["anomalies"]["root lengths (a g a / 432^2): colour, colour, weak, hidden"] = [float(r @ c.g @ r) / U**2 for r in (*c.smroots, *c.hroots)]
    t_list = t_all
    sv = np.linalg.svd(a[[c.top[k] for k in c.by["1"]]], full_matrices=False)
    w = sv[2][: int((sv[1] > 1e-8).sum())].T
    mine_q = a[f74] @ w
    theirs_q, theirs_xi = np.array(cert["Q"]), np.array(cert["xi"])
    rot = np.linalg.lstsq(mine_q, theirs_q, rcond=None)[0]
    res["D terms"] = {"directions": int(w.shape[1]), "theirs": int(theirs_q.shape[1]), "largest |Q theirs - Q mine . R|": float(np.abs(mine_q @ rot - theirs_q).max()), "R orthogonal to": float(np.abs(rot.T @ rot - np.eye(len(rot))).max()),
                      "largest |xi theirs - xi mine . R|, trace over the listed states": float(np.abs(-(t_list @ w) / 48 / np.pi**2 @ rot - theirs_xi).max()),
"largest |xi theirs|": float(np.abs(theirs_xi).max()),
                      "trace outside the 14 directions (all states)": float(np.abs(t_all - (t_all @ w) @ w.T).max())}
    # root operators
    pos = {s: a for a, s in enumerate(f74)}
    at = {(c.id[i][0], tuple(c.q[i])): i for i in range(len(c.q))}
    links, leaving = set(), 0
    neutral_roots = [r for r in c.allroots if not any(r @ c.g @ z for z in c.smroots) and (r @ c.g @ c.y36) == 0]
    for r in neutral_roots:
        for s in f74:
            j = at.get((c.id[s][0], tuple(c.q[s] + r)))
            if j is None:
                continue
            if j in pos:
                links.add((pos[j], pos[s]))
            else:
                leaving += 1
    cl = set()
    for r in cert["roots"]:
        for i, j, _ in r:
            cl |= {(i, j), (j, i)}
    res["hidden roots"] = {"roots without Standard Model charge (both signs)": len(neutral_roots), "links between two of the 74 by such a root": len(links), "links of the 5 stored operators and transposes": len(cl),
                           "stored links that are root links": len(cl & links), "root links outside the stored operators (non-simple roots)": len(links - cl), "links from one of the 74 to a state outside": leaving}
    Path(out).mkdir(parents=True, exist_ok=True)
    (Path(out) / "fields.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


class Join:
    def __init__(self, c, f74):
        self.c, self.f = c, np.array(f74)
        self.h1 = c.hq[self.f]
        self.lev = {0: (np.zeros((1, 0), np.int8), np.zeros(1, np.int64))}
        for k in range(1, 5):
            t = np.array(list(itertools.combinations_with_replacement(range(len(f74)), k)), dtype=np.int8)
            h = np.zeros(len(t), np.int64)
            for j in range(k):
                h += self.h1[t[:, j]]
            self.lev[k] = (t, h & MASK)
            guard()
        t, h = self.lev[4]
        o = np.argsort(t[:, 3], kind="stable")
        self.t4, self.h4 = t[o], h[o]
        self.n4 = np.searchsorted(self.t4[:, 3], np.arange(len(f74)), "right")
        self.keys = {}
        for k in range(1, 5):
            t, h = self.lev[k]
            key = (h << 7) | t[:, 0]
            o = np.argsort(key, kind="stable")
            self.keys[k] = (key[o], t[o])
            guard()

    def gen5(self):
        for j in range(len(self.f)):
            n = self.n4[j]
            yield np.c_[self.t4[:n], np.full(n, j, np.int8)], (self.h4[:n] + self.h1[j]) & MASK

    @staticmethod
    def match(h_a, comb_a, keys, comb_b, extra):
        if not len(h_a):
            return np.zeros((0, comb_a.shape[1] + comb_b.shape[1]), np.int8)
        want = (-(extra + h_a)) & MASK
        amax = comb_a[:, -1].astype(np.int64) if comb_a.shape[1] else np.zeros(len(h_a), np.int64)
        lo = np.searchsorted(keys, (want << 7) | amax, "left")
        hi = np.searchsorted(keys, (want << 7) | 127, "right")
        cnt = hi - lo
        nz = np.flatnonzero(cnt > 0)
        if not len(nz):
            return np.zeros((0, comb_a.shape[1] + comb_b.shape[1]), np.int8)
        rep = np.repeat(nz, cnt[nz])
        off = np.arange(len(rep)) - np.repeat(np.cumsum(cnt[nz]) - cnt[nz], cnt[nz])
        return np.c_[comb_a[rep], comb_b[lo[rep] + off]]

    def solve(self, extra, k):
        """All multisets of k of the 74 (positions, sorted) whose hash plus `extra` is zero."""
        extra = int(extra) & MASK
        if k == 0:
            return np.zeros((1 if extra == 0 else 0, 0), np.int8)
        a, b = k // 2, k - k // 2
        if b <= 4:
            return self.match(self.lev[a][1], self.lev[a][0], *self.keys[b], extra)
        out = []
        for t in range(NB):
            parts = [(cb[s], hb[s]) for cb, hb in self.gen5() for s in [(hb >> SH) == t]]
            cb, hb = np.concatenate([p[0] for p in parts]), np.concatenate([p[1] for p in parts])
            del parts
            key = (hb << 7) | cb[:, 0]
            o = np.argsort(key, kind="stable")
            key, cb = key[o], cb[o]
            guard()
            for ca, ha in (self.gen5() if a == 5 else [self.lev[a]]):
                s = (((-(extra + ha)) & MASK) >> SH) == t
                out.append(self.match(ha[s], ca[s], key, cb, extra))
            del key, cb, hb
            if t % 8 == 7:
                say(f"  degree-{k} join: bucket {t + 1} of {NB}, hits so far {sum(len(x) for x in out)}")
        return np.concatenate(out)


def w_terms(cert_path, out):
    c, cert, f74, x, _ = setup(cert_path)
    j = Join(c, f74)
    say("levels ready")
    f = np.array(f74)
    res, store = {}, {}
    for d in range(3, 11):
        p = j.solve(0, d)
        ok, flag, why = c.rules(f[p]) if len(p) else (np.zeros(0, bool), np.zeros(0, bool), Counter())
        p = np.sort(p[ok], axis=1)
        p = p[np.lexsort(p.T[::-1])]
        _, flag, _ = c.rules(f[p]) if len(p) else (0, np.zeros(0, bool), 0)
        store[f"p{d}"], store[f"i{d}"] = p, flag
        res[d] = {"hash hits (rule G)": int(len(ok)), "first failing rule": dict(why), "allowed by G, S, H, P, N": int(len(p)), "of them flagged by the hidden-spin shortcut": int(flag.sum()), "allowed and not flagged": int((~flag).sum())}
        say("W degree", d, res[d])
    np.savez_compressed(Path(out) / "w_terms.npz", **store)
    (Path(out) / "w_counts.json").write_text(json.dumps(res, indent=1))


OPS = {"MQ": (("Qb", (0, -1, -1)), ("Q", (0, 1, 1))), "Md": (("db", (0, 1, 0)), ("d", (0, -1, 0))), "Me": (("eb", (0, 0, 0)), ("e", (0, 0, 0))), "ML": (("H", (0, 0, 1)), ("L", (0, 0, -1))),
       "MW3": (("W3", (0, 0, 2)), ("W3", (0, 0, -2))), "Moctet": (("octet", (1, 1, 0)), ("octet", (-1, -1, 0))), "Mu": (("ub", (0, 1, 0)), ("u", (0, -1, 0))),
       "yu": (("Q", (0, 1, 1)), ("u", (0, -1, 0)), ("H", (0, 0, -1))), "yd": (("Q", (0, 1, 1)), ("d", (0, -1, 0)), ("L", (0, 0, -1))), "ye": (("L", (0, 0, 1)), ("e", (0, 0, 0)), ("L", (0, 0, -1)))}


def tensors(cert_path, out, total=10):
    c, cert, f74, x, _ = setup(cert_path)
    j = Join(c, f74)
    f = np.array(f74)
    say("levels ready")
    res, rows = {}, []
    legs_out = {}
    for name, op in OPS.items():
        legs = [[(k, c.comp(k, *w)) for k in c.by[r]] for r, w in op]
        if not all(legs):
            continue
        legs_out[name] = [[[list(k), int(i), int(x[k])] for k, i in lg] for lg in legs]
        cnt = Counter()
        for e, z in enumerate(itertools.product(*legs)):
            if sum(x[k] for k, _ in z) % 2:
                continue                                                               # the parity is a function of the charges: rule G forbids these entries
            if len(z) == 2 and op[0][0] == op[1][0] and z[0][0] > z[1][0]:
                continue
            st = [i for _, i in z]
            extra = int(sum(int(c.hq[i]) for i in st)) & MASK
            for k in range(0 if len(z) == 3 else 1, total - len(z) + 1):
                p = j.solve(extra, k)
                if not len(p):
                    continue
                idx = np.c_[np.tile(st, (len(p), 1)), f[p]]
                ok, flag, _ = c.rules(idx)
                for row, fl in zip(np.sort(p[ok], axis=1).tolist(), flag[ok].tolist(), strict=True):
                    rows.append((name, e, k, fl, row))
                cnt[len(z) + k] += int(ok.sum())
                cnt[f"flagged {len(z) + k}"] += int(flag[ok].sum())
        res[name] = {"shape": [len(lg) for lg in legs], "terms by total degree": {str(k): v for k, v in sorted(cnt.items(), key=lambda t: str(t[0]))}}
        say(name, res[name])
    with gzip.open(Path(out) / "tensor_terms.json.gz", "wt", encoding="utf8") as h:
        json.dump({"legs": legs_out, "rows": rows}, h, separators=(",", ":"))
    (Path(out) / "tensor_counts.json").write_text(json.dumps(res, indent=1))
    say("tensor terms", len(rows))


if __name__ == "__main__":
    {"fields": fields, "w": w_terms, "tensors": tensors}[sys.argv[1]](*sys.argv[2:])
