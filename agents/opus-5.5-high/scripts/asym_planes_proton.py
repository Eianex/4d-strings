# ruff: noqa: E501, E731, E741
r"""Residual gauge Z_N of every string with exact families: which proton operators can it forbid with all fermion masses allowed?  (task asym-planes, part 5b)

The element is e(delta.p), no half turn, W class 0.  Every kind comes three times, so classes are counted in kinds: Q at 0 (hypercharge freedom), H_d at h, H_u at -h, d at -h, u at h, L at l, e at -l - h.
So a gauge element ALWAYS allows mu: a triplet of kinds cannot single out one Higgs pair (that needs the half turn).  Forbidden when non-zero: udd: h, QLd and LLe: l - h, QQQL and uude: l, L H_u: l - h.
All homomorphisms of the charge lattice are solved exactly; then D = 0 with neutral states of class 0 (singlets of the factors that confine the half charges), then the masses with the same vevs.
Run: python FILE SCAN.json OUT.json [largest number of elements tried per pattern [largest k_Y [cases separated by commas [numbers of the patterns]]]]
The list of elements is cut after LIMIT seconds (then the number tried is negative): a positive answer is exact, a negative one is not a proof.
"""
import json
import sys
import time
from collections import Counter

import numpy as np
from asym_planes_all import Cone, second
from asym_planes_classes import Affine
from asym_planes_confined import confining
from asym_planes_flat import flat
from asym_planes_lattice import states
from asym_planes_scan import basis, colour
from asym_planes_turn import species

PATTERNS = {"Z2 (h, l) = (1, 0): udd, QLd, LLe": (2, 1, 0), "Z3 (1, 1): udd, QQQL, uude": (3, 1, 1), "Z3 (1, 2): udd, QLd, LLe, QQQL, uude": (3, 1, 2), "Z3 (1, 0): udd, QLd, LLe": (3, 1, 0), "Z4 (1, 2): all five": (4, 1, 2), "Z4 (1, 3): all five": (4, 1, 3), "Z4 (2, 1): all five": (4, 2, 1)}
WANT = {"Q": lambda h, l: 0, "u": lambda h, l: h, "d": lambda h, l: -h, "e": lambda h, l: -l - h}
BUDGET = 15.                                                         # seconds for D = 0 and the masses, checked between two sets of neutral states
LIMIT = 3.                                                            # seconds for each pattern of each string
MIRROR = (("Q", "~Q"), ("u", "~u"), ("d", "~d"), ("e", "~e"), ("L or H_d", "H_u"))


def prepare(case, s, w):
    name = case.split()[0]
    r, k, T = states(name, second(case), [np.array(v) for v in s["x"]])
    c, w2 = colour(name)
    P = np.vstack([r[k == 1], T])
    B = basis(np.vstack([P, c, w2[None]]))
    D = np.linalg.pinv(B)
    S = np.vstack([c, w2])
    off = np.eye(S.shape[1]) - np.linalg.pinv(S) @ S
    st = {}
    lab = ["U"] * int((k == 1).sum()) + ["T"] * len(T)
    for a, p, u in zip(species(P, c, w2, w), P, lab, strict=True):
        if a:
            n = -p @ D
            assert np.abs(n - np.round(n)).max() < 1e-4
            st.setdefault(a, []).append((np.round(n).astype(int), -p @ off, u))
    a = np.vstack([r, T]) @ w
    if np.abs(a - np.round(a)).max() < 1e-3:
        H = np.zeros((0, len(w)))
    else:
        good, f = confining((r, k, T), c, w2, w)
        if not good:
            return None
        H = np.vstack([f[i][1] for i in good[0]])
    N = [(n, p) for n, p, _ in st["N"] if not len(H) or np.abs(H @ p).max() < 1e-6]
    return st, N, -3 * (r[k == 1].sum(0) + T.sum(0)), np.round(S @ D).astype(int), len(B)


class Stop(Exception):
    pass


CLOCK = [1e18]


def assign(z, todo, need, N):
    if time.time() > CLOCK[0]:
        raise Stop
    if not todo:
        if not any(need.values()):
            yield z
        return
    if sum(abs(v) for v in need.values()) > len(todo):
        return
    j = next((j for j, i in enumerate(todo) if z.value(i[0]) is not None), 0)
    n, sg = todo[j]
    v = z.value(n)
    for a in ([v] if v is not None else range(N)):
        z2 = z.impose(n, a)
        if z2 is None:
            continue
        nd = Counter(need)
        nd[a if sg > 0 else -a % N] -= sg
        yield from assign(z2, todo[:j] + todo[j + 1:], nd, N)


def elements(st, S, f, N, h, l):
    z = Affine(N, f)
    for n in S:
        z = z.impose(n, 0)
    todo = [(a, Counter({fn(h, l) % N: 1})) for a, fn in WANT.items()] + [("L or H_d", Counter({l % N: 1}))]

    def rec(z, i):
        if i == len(todo):
            yield z
            return
        a, need = todo[i]
        for z2 in assign(z, [(n, 1) for n, *_ in st.get(a, [])] + [(n, -1) for n, *_ in st.get(dict(MIRROR)[a], [])], need, N):
            yield from rec(z2, i + 1)
    yield from rec(z, 0)


def higgs(st, z, N, h):
    """Is there a doublet of class h and an H_u of class -h, that is, a Higgs pair with the wanted couplings?"""
    return any(z.value(n) in (h, None) for n, *_ in st["L or H_d"]) and any(z.value(n) in (-h % N, None) for n, *_ in st.get("H_u", []))


def study(st, on, A, S, f, N, h, l, top, rng):
    """(number of sets of neutral states tried, best result); the number is -1 - n when the list was cut by the clock."""
    out = [0, None]
    CLOCK[0] = time.time() + LIMIT
    try:
        search(out, st, on, A, S, f, N, h, l, top, rng)
    except Stop:
        out[0] = -1 - out[0]
    CLOCK[0] = 1e18
    return tuple(out)


def search(out, st, on, A, S, f, N, h, l, top, rng):
    done = set()
    for z in elements(st, S, f, N, h, l):
        if not higgs(st, z, N, h):
            continue
        # neutral states: classes may be free; try the particular element and random members of the family of the same solution
        for t in range(1 if not z.size() else 4):
            chi = (z.p + (rng.integers(N, size=z.size()) @ z.G if t else 0)) % N
            q = np.array([p for n, p in on if n @ chi % N == 0])
            key = q.tobytes()
            if key in done or not len(q):
                continue
            if time.time() > CLOCK[0] + BUDGET:
                raise Stop
            done.add(key)
            out[0] += 1
            q = np.unique(np.round(q, 9), axis=0)
            yes, sup = flat(q, A) if np.abs(A).max() > 1e-6 else (True, range(len(q)))
            if yes:
                q = q[sup]
                cone = Cone(q)
                o = {"on": len(q), "rank": int(np.linalg.matrix_rank(q, tol=1e-6)), "massless pairs of kinds": {}}
                for a, b in MIRROR:
                    if a in st and b in st:
                        M = np.array([[cone(p + r) for _, r, _ in st[b]] for _, p, _ in st[a]]) * rng.normal(size=(len(st[a]), len(st[b])))
                        o["massless pairs of kinds"][a] = len(st[b]) - int(np.linalg.matrix_rank(M, tol=1e-9))
                vals = {a: [int(n @ chi % N) for n, *_ in st[a]] for a in ("u", "H_u")}
                o["up couplings (sector of u, of H_u)"] = sorted({(v[2], x[2]) for i, v in enumerate(st["u"]) for j, x in enumerate(st["H_u"]) if vals["u"][i] == h % N and vals["H_u"][j] == -h % N and cone(st["Q"][0][1] + v[1] + x[1])})
                m = sum(o["massless pairs of kinds"].values())
                if out[1] is None or m < out[1][0]:
                    out[1] = (m, o, chi.tolist())
                if m == 0:
                    return
        if out[0] >= top:
            return


if __name__ == "__main__":
    d = json.loads(open(sys.argv[1]).read())
    top = int(sys.argv[3]) if len(sys.argv) > 3 else 200
    kmax = float(sys.argv[4]) if len(sys.argv) > 4 else 99.
    cases = sys.argv[5].split(",") if len(sys.argv) > 5 else list(d)
    pats = {a: v for i, (a, v) in enumerate(PATTERNS.items()) if len(sys.argv) < 7 or str(i) in sys.argv[6]}
    res = []
    for case, kinds in d.items():
        for j, s in enumerate(kinds):
            for z in s["sol"]:
                if z["miss"] or z["kY"] > kmax or case not in cases:
                    continue
                o = prepare(case, s, np.array(z["w"]))
                if o is None or "H_u" not in o[0]:
                    continue
                st, on, A, S, f = o
                if np.abs(A).max() > 1e-6 and (not on or not flat(np.unique(np.round([p for _, p in on], 9), axis=0), A)[0]):
                    continue
                rng = np.random.default_rng(0)
                r = {nm: study(st, on, A, S, f, N, h, l, top, rng) for nm, (N, h, l) in pats.items()}
                res.append({"case": case, "kind": j, "kY": z["kY"], "w": z["w"], "algebra": s["algebra"], "patterns": {a: {"elements tried": b[0], "best": b[1]} for a, b in r.items()}})
                print(case, j, z["kY"], "".join(s["algebra"]), {a.split(":")[0]: (b[0], b[1] and b[1][:2]) for a, b in r.items() if b[1]}, flush=True)
                with open(sys.argv[2], "w") as fh:
                    json.dump(res, fh)
