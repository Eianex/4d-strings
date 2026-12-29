# ruff: noqa: E501, E741
r"""Vacua with an exact Z4R in the strings of the 1/6 twist on N(D4^6) minus an A2  (task sixth-lattices, step 3)

Input: strings where sixth_lattices_z4r.py finds elements g = half turn x torus with the classes of Z4R (matter 1/4, Higgs 0, W 1/2).  For every such g, by charges and classes only:
  D = 0 on the Cartan torus with fields of class 0 (two fields exchanged by the turn have the same size), gauge U(1)s left, the mass rank of every charged kind (left charge in the cone of the fields that are on, classes adding to 1/2), one-loop forces with free masses, light neutrinos with a Majorana mass.
Classes in eighths: a field left alone has one class, two exchanged fields have y and y + 1/2.
Run: python FILE Z4R.json SCAN.sol COUNT OUT.json
"""
import json
import subprocess
import sys
import time
from collections import Counter

import numpy as np
import sixth_lattices_z4r as Z
import target_symmetry_flip as TF
from relations16_forced import Torus
from sixth_lattices_tests import hidden, model, read
from sixth_susy_vacuum import Vac, centre, forces, key


def elements(h, exe, most=100000):
    """Class (row value c of target_symmetry_count.cpp, mod 4) of every row for every good g."""
    lift = h.torus()
    kinds = sorted(h.S.items(), key=lambda t: len(t[1][0]) + len(t[1][1]) + (t[0] not in TF.TARGET))
    Y0, n, red, F, depth = (h.X @ lift.T) % 4, len(lift), [], [], []

    def new(v):
        v = v.copy()
        for p, w in red:
            if v[p]:
                v ^= w
        nz = np.flatnonzero(v)
        if len(nz):
            red.append((nz[0], v))
        return bool(len(nz))
    for _, (I, J) in kinds:
        F += [Y0[r] % 2 for r in [*I, *J] if new(Y0[r] % 2)]
        depth.append(len(F))
    F += [e for e in np.eye(n, dtype=int) if new(e)]
    Y = (Y0 @ TF.inverse2(np.array(F))) % 4
    txt = [f"{n} {len(kinds)}"]
    for (k, (I, J)), B in zip(kinds, depth, strict=True):
        txt.append(" ".join(map(str, TF.TARGET.get(k, (0, 0, 0, 0)))) + f" {B} {len(I)} {len(J)}")
        txt += [f"{h.b4[r] % 4} {int(h.par[r])} " + " ".join(map(str, Y[r])) for r in [*I, *J]]
    r = subprocess.run([exe, str(most)], input="\n".join(txt), capture_output=True, text=True, check=True).stdout.split()
    bit = lambda x: (int(x) >> np.arange(n)) & 1                        # noqa: E731
    return [(h.b4 + Y @ bit(a) + 2 * (Y @ bit(b))) % 4 for a, b in zip(r[::2], r[1::2], strict=True)]


def classes(h, c, i):
    """Classes in eighths of the row i."""
    return [2 * c[i]] if not h.par[i] else [int(c[i]), int(c[i]) + 4]


class ZVac(Vac):
    def __init__(self, M, h, c, confined=()):
        P = h.P
        S = [M.c, M.w, M.Y[None], *[M.al[int(z.split(":")[1])][1] for z in confined]]
        bad = np.abs(P @ np.vstack(S).T).max(1) > 1e-6
        self.M, self.A, self.memo, seen = M, P.sum(0), {}, {}
        for r, (i, j, *_) in enumerate(h.rows):
            if not bad[i] and c[r] == 0:
                p = P[i] if j < 0 else P[i] + P[j]
                seen.setdefault(key(p), []).append(r)
        self.rows = list(seen.values())
        self.kinds, self.p = self.rows, np.array([P[h.rows[k[0]][0]] + (P[h.rows[k[0]][1]] if h.rows[k[0]][1] >= 0 else 0) for k in self.rows]).reshape(-1, P.shape[1])
        self.h, self.t, self.b = h, Torus(self.p, self.A) if len(self.p) else None, -self.A / 12

    def prepare(self):
        self.i = self.on()
        f = {key(self.h.P[k]): self.h.P[k] for a in self.i for r in self.rows[a] for k in self.h.rows[r][:2] if k >= 0}
        self.one = np.array(list(f.values()))
        self.T, self.i = Torus(self.one, self.A), range(len(self.one))
        return self


def table(v, h, c, I, J, extra=0., target=4):
    """Allowed mass terms between the eigenstates of the rows I and J."""
    a = [(i, x) for i in I for x in classes(h, c, i)]
    b = [(j, x) for j in J for x in classes(h, c, j)]
    T = np.zeros((len(a), len(b)), bool)
    for m, (i, x) in enumerate(a):
        for n, (j, y) in enumerate(b):
            if (x + y - target) % 8 == 0:
                T[m, n] = any(v.ok(h.P[p] + h.P[q] + extra) for p in h.rows[i][:2] if p >= 0 for q in h.rows[j][:2] if q >= 0)
    return T, a, b


def hid(M, p):
    """Weyl length of p in each hidden factor, as text."""
    return " ".join(f"{n}:{i}={p @ np.linalg.pinv(s) @ s @ p:.2f}" for i, (n, s) in enumerate(M.al) if i not in (M.ic, M.iw) and abs(p @ np.linalg.pinv(s) @ s @ p) > 1e-3)


def study(r, exe):
    M = model("d4", r)
    t0, res = time.time(), {}
    S0 = np.vstack([M.c, M.w])
    out = np.eye(M.P.shape[1]) - np.linalg.pinv(S0) @ S0
    C = centre(M)
    print(r["V"], round(r["kY"], 3), hidden(M), "confining choices", [x[0] for x in C[:12]], flush=True)
    for w, G in Z.flips(r["V"], M):
        h = TF.Half(r["V"], M.ic, M.iw, M.Y, G)
        el, seen, cnt = elements(h, exe), set(), Counter()
        for c in el:
            k = tuple(c.tolist())
            if k in seen:
                continue
            seen.add(k)
            cnt["different"] += 1
            for names, _ in C[:12]:
                v = ZVac(M, h, c, names)
                if len(v.p) and v.solvable():
                    break
            else:
                continue
            cnt["D = 0"] += 1
            v.prepare()
            left = 22 - int(np.linalg.matrix_rank(np.vstack([M.c, M.w, M.Y[None], v.one, *[M.al[int(z.split(":")[1])][1] for z in names]]), tol=1e-6))
            # masses, colour and weak components taken out of the charge
            Pold, h.P = h.P, h.P @ out
            one, v.memo = v.one, {}
            pairs = []
            for (nm, y), (I, J) in h.S.items():
                T, a, b = table(v, h, c, I, J)
                n = min(T.shape) - (nm == "2" and abs(y - 3) < .01)
                m = v.match(T)
                if nm == "2" and y == 0:
                    n, m = n, m
                lab = {"Q": "(3,2)", "3b": "(3,1)", "2": "(1,2)", "1": "(1,1)"}[nm]
                pairs.append((lab, -y if nm == "3b" else y, int(n), int(n - min(m, n))))
            # doublets with Y = 0 are listed twice (weight up of both members): their own mass matrix
            ob = [i for i, x in enumerate(h.rows) if (np.abs(Pold[x[0]] @ M.c.T) < .1).all() and abs(Pold[x[0]] @ M.Y) < 1e-3 and abs(abs(Pold[x[0]] @ M.w[0]) - 1) < .1]
            z = [[i for i in ob if round(Pold[h.rows[i][0]] @ M.w[0]) == s] for s in (1, -1)]
            pairs = [p for p in pairs if p[:2] != ("(1,2)", 0.)]
            if ob:
                T, _, _ = table(v, h, c, *z)
                pairs.append(("(1,2)", 0., len(T) / 2, len(T) / 2 - v.match(T) / 2))
            Hu = [i for i in h.S["2", 3.][1] if 0 in classes(h, c, i)]
            Li = h.S["2", 3.][0]
            Li = [i for i in Li if {2, 6} & set(classes(h, c, i))]
            nu = 0
            for q in {key(h.P[h.rows[i][0]]): h.P[h.rows[i][0]] for i in Hu}.values():
                T, a, b = table(v, h, c, Li, Li, 2 * q)
                nu = max(nu, v.match(T))
            # which charged singlets stay light: hidden representation (index under each hidden factor)
            stay = []
            for (nm, y), (I, J) in h.S.items():
                T, a, b = table(v, h, c, I, J)
                if nm == "1":
                    for x, ax, s in ((a, 1, 1), (b, 0, -1)):
                        stay += [(s * y, x[m][1], hid(M, Pold[h.rows[x[m][0]][0]])) for m in np.flatnonzero(~T.any(ax))]
            h.P = Pold
            lost = sum(p[3] for p in pairs)
            f = forces(r["kY"], pairs, grid=np.arange(1, 30, 1.))
            free = forces(r["kY"], [(*p[:3], 0) for p in pairs], grid=np.arange(1, 30, 1.))
            cnt["no U(1) left"] += left == 0
            cnt["all pairs massive"] += lost == 0
            cnt["both"] += left == 0 and lost == 0
            cnt["both, forces"] += left == 0 and lost == 0 and bool(f["range"])
            sig = (left, lost, nu, str(f["range"]), str([p for p in pairs if p[3]]))
            if sig not in res:
                res[sig] = {"n": 0, "c": c.tolist(), "confining": names, "left U(1)": int(left), "never massive": float(lost), "neutrinos": int(nu), "forces": f, "forces if every pair is free": free["range"], "pairs": pairs, "no mass term at all": [[*k, n] for k, n in Counter(stay).items()], "on": len(one)}
            res[sig]["n"] += 1
        print("  flip", w, "elements", len(el), dict(cnt), round(time.time() - t0), "s", flush=True)
        for s, x in sorted(res.items(), key=lambda t: (t[0][1], t[0][0]))[:12]:
            print("    ", x["n"], "U(1) left", s[0], "never massive", s[1], s[4], "neutrinos", s[2], "1/alpha", s[3], "all free", x["forces if every pair is free"], "on", x["on"], "confining", x["confining"], "no mass term", x["no mass term at all"], flush=True)
    return {"V": r["V"], "kY": r["kY"], "y": r["y"].tolist(), "c": r["c"], "w": r["w"], "hidden": hidden(M), "counts": dict(cnt), "vacua": sorted(res.values(), key=lambda x: (x["never massive"], x["left U(1)"]))[:20]}


if __name__ == "__main__":
    good = [o for o in json.load(open(sys.argv[1])) if any(f["Z4R"] for f in o["flips"])]
    rows, res = read(sys.argv[2]), []
    for o in good:
        r = next(r for r in rows if list(r["V"]) == o["V"] and np.abs(r["y"] - o["y"]).max() < 1e-6 and r["c"] == tuple(o["c"]) and r["w"] == tuple(o["w"]))
        res.append(study(r, sys.argv[3]))
        json.dump(res, open(sys.argv[4], "w"), default=lambda x: x.item())
