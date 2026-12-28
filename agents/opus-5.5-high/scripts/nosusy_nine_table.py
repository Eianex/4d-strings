# ruff: noqa: E501, E741
r"""What stays massless in each of the nine vacua, family by family, and what hidden forces could do  (task nosusy-nine).

For every hypercharge that survives: group left, exact number of massless left-handed fermions (first order in the vevs), their Standard Model species, which feel an unbroken hidden non-abelian factor,
nets by half (a mass needs both partners in one half), cubic Yukawa couplings of the families with scalar doublets and their masses, one-loop coefficients of the hidden factors, charges of the matter each of them holds.
Run: python FILE SCAN9.json POINTS.npz OUT.json
"""
import json
import sys
from collections import Counter, defaultdict

import numpy as np
from higgs_zero_list import COEF
from nosusy_confine_filter import dual_coxeter
from nosusy_e6_engine import Left
from nosusy_e6_parity import nets
from nosusy_half_order3 import gens, solutions
from nosusy_htypes_flat import Mass
from nosusy_htypes_vacuum import null
from nosusy_nine_matter import fermion_matrix
from nosusy_nine_model import String, key
from nosusy_nine_vacuum import NINE
from nosusy_z3_class import algebra

NAMES = {(3, 2, .167): "Q", (3, 1, .667): "u", (3, 1, -.333): "d", (1, 2, .5): "L", (1, 1, 1.): "e"}


def rnd(x):
    return tuple((np.round(x, 3) + 0.).tolist())


def massless(s, f, B):
    """Per half: Counter of weights (projected on the unbroken Cartan directions B) of the massless left-handed fermions, and the same before the vevs."""
    out = []
    for a in (0, 1):
        P, _, M = fermion_matrix(s, f, a)
        q = [rnd(p) for p in P @ B.T]
        ix = defaultdict(list)
        for i, k in enumerate(q):
            ix[k].append(i)
        n = {}
        for k, i in ix.items():
            j = ix.get(tuple(-z + 0. for z in k), [])
            r = int((np.linalg.svd(M[np.ix_(i, j)], compute_uv=False) > 1e-6).sum()) if j else 0
            n[k] = (len(i) - r, len(i))
        out.append(n)
    return out


def species(tri, w, y):
    """Name of a left-handed multiplet up to conjugation, and its orientation.  (The stored hypercharges have five decimals: charges are multiples of 1/60.)"""
    y = round(60 * y) / 60
    if tri == 2 or (tri == 0 and y < 0):
        c, h, o = (3 if tri else 1), -y, -1
    else:
        c, h, o = (3 if tri else 1), y, 1
    k = (c, w, round(h, 3) + 0.)
    return NAMES.get(k, f"({c},{w},{k[2]:g})"), o


def study(s, f, sol):
    on = s.W[(np.abs(f)**2).sum(1) > 1e-6]
    n = s.W.shape[1]
    J = np.kron(np.eye(n // 3), np.ones(3)) / np.sqrt(3)
    B = null(np.vstack([J, on]), n)
    keep = np.array([r for r in s.roots if not len(on) or np.abs(on @ r).max() < 1e-6])
    left, before = algebra(keep), algebra(s.roots)
    ml = massless(s, f, B)
    out = {"V": list(s.V), "group before": [x for x, _ in before], "group after": [x for x, _ in left], "U(1) before": 22 - sum(len(x) for _, x in before), "U(1) after": len(B) - sum(len(x) for _, x in left),
           "fermions": sum(v[1] for h in ml for v in h.values()), "massless": sum(v[0] for h in ml for v in h.values()), "sols": []}
    scal = s.m + s.W @ (s.W.T @ (np.abs(f)**2).sum(1))
    for c, w, e in sol:
        cc, a, Y = gens(s.st, c, w, e)
        if len(on) and np.abs(on @ np.vstack([cc, a, Y]).T).max() > 1e-3:
            continue
        hid = [(x, r) for x, r in left if np.abs(r @ np.vstack([cc, a]).T).max() < 1e-3 and np.abs(r @ cc.T).max() < 1e-3 and not any(np.abs(z - a).max() < 1e-3 or np.abs(z + a).max() < 1e-3 or np.abs(z @ cc.T).max() > .5 for z in r)]
        P2 = {"c": B @ cc.T, "a": B @ a, "Y": B @ Y, "h": [B @ r.T for _, r in hid]}
        n0, per = [Counter(), Counter()], [Counter() for _ in hid]
        T, bSM, tot, held = np.zeros(len(hid)), np.zeros(3), Counter(), np.zeros((len(hid), 3))
        for h, m in enumerate(ml):
            for k, (v, _) in m.items():
                if not v:
                    continue
                p = np.array(k)
                x, z, y = np.round(p @ P2["c"]).astype(int), int(np.round(p @ P2["a"])), float(p @ P2["Y"])
                feel = tuple(i for i, r in enumerate(P2["h"]) if np.abs(p @ r).max() > .5)
                for i in range(len(hid)):
                    T[i] += v * (p @ P2["h"][i][:, 0])**2 / 4
                y = round(60 * y) / 60
                u = v * np.array([(p @ P2["c"][:, 0])**2 / 4, z**2 / 4, y**2])
                bSM += u
                for i in feel:
                    held[i] += u
                if z < 0 or tuple(x) not in ((0, 0), (1, 0), (0, 1)):
                    continue
                q, o = species({(0, 0): 0, (1, 0): 1, (0, 1): 2}[tuple(x)], z + 1, y)
                tot[q, bool(feel)] += v
                n0[h][q, bool(feel)] += o * v
                for i in feel:
                    per[i][q, o, h] += v
        r = {"c": c, "w": w, "kY": e["kY"], "H": [before[i][0] for i in e["H"]], "hidden": [x for x, _ in hid]}
        r["b hidden"] = [round(float(11 / 3 * dual_coxeter(x) - 2 / 3 * t), 2) for (x, _), t in zip(hid, T, strict=True)]
        r["fermion index SM (T3, T2, Y^2)"] = bSM.round(3).tolist()
        r["index held"] = held.round(4).tolist()
        r["free"] = {q: n for (q, z), n in sorted(tot.items()) if not z}
        r["bound (weights of the hidden group counted)"] = {q: n for (q, z), n in sorted(tot.items()) if z}
        r["net by half, free"] = [{q: n for (q, z), n in sorted(h.items()) if not z and n} for h in n0]
        r["net by half, bound"] = [{q: n for (q, z), n in sorted(h.items()) if z and n} for h in n0]
        r["held by"] = [{f"{q}{'+' if o > 0 else '-'}{h}": n for (q, o, h), n in sorted(x.items())} for x in per]
        k = s.st["fe"][2][:, 0] > 0
        p, half = s.st["fe"][1][k], s.st["fe"][0][k][:, 1]
        r["net before, by half"] = [{NAMES.get(q, str(q)): v for q, v in nets(p[half == h], cc, a[None], Y).items()} for h in (0, 1)]
        # doublets
        hd = (np.abs(s.W @ cc.T).max(1) < 1e-3) & (np.abs(np.abs(s.W @ a) - 1) < 1e-3) & (np.abs(np.abs(s.W @ Y) - .5) < 1e-3)
        r["doublets: m^2"] = {f"{x:.3f}": int(n) // 2 for x, n in sorted(Counter(np.round(scal[hd], 3)).items())}
        r["coloured, smallest m^2"] = round(float(scal[np.abs(s.W @ cc.T).max(1) > .5].min()), 3) if (np.abs(s.W @ cc.T).max(1) > .5).any() else None
        ch = np.abs(s.W @ (Y + a / 2)) > 1e-3
        r["electrically charged, smallest m^2"] = round(float(scal[ch].min()), 3)
        r["yukawa"] = yukawa(s, cc, a, Y, hd, scal)
        r["scalar index"] = [[round(float(m), 3), *(np.array([(s.W[z] @ cc[0])**2 / 4, (s.W[z] @ a)**2 / 4, (s.W[z] @ Y)**2]) * 3).round(5).tolist()] for z, m in enumerate(scal)]
        out["sols"].append(r)
    return out


def yukawa(s, cc, a, Y, hd, scal):
    """Cubic couplings doublet (T3 = -1/2 component) x f x f': {pair, half: [number of (weight, weight', scalar) triples, distinct fermion weights on each side, lowest m^2 of the scalar]}."""
    H = [z for z in np.flatnonzero(hd)]
    out = {}
    for h in (0, 1):
        for i in range(4):
            ga, X = s.gaugino[h], s.matter[h][i]
            allf = [(p, "g") for p in ga] + [(p, "m") for p in X]
            pos = defaultdict(list)
            for p, t in allf:
                pos[key(p)].append(t)
            for z in H:
                if s.C[z] != i:
                    continue
                for sg in (1, -1):
                    ph = sg * s.W[z]
                    if ph @ a > 0:
                        continue
                    for p, t in allf:
                        if round(float(p @ a)) != 1:
                            continue
                        q = -(p + ph)
                        for u in pos.get(key(q), ()):
                            # eps coupling (matter, matter) needs phi (h = 0) or phi* (h = 1); gaugino coupling the opposite
                            good = (t == u == "m" and sg == (1 if h == 0 else -1)) or ({t, u} == {"g", "m"} and sg == (-1 if h == 0 else 1))
                            if not good:
                                continue
                            x = np.round(cc @ p).astype(int)
                            if tuple(x) not in ((0, 0), (1, 0), (0, 1)):
                                continue
                            tri = {(0, 0): 0, (1, 0): 1, (0, 1): 2}[tuple(x)]
                            n1, o1 = species(tri, 2, float(p @ Y))
                            n2, o2 = species((3 - tri) % 3, 1, float(q @ Y))
                            e = out.setdefault((n1 + "+-"[o1 < 0] + " " + n2 + "+-"[o2 < 0], h), [0, set(), set(), 1e9])
                            e[0] += 1
                            e[1].add(key(p))
                            e[2].add(key(q))
                            e[3] = min(e[3], float(scal[z]))
    return {f"{k[0]} half {k[1]}": [v[0], len(v[1]), len(v[2]), round(v[3], 3)] for k, v in sorted(out.items())}


if __name__ == "__main__":
    L, mass = Left("E6E6E6A2A2"), Mass(COEF)
    scan = {tuple(o["V"]): o for o in json.loads(open(sys.argv[1]).read())}
    pts = np.load(sys.argv[2])
    out = []
    for V in NINE:
        s = String(L, V, mass)
        r = study(s, pts["_".join(map(str, V))], solutions(scan[V]))
        out.append(r)
        print({k: v for k, v in r.items() if k != "sols"}, flush=True)
    with open(sys.argv[3], "w") as h:
        json.dump(out, h)
