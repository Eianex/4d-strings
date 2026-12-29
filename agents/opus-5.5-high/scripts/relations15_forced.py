# ruff: noqa: E501, E741
r"""Test C: extra pairs that D = 0 forces to be heavy, and the one-loop meeting of the forces with them there  (task relations-15)

Least |v_k|^2 of every neutral field on D = 0 (linear programme).  A field with least value b > 0 and a three-field mass x y s gives an eps block g |v| with two equal singular values:
the two heaviest pairs of that kind weigh at least g b^(1/2) (a submatrix never has larger singular values than the matrix).  Several forced fields of one kind count once (two pairs), unless their blocks share neither row nor column
and the crossed blocks vanish at three fields; then they add up.
g b^(1/2) / sqrt(alpha') = g^2 b^(1/2) M_P / 2, M_s = 5.27e17 g GeV.
Run: python relations15_forced.py SCAN2.json FORCES.json OUT.json
"""
import json
import sys

import numpy as np
from asym_planes2_forces import ALPHA, B, shifts
from relations15_flat import Gauge, unique
from relations15_masses import Couplings, Fields
from relations15_size import MP, programme
from relations15_strings import Neutral, chosen
from scipy.optimize import linprog

SIZES = (40, 30, 25, 20, 16, 13, 10, 8, 6, 5, 4, 3, 2.5, 2, 1.5, 1)


def mates(st):
    """Pairs of kinds (a, b) that can have a mass, a <= b."""
    out = []
    for a in st:
        if a == "N":
            continue
        if a == "L or H_d":
            b = "H_u"
        elif a == "H_u":
            continue
        elif a.startswith("~"):
            b = a[1:]
        elif "~" + a in st:
            b = "~" + a
        elif " " not in a or "or" in a:
            continue
        else:                                                          # exotic: representation and 6 Y
            rep, y = a.split(" ")
            conj = {"(3b,1)": "(3,1)", "(3,1)": "(3b,1)", "(3,2)": "(3b,2)", "(3b,2)": "(3,2)"}.get(rep, rep)
            b = next((z for z in st if " " in z and not z.startswith("~") and z.split(" ")[0] == conj and abs(float(z.split(" ")[1]) + float(y)) < 1e-6 and "or" not in z), None)
        if b in st and (b, a) not in out:
            out.append((a, b))
    return out


def meet(kY, extra, heavy, floor):
    """Largest 1/a of the list with a solution.  extra: {kind: number of multiplets}; heavy: {kind: number forced}; floor(x): largest ln(M_s / M) / 2 pi of a forced multiplet at 1/a = x."""
    B0 = np.array(B)
    kinds = list(extra)
    S = np.array([shifts(a) for a in kinds])
    for x in SIZES:
        t = np.log(5.27e17 * (4 * np.pi / x)**.5 / 91.19) / 2 / np.pi
        rhs = np.array(ALPHA) - t * B0 - x * np.array([kY, 1, 1])
        top = [(extra[a] - heavy.get(a, 0)) * t + (heavy[a] * min(t, floor(a, x)) if heavy.get(a) else 0.) for a in kinds]
        r = linprog(np.zeros(len(S)), A_ub=np.vstack([S.T, -S.T]), b_ub=np.r_[rhs + .3, -rhs + .3], bounds=[(0, z) for z in top])
        if r.status == 0:
            return float(x)
    return None


if __name__ == "__main__":
    scan, out = json.loads(open(sys.argv[1]).read()), []
    for r in unique(chosen(sys.argv[2]), scan):
        for all_on in (False, True):
            N = Neutral(r["case"], scan[r["case"]][r["kind"]]["x"], r["w"], all_on)
            if all_on and len(N.p) == len(N.s.N) or not N.dflat()[0]:
                continue
            n = len(N.p)
            low = np.array([programme(N.p, N.A, e) for e in np.eye(n)])
            low[low < 1e-9] = 0
            F = Fields(N, Gauge(N))
            line = {"case": r["case"], "kind": r["kind"], "kY": r["kY"], "confining": r["confining"], "hidden factor may break": all_on, "forced fields": {int(k): float(low[k]) for k in np.flatnonzero(low)}, "forced pairs": {}}
            heavy, size = {}, {}
            for a, b in mates(N.s.st):
                K = Couplings(F, a, b, top=1)
                blocks = [(i, j, t[0]) for i, j, t in K.mon if low[t[0]] > 0]
                if not blocks:
                    continue
                all3 = {(i, j) for i, j, _ in K.mon}
                pick = []
                for i, j, k in sorted(blocks, key=lambda z: -low[z[2]]):
                    if all(i != p and j != q and (i, q) not in all3 and (p, j) not in all3 for p, q, _ in pick) and not (a == b and any(z in (i, j) for p, q, _ in pick for z in (p, q))):
                        pick.append((i, j, k))
                b2 = min(low[k] for _, _, k in pick)
                m = len(pick) * 2
                if a == b:                                             # M antisymmetric or symmetric in one list: x_i x_j s with i != j fills both blocks
                    m = 4 * len(pick)
                    heavy[a] = m
                else:
                    heavy[a] = heavy[b] = m
                size[a] = size[b] = b2
                line["forced pairs"][f"{a} {b}"] = {"multiplets of the first kind": m, "of": 3 * len(K.X), "least |v|^2": float(b2), "blocks": len(blocks)}

            def floor(a, x, size=size):
                g = (4 * np.pi / x)**.5
                return max(0., np.log(5.27e17 * g / (g**2 * size[a]**.5 * MP / 2)) / 2 / np.pi)
            fr = next(z for z in json.loads(open(sys.argv[2]).read())["strings"] if (z["case"], z["kind"], z["w"]) == (r["case"], r["kind"], r["w"]))
            line["joined, free masses"] = meet(r["kY"], fr["extra"], {}, lambda a, x: 99.)
            line["joined, forced pairs heavy"] = meet(r["kY"], fr["extra"], {k: min(v, fr["extra"].get(k, 0)) for k, v in heavy.items()}, floor)
            line["M over g^2 (GeV)"] = {k: float(v**.5 * MP / 2) for k, v in size.items()}
            out.append(line)
            print({k: v for k, v in line.items()}, flush=True)
    json.dump(out, open(sys.argv[3], "w"))
