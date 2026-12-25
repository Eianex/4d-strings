# ruff: noqa: E501
"""Can a race of two condensates live with a matter parity and D = 0? (task wide2-filters, point 4)

For every product H of data/wide2_filters_hidden.jsonl with different exponents, and every matter parity with the light cubic top (all of them, not only the 40 stored):
 weights  only vevs whose multiplet can contain a singlet of H: components with zero label under every Cartan generator of H (for diagonal or principal subgroups this is more than allowed);
 parity   P commutes with H, so up to a Cartan element of H it is trivial on the roots that H uses; those are the characters looked at;
 test     sum |v|^2 q = -t with |v|^2 >= 0 (Cartan part of D = 0), and the largest solution leaves no U(1) besides the Standard Model and H.
Each `no` is a proof up to linear-programme tolerance; a `yes` with H made of whole simple factors is an existence proof only if one component per multiplet is enough (`one`), else an open case.
Run: python wide2_filters_run.py run TREE wide2_filters_race HIDDEN.jsonl OUT.jsonl KEYS
"""

import json
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import a2cubed_check_models as cm
import a2cubed_dilaton_hidden as hd
import a2cubed_filters_all as al
import a2cubed_filters_second as se
import numpy as np
from scipy.optimize import linprog

CAS = {"A1": 2, "A2": 3, "A3": 4}


def main(hidden, out, keys):
    hid = {d["key"]: d for d in map(json.loads, Path(hidden).read_text(encoding="utf8").splitlines())}
    for key in keys.split(","):
        c, study = se.case(key)
        f, d = c.m.f, hid[key]
        sp, (fa, fb, fw, ff) = cm.Spectrum(study.mod), study.fr       # the hidden factors exactly as a2cubed_dilaton_hidden.analyse() finds them
        lat, fy = sp.lat, ff - (4 * fa + 2 * fb) / 3 - fw
        roots = np.array([q for q in sp.gauge if any(q)])
        dot = np.abs(np.stack([lat.ip(roots / cm.U, v) for v in (fa, fb, fw, fy)])).max(0)
        comp = hd.simple_system(lat, roots[dot < 1e-6])
        lab = [hd.labels(lat, c.q.astype(float), s) for _, s in comp]
        simple = [s for _, s in comp]
        ix = list(range(len(comp)))
        for (k, _), v, g in zip(comp, lab, d["factors"], strict=True):  # control: same factor, same b from the components
            dbl = sum(1 for i, z in enumerate(c.m.sm) if not any(z[:2]) and tuple(c.m.sm[c.top[c.m.id[i]]][:2]) == (1, 1))
            assert k == g["group"] and (abs(3 * CAS[k] - float((v[:, -1] ** 2).sum()) / 4 - float(Fr(g["b all"])) ) < 1e-9 or dbl), (key, k, g["b all"])
        ids = [i for _, i in c.neutral]
        par = [np.array(chi) for chi, h, el in al.characters(c, 2) if al.TYPE.get((2, h, el))]
        good = []
        y = al.rt.Study(f)
        y, st = al.fl.yukawas(y), y
        y["down"] = [[list(a) for a in k] for k in st.triples(st.Q, st.comps((1, 0, 0, 2)), st.comps((0, 0, 1, -3)))]
        el = {tuple(chi): (h, e) for chi, h, e in al.characters(c, 2)}
        for chi in par:
            if al.tops(c, y, c.co @ chi % 2, 2, *el[tuple(chi)])[0]:
                good.append(chi)
        print(key, "parities", len(par), "with the light top", len(good), f"{cm.memory():.0f} MB", flush=True)

        def flat(on, rank, a=c.a, t=c.t, c=c):
            """None, or the number of U(1) left besides those of the Standard Model and H."""
            if not on:
                return None
            m, n = a[on].T, len(on)
            z = linprog(np.r_[-np.ones(n), np.zeros(n + 1)], A_eq=np.c_[m, m, t[:, None]], b_eq=np.zeros(len(m)), bounds=[(0, 1)] * n + [(0, None)] * n + [(1, None)], method="highs")
            if z.status:
                return None
            p = [i for i, s in zip(on, z.x[:n], strict=True) if s > 1e-6]
            return c.rk - 4 - rank - int(np.linalg.matrix_rank(a[p], 1e-8))
        for h in d["every product of two factors or more with different exponents"]:
            car, used = [], []
            for _, _, e in h:
                car.append(sum(lab[ix[i]] @ np.array(m).T for i, m in e))
                for i, m in e:
                    m = np.array(m)
                    used += [simple[ix[i]][j] for j in range(m.shape[1]) if m[:, j].any()]
            car = np.hstack(car)
            on = [i for i in ids if not car[i].any()]
            dif = [np.array(st_root(c, r)) for r in used]
            res, best = Counter(), None
            for chi in good:
                if any(int(r @ chi) % 2 for r in dif):
                    continue
                u = flat([i for i in on if not int(c.co[i] @ chi) % 2], car.shape[1])
                res["no D = 0" if u is None else f"D = 0, {u} U(1) left"] += 1
                if u == 0 and best is None:
                    best = chi.tolist()
            row = {"key": key, "H": h, "vevs allowed by H": len(on), "without any symmetry": (lambda u: "no D = 0" if u is None else f"D = 0, {u} U(1) left")(flat(on, car.shape[1])),
                   "parities that commute": sum(res.values()), "result": dict(res), "example": best}
            print(json.dumps(row), flush=True)
            with open(out, "a", encoding="utf8", newline="\n") as fo:
                fo.write(json.dumps(row, separators=(",", ":")) + "\n")


def st_root(c, r):
    """Coordinates of a root in the basis of c.co: difference of two components of one multiplet."""
    if not hasattr(c, "_ix"):
        c._ix = {tuple(int(x) for x in q): i for i, q in enumerate(c.q)}
    r = tuple(int(x) for x in r)
    for q, i in c._ix.items():
        j = c._ix.get(tuple(x - s for x, s in zip(q, r, strict=True)))
        if j is not None:
            return c.co[i] - c.co[j]
    raise ValueError("no pair of components differs by this root")
