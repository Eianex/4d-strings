# ruff: noqa: E501, E741
r"""Is there an element g x torus of order 4 with the classes of Z4R (matter 1/4, Higgs 0, every other charged pair massive from W)?  (task z4r-build, step 2)

g = a half turn with W -> -W from z4r_build_phases.py.  All elements are searched, exactly, with the depth first counter of target_symmetry_flip.py / target_symmetry_count.cpp.
test(fl, act, exe) -> (parities left, elements that give the target, how far each kind of field is reached, control: a planted element is found)
Run: python FILE INDEX.json OUT.json EXE [max k_Y]
"""
import json
import sys
import time
from collections import Counter

import a2cubed_lattices as al
import numpy as np
import target_symmetry_flip as ts
import z4r_build_phases as zp
from sixth_susy_parity import solve2


class Rows:
    """Duck type of target_symmetry_flip.Half for torus, count and planted."""

    def __init__(s, fl, act):
        import z4r_rest_action as ra
        fr = fl.fr
        q = np.array([f.charge for f in fl.f], dtype=np.int64)
        sm = np.round(np.array(fr[:3]) * 432).astype(np.int64)
        cyc = ra.cycles(act["image"])
        ln = {len(c) for c in cyc}
        s.note = None
        if not ln <= {1, 2}:
            s.note = f"cycles of length {sorted(ln)}"
            return
        base = order4(fl, q, sm, cyc, act["phase"])
        if base is None:
            s.note = "no element of order 4"
            return
        done, rows = set(), []
        for i, c in enumerate(cyc):
            if i in done:
                continue
            done |= set(c)
            j = c[1] if len(c) == 2 else -1
            rows.append((i, j, None, q[list(c)].sum(0)))
        s.rows, s.par = rows, np.array([r[1] >= 0 for r in rows])
        s.b4 = np.array([base[r[0]] for r in rows]) % 4                       # quarter turns; for a pair twice the class
        s.c, s.w, s.S = sm[:2], sm[2:3], {}
        for n, (i, j, *_x) in enumerate(rows):
            l1, l2, t, y = fl.f[i].lab
            assert j < 0 or fl.f[j].lab == fl.f[i].lab
            k = {(0, 1, 1): ("Q", y, 0), (0, -1, -1): ("Q", -y, 1), (0, -1, 0): ("3b", y, 0), (0, 1, 0): ("3b", -y, 1), (0, 0, 0): ("1", abs(y), int(y < 0)), (0, 0, -1): ("2", abs(y), int(y > 0))}.get((l1, l2, t))
            if k is None or (k[0] == "1" and not y):
                continue
            if k[:2] == ("2", 0):                                             # a real doublet cannot be balanced by its conjugate species
                k = ("2", 0, 0)
            s.S.setdefault((k[0], k[1] + 0.), ([], []))[k[2]].append(n)

    def torus(s):
        R = np.array([r[3] for r in s.rows])
        B = al.lattice_basis(np.vstack([R, s.c, s.w])).astype(float)
        pin = np.linalg.pinv(B)
        s.X = np.round(R @ pin).astype(int)
        cw = np.round(np.vstack([s.c, s.w]) @ pin).astype(int)
        assert np.abs(R @ pin - s.X).max() < 1e-4
        out = []
        for k in solve2(cw % 2, cw.shape[1]):
            ker = solve2(np.c_[cw % 2, ((cw @ k) % 4 // 2) % 2], cw.shape[1] + 1)
            out.append((k + 2 * ker[ker[:, -1] == 1][0][:-1]) % 4)
        return np.array(out)


def order4(fl, q, sm, cyc, ph):
    """Quarter turns of g x (one torus element that commutes with colour and weak) with g^4 = 1 on the singles, and twice the class of the pairs; None if there is none."""
    from z4r_rest_action import M, solve64
    ln = np.array([len(c) for c in cyc])
    cs = np.array([q[list(c)].sum(0) for c in cyc])
    B = al.lattice_basis(np.vstack([cs, sm]))
    pin = np.linalg.pinv(B.astype(float))
    c, s = np.round(cs @ pin).astype(np.int64), np.round(sm @ pin).astype(np.int64)
    e = [9 * M * sum(ph[j] for j in cy) for cy in cyc]
    assert all(x.denominator == 1 for x in e), "phases finer than 1/64"
    a = np.array([int(x) % M for x in e], np.int64)
    # singles: a + c.v = 0 mod 16;  pairs: twice the class whole in quarters: a + c.v = 0 mod 16
    sol = solve64(np.vstack([4 * c, s]), np.concatenate([-4 * a, np.zeros(len(s), np.int64)]))
    if sol is None:
        return None
    t = (a + c @ sol[0]) % M
    assert not (t % 16).any() and set(ln) <= {1, 2}
    return t // 16 % 4


def target(S):
    return {k: ts.TARGET[k] for k in S if k in ts.TARGET}


def test(fl, act, exe, seed=1):
    h = Rows(fl, act)
    if h.note:
        return {"note": h.note}
    if any(k == ("2", 0.) for k in h.S):
        real = True
    else:
        real = False
    miss = [k for k in ts.TARGET if k not in h.S]
    if miss:
        return {"note": f"missing {miss}"}
    if real:                                                                  # weak doublets without hypercharge pair among themselves: left out of the count, looked at apart
        h.S.pop(("2", 0.))
    z, good, reach = ts.count(h, exe)
    rng = np.random.default_rng(seed)
    p = None
    for _ in range(5):
        p = ts.planted(h, rng)
        if p:
            break
    return {"parities": z, "good": good, "reach": reach, "planted found": bool(ts.count(h, exe, p)[1]) if p else None, "exchanged pairs": int(h.par.sum())}


def loose(fl, act, exe):
    """The same with x pairs of d type and y pairs of doublets of class (0, 0) (negative: (2, 2)) that wait for the mass in K; the Higgs pair is one of the y.
    core = asking only Q, u, e, d and doublets (charged states with other hypercharges ignored: they may be confined by a hidden group); all = every charged kind.  {"x y": elements}"""
    h = Rows(fl, act)
    if h.note or any(k not in h.S for k in ts.TARGET):
        return None
    h.S.pop(("2", 0.), None)
    full, core, out, far = h.S, {k: v for k, v in h.S.items() if k in ts.TARGET}, {"core": {}, "all": {}}, Counter()
    for x in range(-3, 4):
        for y in range(-4, 5):
            t = ts.TARGET | {("3b", 2.): (x, 3, -x, 0), ("2", 3.): (y, 3, -y, 0)}
            h.S = core
            _, good, reach = ts.count(h, exe, t)
            for r in reach:
                k, v = r.split(": ")
                far[k] = max(far[k], int(v))
            if good:
                out["core"][f"{x} {y}"] = good
                h.S = full
                n = ts.count(h, exe, t)[1]
                if n:
                    out["all"][f"{x} {y}"] = n
    return out | {"reach": dict(far)}


def main(src, path, exe, kmax="3.7"):
    zp.lats()
    out, seen, tot = [], set(), Counter()
    for n, r in enumerate(json.load(open(src))["rows"]):
        for x in r["sm"]:
            for s in x.get("sol", []):
                if s["free"] or s["kY"] / x["levels"][1] > float(kmax):
                    continue
                fl = zp.load(r, x["c"], x["w"], s["Y"])
                sig = (r["algebra"], s["kY"], tuple(sorted(Counter((f.n, f.lab, tuple(f.r)) for f in fl.f).items(), key=str)))
                if sig in seen:
                    tot["same spectrum by sector"] += 1
                    continue
                seen.add(sig)
                t0 = time.time()
                try:
                    acts, m = zp.actions(fl, r["case"], np.array(r["h"]) / 144, want=("1++-", "1+-+"))
                except AssertionError as e:                                    # the massless fields do not generate the lattice of the lift
                    acts, m = [], f"no lift: {e}"
                res = [{"kind": a["kind"], "with left lattice": a["with left lattice"], "cubic": a["cubic"], "violations": a["cubic violations"], "control": a["control W + 1/2: violations"]} | test(fl, a, exe) | {"loose": loose(fl, a, exe)} for a in acts]
                cont = Counter(f.lab for f in fl.f)
                rec = {"row": n, "case": r["case"], "h": r["h"], "c": x["c"], "w": x["w"], "Y": s["Y"], "kY": s["kY"], "levels": x["levels"], "algebra": r["algebra"], "fields": len(fl.f), "half turns": m, "tests": res,
                       "content": sorted((str(k), v) for k, v in cont.items() if k[0] in (0,) and k[1] in (0, 1, -1) and k[2] <= 0)}
                out.append(rec)
                tot["looked at"] += 1
                tot["good"] += any(t.get("good") for t in res)
                print(n, r["case"], r["algebra"], "k_Y", s["kY"], x["levels"], "half turns", m, [(t["kind"], t["cubic"], t["violations"], t.get("note"), t.get("parities"), t.get("good"), t.get("planted found"), t.get("loose")) for t in res], round(time.time() - t0), "s", flush=True)
                json.dump(out, open(path, "w"), default=str)
    print(dict(tot))


if __name__ == "__main__":
    main(*sys.argv[1:])
