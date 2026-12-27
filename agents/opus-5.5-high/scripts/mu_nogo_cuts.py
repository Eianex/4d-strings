# ruff: noqa: E501
"""Protected H_u, rank-3 Yukawas and every pair massive at once? Integer programme with exact cuts (mu-nogo).

Each solution of the programme of mu_nogo_program.py is enlarged to a maximal protected set S. An entry without any product of vevs of S
(charges, and with `momentum` the H-momentum rule m_i >= 0) has a covector (y', n') with X' >= 0 on S and X' + w' > 0 on the entry. So the
entry needs a vev with X'(v) < 0: a cut that holds for all sets. `impossible` = no set of vevs at all, for that H_u and H_d (floating
point tolerance, sets that break every charge, X(v) not in (-1e-4, 0), one component of each multiplet, one covector). Products with real coefficients: whole numbers are tested at the end only.
Run: python FILE DEFINITIONS CHECK|KEYS CONTENT OUT.jsonl SECONDS_PER_SOLVE ROUNDS charge|momentum [H_d,...|pairs|up]   (any H_d. pairs: masses only; up: up matrix and real types)
"""

import json
import sys
import time

import a2cubed_51_cone as co
import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import mu_nogo_program as mp
import numpy as np
from mu_nogo_sizes import Products, matrix
from scipy.optimize import linprog

POOL, TINY = {}, 1e-4


class Cuts(mp.Bound):
    def __init__(self, *a, **k):
        self.every = []
        super().__init__(*a, **k)

    def entry(self, ids):
        e = super().entry(ids)
        self.every.append((e, tuple(sorted(ids))))
        for need in POOL.get(self.every[-1][1], ()):
            self.cut(e, need)
        return e

    def covector(self, block):
        """Sets that break every charge may be taken maximal: a vev that is off has X < 0 or shares its multiplet with one that is on."""
        super().covector(block)
        m, y, by = self.m, self.ys[-1], {}
        for k, i in enumerate(m.vev):
            by.setdefault(m.g.comp[i][0], []).append(self.s[k])
        for i in m.vev:
            v = np.r_[m.qf[i], m.rf[i]]
            b = np.abs(v).sum() + TINY
            same = by[m.g.comp[i][0]]
            self.add([*y, *same], [*v, *[-b] * len(same)], -np.inf, -TINY)

    def cut(self, e, need):
        self.add([e, *(self.s[k] for k in need)], [1, *[-1] * len(need)], -np.inf, 0)


def farkas(m, on, ids, momentum):
    """Covector on [q, r] that forbids `ids` over the vevs `on`, or None."""
    nq = m.qf.shape[1]
    v = np.c_[m.qf[on], m.rf[on]]
    e = np.r_[sum(m.qf[i] for i in ids), sum(m.rf[i] for i in ids) + 1]
    z = linprog(-e, A_ub=-v, b_ub=np.zeros(len(on)), bounds=[(-1, 1)] * nq + [(0, 1 if momentum else 0)] * 3, method="highs")
    return z.x if z.status == 0 and -z.fun > 1e-6 else None


def deficits(m, g, v, h, hd):
    """Missing ranks with whole numbers and torsion: up, down (with d and Q pairs), lepton (with L and e pairs), real types, sextets."""
    p, st, pairs = Products(m, g, v), lambda t: co.sets(m, t), hd is None
    hus, ls, out = [x for x in st(co.HU) if x != h], [x for x in st(co.L) if x != hd], {}
    for tag, b, hh in () if pairs else (("up", co.U, h), ("down", co.D, hd)):
        bars, qb = set(st(ps.bar(b))), set(st(ps.bar(co.Q)))
        out[tag] = matrix(p, [*st(co.Q), *bars], [*st(b), *qb], lambda x, z, bars=bars, qb=qb, hh=hh: (None if z in qb else (x, z)) if x in bars else ((x, z) if z in qb else (x, z, hh)))
    bars, hs = set(st(ps.bar(co.E))), set(hus)
    if not pairs:
        out["lepton"] = matrix(p, [*ls, *bars], [*st(co.E), *hus], lambda x, z: (None if z in hs else (x, z)) if x in bars else ((x, z) if z in hs else (x, z, hd)))
    for t in m.set:
        if t != ps.ONE and (t == ps.bar(t) or t[0] == 2 or t in (co.D, co.L, co.E, co.U, co.Q)) and ps.bar(t) in m.set:
            a, b = (hus, ls) if t == co.L else (st(ps.bar(t)), st(t))
            out[str(t)] = matrix(p, a, b, lambda x, z: (x, z))
    return {k: [*x[0], x[1]] for k, x in out.items()}, None if pairs else p.least((h, hd))


def missing(d):
    """Zero eigenvalues: Yukawas and pairs together for quarks and leptons, plus the real types and the sextet."""
    if "down" not in d:  # pairs only; one Higgs pair is light
        return sum(n - r for r, n, _ in d.values())
    return sum(n - r for k, (r, n, _) in d.items() if k in ("up", "down", "lepton", "(0, 0, 2, 0)", "(1, 1, 0, 0)", "(2, 0, 0, -2)", "(2, 0, 0, 4)"))


def main(defs, check, name, out, seconds, rounds, rule="momentum", hds=""):
    m, _, g = mp.model(defs, check, name)
    masses = tuple(t for t in m.set if t != ps.ONE and t != co.HU and ps.bar(t) in m.set and (t in ps.FAM or t == ps.bar(t) or t[0] == 2))
    if hds == "up":  # small question: the up matrix (with u and Q pairs) and the real types only
        masses = tuple(t for t in masses if t == ps.bar(t))
    co.Programme, mp.Bound.variant = Cuts, "all" if rule == "momentum" else "n0"
    full = int(np.linalg.matrix_rank(m.qf[m.vev], tol=1e-8))
    ls = co.sets(m, co.L)
    for h in sorted({c[2] for c in m.cubic_up()}):
        for hd in [None] if hds in ("pairs", "up") else [j for j in ls if not hds or m.name(j) in hds.split(",")]:
            for k in range(int(rounds)):
                t0 = time.time()
                s, on, p, _ = co.run(m, h, [h], ls, hd, float(seconds), masses=masses, **(dict(up=hds == "up", down=False, lepton=False) if hd is None else {}))
                r = {"content": name, "H_u": m.name(h), "H_d": hd is not None and m.name(hd), "rule": rule, "round": k, "status": s}
                if on is None:
                    print(json.dumps(r), round(time.time() - t0), "s", len(POOL), f"{cm.memory():.0f} MB", flush=True)
                    break
                y = np.array([p.sol[i] for i in p.ys[0]])
                x = m.qf @ y[:-3] + m.rf @ y[-3:]
                used = {g.comp[i][0] for i in on}
                rank = int(np.linalg.matrix_rank(m.qf[on], tol=1e-8))
                v = list(on)
                if rank == full:
                    for i in m.vev:
                        if g.comp[i][0] not in used and x[i] >= -1e-9:
                            v.append(i)
                            used.add(g.comp[i][0])
                new, bad = 0, 0
                chosen = {ids for e, ids in p.every if p.sol[e] > 0.5}
                for ids in {ids for _, ids in p.every}:
                    c = farkas(m, v, ids, rule == "momentum")
                    if c is None:
                        continue
                    xv = m.qf[m.vev] @ c[:-3] + m.rf[m.vev] @ c[-3:]
                    need = tuple(np.flatnonzero(xv < -1e-9).tolist())
                    bad += ids in chosen
                    if need not in POOL.setdefault(ids, set()):
                        POOL[ids].add(need)
                        new += 1
                d, mu = deficits(m, g, v, h, hd) if k % 3 == 0 or not bad else (None, None)
                r |= {"rank": [rank, full], "set": len(v), "new cuts": new, "chosen entries without product": bad, "mu": mu, "missing": missing(d) if d else None, "ranks": d}
                print(json.dumps(r), round(time.time() - t0), "s", f"{cm.memory():.0f} MB", flush=True)
                with open(out, "a", encoding="utf8") as fo:
                    fo.write(json.dumps(r | {"names": [m.name(i) for i in v], "first": len(on), "y": y.tolist()}) + "\n")
                if not bad or not new or cm.memory() > 220:
                    break


if __name__ == "__main__":
    main(*sys.argv[1:])
