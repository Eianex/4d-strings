# ruff: noqa: E501
"""Integer programmes over all sets of vevs for the predictions of mu-nogo: H_u of the cubic top protected by one covector, D = 0,
masses of all pairs and rank-3 up, down and lepton matrices allowed by charges.

Variants: `all` (H-momentum part n free), `n0` (n = 0), `neutral` (n = 0 and every vev neutral), `shallow` (n = 0 and the lepton-side
determinants at depth zero). For a solution the depth rule is checked. Needs a2cubed_51_cone.py (branch local-a2cubed-51) on the path.
Run: python FILE DEFINITIONS CHECK.jsonl|KEYS CONTENT OUT.jsonl SECONDS [variants [H_d,...]]
"""

import json
import sys
import time

import a2cubed_51_cone as co
import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_rank_fields as rf
import a2cubed_rank_tests as rt
import mu_nogo_identity as mi
import numpy as np


def model(defs, check, name):
    if check == "KEYS":
        ms = json.load(open(defs, encoding="utf8"))["models"]
        row = next(i for i, m in enumerate(ms) if m["key"] == name)
        o, t = ms[row]["engine (order of planes, torsion)"]
    else:
        row = int(name)
        o, t = ps.rows(check)[row][:2]
    f = rf.load(defs, row, o, t)
    for m in f.mult:
        m["type"] = m["types"][0]
    g = ps.Group(f)
    co.load = lambda _: (f, g)
    m = co.Model(name)
    if any(len(set(x["types"])) > 1 for x in f.mult):  # hypercharge inside a hidden group (content 5): types by component
        m.cubic_up = lambda: by_component(f, m)
    return m, f, g


def by_component(f, m):
    """[(Q, u, H_u)] of the cubic top couplings when the components of one multiplet have different types."""
    st = rt.Study(f)
    st.up()
    at = {tuple(c): i for i, c in enumerate(m.g.comp)}
    return [(at[tuple(st.Q[q])], at[tuple(st.u[u])], at[tuple(st.H[h])]) for h, q, u in np.argwhere(np.abs(st.Y) > 0).tolist()]


class Bound(co.Programme):
    """zero: every vev neutral; flat: names of the determinants whose entries must have depth zero."""

    variant, side = "all", False

    def covector(self, block):
        super().covector(block)
        y = self.ys[-1]
        if self.variant != "all":
            for i in y[-3:]:
                self.u[i] = 0
        if self.variant == "neutral":
            m = self.m
            for k, i in enumerate(m.vev):
                v = np.r_[m.qf[i], m.rf[i]]
                b = np.abs(v).sum()
                self.add([*y, self.s[k]], [*v, b], -np.inf, b)

    def entry(self, ids):
        e = super().entry(ids)
        if self.variant == "shallow" and any(self.m.g.type[i] in (co.L, co.E, co.W3) for i in ids):
            v = np.r_[sum(self.m.qf[i] for i in ids), sum(self.m.rf[i] for i in ids) + 1]
            b = np.abs(v).sum()
            for y in self.ys:
                self.add([*y, e], [*v, -b], -b, np.inf)
        return e


def rule(m, p, h, hd, kappa):
    """m + w against kappa.n + depths, from the numbers of the solution."""
    y = np.array([p.sol[i] for i in p.ys[0]])
    n, w = y[-3:], y[-3:].sum()
    x = m.qf @ y[:-3] + m.rf @ n
    dep = lambda ids: -w - sum(x[i] for i in ids)  # noqa: E731
    out = {k: float(sum(dep(i) for e, i in p.ent[k] if p.sol[e] > 0.5)) for k in ("up", "down", "lepton")}
    out |= {"count " + k: sum(p.sol[e] > 0.5 for e, _ in p.ent[k]) for k in ("up", "down", "lepton")}
    real = 0.0
    for t, ids in m.set.items():
        if t == ps.bar(t) and t != ps.ONE:
            real += mi.coefficient(t) * sum(-w - 2 * x[i] for i in ids) / 2
        elif t[0] == 2:
            real += mi.coefficient(t) * (-w * len(ids) - sum(x[i] for i in ids) - sum(x[i] for i in m.set[ps.bar(t)]))
    left = x[h] + x[hd] + w
    right = float(np.dot(kappa, n)) + out["lepton"] - out["down"] + real
    on = [k for k, i in enumerate(m.vev) if p.sol[p.s[k]] > 0.5]
    t = float(m.tf @ y[:-3])
    return {"m + w": float(left), "rule": right, "octets, triplets, sextets": float(real), **out, "n": n.round(5).tolist(), "vevs": len(on), "vevs with X > 0": sum(x[m.vev[k]] > 1e-7 for k in on),
            "largest X(v)": float(max(x[m.vev[k]] for k in on)), "y.Tr q": t, "y": y.tolist(), "names": [m.name(m.vev[k]) for k in on]}  # fmt: skip


def main(defs, check, name, out, seconds, variants="neutral,shallow,n0,all", hds=""):
    m, f, g = model(defs, check, name)
    kappa = [float(co.np.float64(eval(k))) for k in mi.study(f, g)["kappa"]]  # noqa: S307
    masses = tuple(t for t in m.set if t != ps.ONE and t not in (co.HU,) and ps.bar(t) in m.set and (t in ps.FAM or t == ps.bar(t) or t[0] == 2))
    cub = m.cubic_up()
    ls = co.sets(m, co.L)
    some = [j for j in ls if not hds or m.name(j) in hds.split(",")]
    print("content", name, "neutral", len(m.vev), "charges", m.qf.shape[1], "cubic up", [[m.name(i) for i in c] for c in cub], "masses", masses, flush=True)
    co.Programme = Bound
    for h in sorted({c[2] for c in cub}):
        for v in variants.split(","):
            Bound.variant = v
            for hd in some:
                t0 = time.time()
                s, on, p, _ = co.run(m, h, [h], ls, hd, float(seconds), masses=masses)
                r = {"content": name, "H_u": m.name(h), "H_d": m.name(hd), "variant": v, "status": s, "seconds": round(time.time() - t0, 1)}
                if on is not None:
                    r |= rule(m, p, h, hd, kappa)
                with open(out, "a", encoding="utf8") as fo:
                    fo.write(json.dumps(r, default=lambda z: z.item()) + "\n")
                print(json.dumps({k: z for k, z in r.items() if k not in ("names", "y")}, default=lambda z: z.item()), f"{cm.memory():.0f} MB", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
