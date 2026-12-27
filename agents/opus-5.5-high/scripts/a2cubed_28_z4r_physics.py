# ruff: noqa: E501
r"""Masses, Yukawas, forces and proton in solved Z4^R vacua of content 28 (task a2cubed-28-z4r).

Uses the term table of a2cubed-28-joint (a2cubed_28_joint_table.py, KM = 8, KF = 7 or more) and its programs for forces and proton, after
removing every entry whose phases do not add up to that of W. Pairs of total phase 0 (the light 5 + 5bar and the Higgs pairs)
get their mass from the breaking of the R symmetry: random entries of size m_R, scanned together with m_S = m_R.
Mass terms reach 8 vevs: the charged pair and the weak triplet, whose lowest orders are 10 or more, are massless here.
Run: python FILE TABLE.pkl TERMS.pkl VACUA.json OUT.json [DRAWS] [MAX] | ideal TABLE.pkl TERMS.pkl OUT.json
"""

import json
import pickle
import sys

import a2cubed_28_joint as jt
import a2cubed_28_joint_table as tb
import a2cubed_vacua as av
import numpy as np


class Physics:
    def __init__(self, table, terms):
        J = self.J = jt.Joint(table)
        t = pickle.load(open(terms, "rb"))
        z, E = t["phase"], t["E"]
        e = av.Parity(3, 1)
        self.ids = list(e.ids)
        assert sorted(self.ids) == sorted([*t["n0"], *t["n2"]])
        # the numbering of the table is that of the momenta file: compare charges
        import a2cubed_28_challenge_rules as cr

        sp = cr.Spectrum()
        assert all((np.array(e.m.q[i]) == sp.q[i]).all() for i in range(len(sp.q)))
        L = tb.legs(e, J.d["km"], 6)
        keep = np.ones(len(J.pos), bool)
        self.soft = {}
        ph = np.array([int(z[i]) for i in self.ids] + [0])
        vev = ph[J.pos].sum(1)
        for k, name in enumerate(J.names):
            on = J.d["ten"] == k
            if name in ("W", "dW"):
                f = ph[J.d["ent"][on]] if name == "dW" else 0
            else:
                g = np.array(np.meshgrid(*[[int(z[i]) for i in x] for x in L[name][0]], indexing="ij")).sum(0)
                assert g.shape == J.d["shape"][name]
                f = g.ravel()[J.d["ent"][on]]
                if name in ("M", "mH", "mE", "mL", "mo"):
                    self.soft[name] = g % E == 0
            keep[on] = (f + vev[on] - E // 2) % E == 0
        print("terms kept", int(keep.sum()), "of", len(keep), {n: int(s.sum()) for n, s in self.soft.items()})
        self.keep, self.legs = keep, L

    def tensors(self, v, seed):
        J = self.J
        J.draw(np.random.default_rng(seed))
        a = np.abs(v) > 1e-12
        act = J.active(a)
        return J.tensors(act[self.keep[act]], np.append(np.where(a, v, 0), 1))

    def evaluate(self, v, seed, scales=(1e4, 1e7, 1e10, 1e11, 1e12)):
        J = self.J
        x = self.tensors(v, seed)
        rng = np.random.default_rng(10**6 + seed)
        sv = lambda m: np.sort(np.linalg.svd(m, compute_uv=False)) * jt.MS  # noqa: E731
        out = {"susy masses (GeV)": {k: sv(x[k]).tolist() for k in ("M", "mo", "mE", "mL", "mH")}, "six": float(abs(x["six"][0, 0]) * jt.MS), "W3": float(abs(x["W3"][0, 0]) * jt.MS)}
        rows = []
        for ms in scales:
            y = dict(x)
            for n, s in self.soft.items():
                y[n] = x[n] + s * ms / jt.MS * rng.uniform(0.5, 1.5, s.shape) * np.exp(2j * np.pi * rng.random(s.shape))
            r = J.physics(y)
            p5, p6 = jt.proton(r["z"], ms)
            k = int(np.argmin(np.abs(np.log(jt.FMS) - np.log(ms))))
            rows.append({"m_S": ms, "dim5": p5, "dim6": p6, "forces": float(r["forces"][k]), "mu": r["mu"] * jt.MS, "top weight": r["top weight"],
                         "light triplet": float(np.sort(r["d"])[0] * jt.MS), **{q: np.array(r[q]).tolist() for q in ("yu", "yd", "ye")}})
        out["by scale"] = rows
        # couplings of the massless triplet pair to light quarks and leptons, R exact: |A| (QQD), |Ap| (u e D), |B| (Q L d), |Bp| (u d d)
        u, s, vh = np.linalg.svd(x["M"])
        dn, dm = u[:, -1].conj(), vh[-1].conj()
        out["light triplet couplings"] = {"QQD": float(np.linalg.norm(x["A"] @ dn)), "ueD": float(np.linalg.norm(x["Ap"] @ dn)),
                                          "QLd": float(np.linalg.norm(x["B"] @ dm)), "udd": float(np.linalg.norm(x["Bp"] @ dm))}
        return out


def expand(P, M_n0, y):
    n = len(M_n0)
    a = np.array(y[:n]) + 1j * np.array(y[n:])
    v = np.zeros(len(P.ids), complex)
    for i, x in zip(M_n0, a, strict=True):
        v[P.ids.index(i)] = x
    return v


def show(o):
    m = o["susy masses (GeV)"]
    f = lambda x: " ".join(f"{z:.0e}" for z in x)  # noqa: E731
    print("   M", f(m["M"]), "| mo", f(m["mo"]), "| mE", f(m["mE"]), "| mL", f(m["mL"]), "| mH", f(m["mH"]), "| six", f"{o['six']:.0e}", "W3", f"{o['W3']:.0e}")
    print("   light triplet", {k: f"{z:.1e}" for k, z in o["light triplet couplings"].items()})
    for r in o["by scale"]:
        print("   m_S", f"{r['m_S']:.0e}", "forces", round(r["forces"], 1), "dim5", round(r["dim5"], 1), "dim6", round(r["dim6"], 1), "mu", f"{r['mu']:.0e}", "top", round(r["top weight"], 2),
              "yu", f(r["yu"]), "yd", f(r["yd"]), "ye", f(r["ye"]))


def main(table, terms, vac, out, draws=2, most=6):
    P = Physics(table, terms)
    d = json.load(open(vac))
    good = [r for r in d["rows"] if "chain" in r and r["chain"][-1]["V"] < 1e-30 and r["chain"][-1]["k"] == d["k"][1]]
    good.sort(key=lambda r: r["chain"][-1]["max"])
    res = []
    for r in good[: int(most)]:
        c = r["chain"][-1]
        v = expand(P, d["n0"], c["y"])
        print("draw", r["draw"], "k", c["k"], f"V {c['V']:.0e}", "on", c["on"], "max", c["max"], flush=True)
        o = [P.evaluate(v, s) for s in range(int(draws))]
        show(o[0])
        res.append({"draw": r["draw"], "k": c["k"], "V": c["V"], "max": c["max"], "evaluations": o})
    json.dump(res, open(out, "w"))


def ideal(table, terms, out, draws=12, least=0.02):
    """Best imaginable case: every vev of the set on, at random D-flat points, F ignored. Not a vacuum."""
    P = Physics(table, terms)
    t = pickle.load(open(terms, "rb"))
    on = [P.ids.index(i) for i in t["n0"]]
    q, xi = P.J.d["Dq"][on], -P.J.d["Dt"]
    rng, res = np.random.default_rng(3), []
    from scipy.optimize import linprog

    n = len(on)
    # least largest |v|^2 with every |v| >= least
    r = linprog(np.r_[np.zeros(n), 1], A_ub=np.hstack([np.eye(n), -np.ones((n, 1))]), b_ub=np.zeros(n), A_eq=np.hstack([q.T, np.zeros((q.shape[1], 1))]), b_eq=xi,
                bounds=[(float(least) ** 2, None)] * n + [(0, None)], method="highs")
    top = float(r.x[-1])
    print("least possible largest |v|", round(top**0.5, 3))
    for s in range(int(draws)):
        y = np.zeros(n)
        for w in rng.dirichlet(np.ones(6)):
            z = linprog(-rng.exponential(size=n), A_eq=q.T, b_eq=xi, bounds=(float(least) ** 2, 1.5 * top), method="highs")
            y += w * z.x
        v = np.zeros(len(P.ids), complex)
        v[on] = np.sqrt(y) * np.exp(2j * np.pi * rng.random(n))
        o = P.evaluate(v, s)
        res.append(o)
        if s < 2:
            show(o)
    med = lambda f: float(np.median([f(o) for o in res]))  # noqa: E731
    print("medians: light triplet", {k: f"{med(lambda o, k=k: o['light triplet couplings'][k]):.1e}" for k in ("QQD", "ueD", "QLd", "udd")})
    for i, r in enumerate(res[0]["by scale"]):
        g = lambda k, i=i: float(np.median([o["by scale"][i][k] for o in res]))  # noqa: E731
        print("  m_S = m_R", f"{r['m_S']:.0e}", {k: round(g(k), 2) for k in ("forces", "dim5", "dim6", "top weight")}, "best dim6", round(min(o["by scale"][i]["dim6"] for o in res), 1), "best forces", round(min(o["by scale"][i]["forces"] for o in res), 1))
    json.dump(res, open(out, "w"))


if __name__ == "__main__":
    ideal(*sys.argv[2:]) if sys.argv[1] == "ideal" else main(*sys.argv[1:])
