# ruff: noqa: B023, E501, E741
r"""The count of z4r_e16b_all.py (sister thread, origin/opus-5.5-high/local-z4r-e16b @ 5fdf7211) with the exact zeros of W at degree 3 and 4 removed.

Needs the scripts of that commit on PYTHONPATH (they are not in the model branch). Nothing of them is changed on disk: the class Terms drops the monomials
X S^2 and X S^3 whose exact coefficient is zero, and the any-order term search only returns terms with at least four vevs (all terms with fewer vevs come
from the table, where the zeros are already removed). Terms with four or more vevs stay generic.
Mode two (a hypothesis, not a result): every term with four or more twist fields is dropped as well, the most favourable case for F = 0.
table   the terms X S^2 and X S^3 of every clean gamma with their exact coefficients
count   python FILE count PHASES.pkl GAMMAS.pkl INDEX COUPLINGS.json ENUM OUT.pkl [SECONDS] [EXCESS] [exact|generic|two] [ZEROS.json of e16b_couplings_zeros.py, K = 10] [TOP]
"""

import inspect
import json
import pickle
import sys
from collections import Counter

import z4r_e16b_all as za
import z4r_e16b_count as zc
import z4r_e16b_sets as zs


def couplings(path):
    d = json.load(open(path))
    lam = {tuple(t): v for t, v in d["lambda"]}
    c3 = {tuple(t): complex(a, b) for t, a, b in d["C3"]}
    return c3, lam


def value(c3, lam, x, S, m):
    """Exact coefficient of X prod S[m], or None if the degree is above 4. A monomial that the rules of higher_couplings do not allow is 0."""
    t = tuple(sorted([x, *(S[p] for p in m)]))
    if len(t) == 3:
        return abs(c3.get(t, 0.0))
    if len(t) == 4:
        return abs(lam.get(t, 0.0))
    return None


class Exact(zc.Terms):
    c3 = lam = None
    dropped = None
    zeros = frozenset()                                        # (X, sorted vevs) that vanish by the picture rule, any degree
    two = False                                                # drop every term with four or more twist fields (hypothesis, not a result)

    def equations(self, S, X, K):
        eq = super().equations(S, X, K)
        self.dropped, self.kept = [], []
        high = 0
        for x, v in eq.items():
            for k in [k for k in v if k > 3]:
                good = [m for m in v[k] if (x, tuple(sorted(S[p] for p in m))) not in self.zeros
                        and not (self.two and self.fl.f[x].n[0] % 2 + sum(self.fl.f[S[p]].n[0] % 2 for p in m) > 2)]
                high += len(v[k]) - len(good)
                if good:
                    v[k] = good
                else:
                    del v[k]
        print("  zeros by the picture rule removed from the table (four or more vevs):", high, flush=True)
        for x, v in eq.items():
            for k in (2, 3):
                good = []
                for m in v.get(k, []):
                    z = value(self.c3, self.lam, x, S, m)
                    (good if z > 1e-5 else self.dropped).append(m if z > 1e-5 else (x, tuple(S[p] for p in m)))
                    if z > 1e-5:
                        self.kept.append((x, tuple(S[p] for p in m), z))
                if good:
                    v[k] = good
                else:
                    v.pop(k, None)
        print("  exact zeros removed from the table:", len(self.dropped), "| terms of 2 and 3 vevs kept:", len(self.kept), flush=True)
        return eq


def patched_allorders(low=4, two=False):
    """two: only terms with exactly two twist fields (X included) beyond the table, as if every term with four or more vanished."""
    src = inspect.getsource(zs.AllOrders)
    old = "[*t, 2], [*t, self.top]"
    assert src.count(old) == 1
    src = src.replace(old, f"[*t, {low}], [*t, self.top]")
    if two:                                                    # first occurrence: the block of an untwisted X; a twisted X gets exactly one twisted vev
        old = "                lo, hi = [*lo, 2], [*hi, np.inf]\n"
        assert src.count(old) == 2
        i = src.index(old)
        src = (src[:i] + "                lo, hi = [*lo, 2], [*hi, 2]\n            else:\n                rows.append(np.array([twist]))\n"
               "                lo, hi = [*lo, 1], [*hi, 1]\n" + src[i + len(old):])
    ns = dict(vars(zs))
    exec(src, ns)
    return ns["AllOrders"]


def table(phases, gam, coup, out):
    from z4r_e16b_gamma import load

    d, fl, act = load(phases)
    c3, lam = couplings(coup)
    T = zc.Terms(d, fl)
    rec = []
    tw = [f.n[0] % 2 for f in fl.f]
    for gi, g in enumerate(x for x in pickle.load(open(gam, "rb"))["gammas"] if x["class"] == "clean"):
        S, X = g["S"], g["X"]
        eq = T.equations(S, X, 3)
        rows = []
        for x in X:
            for k in (2, 3):
                for m in eq[x].get(k, []):
                    t = tuple(sorted([x, *(S[p] for p in m)]))
                    z = c3.get(t) if k == 2 else lam.get(t)
                    rows.append({"X": x, "vevs": [S[p] for p in m], "twist fields": sum(tw[i] for i in t), "value": None if z is None else [round(complex(z).real, 7), round(complex(z).imag, 7)]})
        n = Counter((len(r["vevs"]), r["twist fields"], "missing" if r["value"] is None else "zero" if abs(complex(*r["value"])) < 1e-5 else "non-zero") for r in rows)
        act_all = sorted({r["X"] for r in rows})
        act_real = sorted({r["X"] for r in rows if r["value"] and abs(complex(*r["value"])) > 1e-5})
        print("gamma", gi, "vevs", len(S), "equations", len(X), "| (vevs in term, twist fields, kind): terms", sorted(n.items()), "| equations with a term of at most 3 vevs:", len(act_all), "with a non-zero one:", len(act_real),
              "lost:", sorted(set(act_all) - set(act_real)), flush=True)
        rec.append({"gamma": gi, "S": S, "X": X, "terms": rows})
    json.dump(rec, open(out, "w"), separators=(",", ":"), default=int)


def count(phases, gam, index, coup, exe, out, seconds="3000", limit="0", mode="exact", zeros="", top="99"):
    if mode == "exact":
        Exact.c3, Exact.lam = couplings(coup)
        za.Terms = Exact
        za.AllOrders = patched_allorders()
    if zeros:                                                  # every term with at most K = 10 vevs is in the table: the any-order search starts at 11
        z = json.load(open(zeros))
        assert z["K"] == 10
        Exact.zeros = frozenset((x, tuple(sorted(m))) for g in z["gammas"] for x, m in g["zeros"])
        za.AllOrders = patched_allorders(11, mode == "two")
    if mode == "two":
        Exact.c3, Exact.lam = couplings(coup)
        Exact.two, za.Terms = True, Exact
    za.main(phases, gam, "clean", index, "10", "0", top, exe, out, seconds, limit)        # top = 10: W cut at ten vevs, strong condition with the real terms


if __name__ == "__main__":
    {"table": table, "count": count}[sys.argv[1]](*sys.argv[2:])
