"""Filters 4 to 6 of task z3xz6-search for any (h, s, torsion, lift, Y): cubic up and down matrices,
discrete parities, orders of all the pair masses with the exact picture-changing rule.

`register`  makes a model known to the programs of z3xz6-yukawas under a name without '-'.
`cubic`     patterns of Q u H_u and Q d L among multiplets, coefficient from z3xz6_couplings.py,
and the
            smallest ratio of the two largest singular values over the directions of the light
            doublet and
            over the unknown phases.
`parities`  characters of order 2 and 3 as in z3xz6_vacua.py, with every type of extra pair.
`masses`    rank of every pair type by order, inside a set of neutral fields.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE MODELS.jsonl OUT.jsonl [KMAX]
  each line: {"name", "case", "216 h", "216 s", "torsion", "lift", "Y", "co"}
"""

import itertools
import json
import sys
import time
from collections import Counter

import a8_masses as am
import numpy as np
import z3xz6_check_content as ct
import z3xz6_check_orders as zo
import z3xz6_check_spectrum as z
import z3xz6_couplings as cp
import z3xz6_vacua as vc
import z3xz6_yukawas as yk

ROWS, _old = {}, z.stored
z.stored = lambda name: {"row": ROWS[name]} if name in ROWS else _old(name)
KNOWN = {(0, 1, 0, -2), (0, 0, 1, 3), (0, 0, 0, -6)}


def register(r):
    name = r["name"]
    assert "-" not in name
    ROWS[name] = {
        "case": r["case"],
        "216 h": r["216 h"],
        "216 s": r["216 s"],
        "216 delta": None,
        "Y": r["Y"],
        "a, b, w": [(np.array(c) / 2).tolist() for c in r["co"]],
    }
    ct.CHOICE[name] = r["torsion"], r["lift"]
    return f"{name}-{r['torsion']}-{r['lift']}"


def is_fractional(w):
    """6Y label w = (l1, l2, 2T, 6Y), Q = (0, 1, 1, 1): colour singlets with fractional charge?"""
    return (w[3] - 3 * w[2] - 2 * (w[0] - w[1])) % 6 != 0


def types(m):
    """{name: (rows, columns)} of all the pair types besides D d, Hu L, E e."""
    out = {}
    for w in m.t:
        w = w if m.sg == 1 else (w[1], w[0], w[2], -w[3])
        if min(w[:3]) < 0 or w[:4] == (0, 0, 0, 0):
            continue
        b = ct.bar(w)
        if w in KNOWN or b in KNOWN or w < b:
            continue
        lo = tuple(-a for a in w)
        a, c = m.ids(*w), m.ids(*lo)
        if a and c:
            name = "D0" if w == (0, 0, 1, 0) else "W3" if w == (0, 0, 2, 0) else str(w)
            out[name] = a, c
    return out


vc.fractional = types


class Characters(vc.Characters):
    def test(self, chi, n):
        """As in the parent, for any pair types; light Q, u from their own blocks."""
        light, x, w = self.light(chi, n)
        lack = {t: sum(a.values()) for t, (a, _) in light.items()}
        if lack["Hu L"] > 1 or any(v for t, v in lack.items() if t != "Hu L"):
            return None
        f = self.flat(self.even(chi, n))
        if f is None or f[1] < 10:
            return None
        g = self.g

        def lt(kind, plus, conj):
            """Phases of the three net fields of a kind: all minus the partners of the
            conjugates."""
            c = Counter(x[plus].tolist())
            c.subtract(Counter(((w - x[conj]) % n).tolist()))
            return +c

        q, u = lt("Q", g["Q"], g["Qb"]), lt("u", g["u"], g["U"])
        d, le, e = (light[t][1] for t in ("D d", "Hu L", "E e"))
        hu = list(light["Hu L"][0]) or [None]
        udd = any(
            (a + b + c - w) % n == 0 and (b != c or d[b] > 1) for a in u for b in d for c in d
        )
        qld = any((a + b + c - w) % n == 0 for a in q for b in le for c in d)
        lle = any(
            (a + b + c - w) % n == 0 and (a != b or le[a] > 1) for a in le for b in le for c in e
        )
        return {
            "n": n,
            "w": w,
            "even": sorted(self.even(chi, n)),
            "udd": udd,
            "QLd": qld,
            "LLe": lle,
            "light Hu": dict(light["Hu L"][0]),
            "Q": dict(q),
            "u": dict(u),
            "d": dict(d),
            "L": dict(le),
            "e": dict(e),
            "hu": hu,
            "phase Hu+": x[g["Hu+"]].tolist(),
        }


def characters(m, mo):
    c = Characters(mo)
    torus, out = vc.sm_torus(c), []
    for p in (2, 3):
        for chis in vc.even_sets(c, p).values():
            for chi in chis:
                y = vc.straighten(c, chi, p, torus)
                r = c.test(*y) if y else None
                if r:
                    out.append(r | {"order": p})
    return out


def tensor(m, names):
    """|C| (units g_st) of the cubic couplings of three types of fields, one weight each."""
    g = m.sets()
    part = [(x.n[0] % 2, cp.odd_part(x.odd)) for x in m.f.f]
    a = np.zeros([len(g[n]) for n in names])
    for i in itertools.product(*map(range, a.shape)):
        f = tuple(g[n][k] for n, k in zip(names, i, strict=True))
        if m.f.allowed(f) and zo.invariant(m.f, f):
            a[i] = cp.coefficient([part[k] for k in f])
    return a


def ratio(a, starts=40):
    """(smallest s2 / s1 over directions c with s1 >= 0.3 g |c|, rank for one doublet at a time,
    largest
    rank). Phases of the couplings are unknown: the minimum is over them too (safe side)."""
    from scipy.optimize import minimize

    on = [k for k in range(a.shape[2]) if a[:, :, k].any()]
    if not on:
        return None
    b = a[:, :, on] * np.sqrt(2)  # units g
    one = [int(np.linalg.matrix_rank(b[:, :, k])) for k in range(len(on))]
    rng, best, big = np.random.default_rng(1), 1.0, 0
    for k in range(len(on)):
        s = np.linalg.svd(b[:, :, k], compute_uv=False)
        if s[0] > 0.3:
            best = min(best, (s[1] if len(s) > 1 else 0.0) / s[0])
    n = len(on)

    def mat(x):
        c = x[:n] / np.linalg.norm(x[:n])
        return np.tensordot(b * np.exp(1j * x[n:].reshape(b.shape)), c, 1)

    for _ in range(starts if best > 1e-9 else 0):

        def f(x):
            s = np.linalg.svd(mat(x), compute_uv=False)
            return s[1] / s[0] + 10 * max(0, 0.3 - s[0])

        x0 = np.r_[rng.normal(size=n), 2 * np.pi * rng.random(b.size)]
        best = min(best, minimize(f, x0, method="Powell", options={"maxiter": 30}).fun)
    for _ in range(20):
        x = np.r_[rng.normal(size=n), 2 * np.pi * rng.random(b.size)]
        big = max(big, int(np.linalg.matrix_rank(mat(x), tol=1e-9)))
    return {
        "doublets with a cubic coupling": on,
        "rank, one doublet": one,
        "largest rank": big,
        "least s2/s1": round(float(best), 4),
        "couplings": int((a > 0).sum()),
        "values (g)": sorted({round(float(v), 4) for v in b[b > 0]}),
    }


def masses(m, ids, kmax, only=None):
    """{type: {needed, rank by order}}; stops at the order that reaches the needed rank."""
    g = m.sets()
    mo = vc.Monomials(m, (kmax + 1) // 2, ids)
    pairs = {n: (g[a], g[b]) for n, (a, b) in vc.TYPES.items()} | types(m)
    out = {}
    for t, (a, b) in pairs.items():
        if only and t not in only:
            continue
        name = {j: ("c", j) for j in b}
        if t == "D0":
            for q in zo.lowering(m.f):
                name |= {j: ("r", i) for i, j in q.items() if i in a and j in b}
                name |= {i: ("r", j) for i, j in q.items() if j in a and i in b}
        need = len(a) // 2 if t == "D0" else min(len(a), len(b))
        if t == "Hu L":
            need -= 1  # one light Higgs pair is wanted
        have, by = set(), {}
        for k in range(1, kmax + 1):
            for i, j in itertools.product(a, b):
                e = ("r", i), name[j]
                if (
                    e[0] != e[1]
                    and e not in have
                    and any(vc.present(mo, (i, j), x) for x in mo.find((i, j), k).tolist())
                ):
                    have.add(e)
            by[k] = am.matching(have) if have else 0
            if by[k] >= need:
                break
        out[t] = {"needed": need, "rank by order": by, "order": k if by[k] >= need else None}
    return out


def flavour(m, mo, rec=None, kmax=4):
    """Lowest order of Q d L for the Q's that have a cubic top."""
    a, g = tensor(m, ("Q", "u", "Hu-")), m.sets()
    qs = [i for i in range(len(g["Q"])) if a[i].any()]
    out = {}
    for i in qs:
        for k in range(kmax + 1):
            if any(
                vc.present(mo, (g["Q"][i], d, h), x)
                for d in g["d"]
                for h in g["L-"]
                for x in mo.find((g["Q"][i], d, h), k).tolist()
            ):
                out[i] = k
                break
    return a, out


def load(r):
    """Model with exact rules; the colour frame is turned (3 <-> 3bar) if Q is not a (0, 1)."""
    m = yk.Model(register(r))
    if abs(len(m.t.get((0, 1, 1, 1), [])) - len(m.t.get((1, 0, 1, -1), []))) != 3:
        r["co"] = [r["co"][1], r["co"][0], r["co"][2]]
        m = yk.Model(register(r))
    g = m.sets()
    net = [len(g[a]) - len(g[b]) for a, b in (("Q", "Qb"), ("u", "U"), ("d", "D"), ("e", "E"))]
    assert [*net, len(g["L-"]) - len(g["Hu+"])] == [3] * 5, net
    return m


def study(r, kmax=7):
    t0, m = time.time(), load(r)
    g = m.sets()
    out = {k: r[k] for k in r if k not in ("Y", "co", "216 h", "216 s")}
    pairs = {"D d": "D", "Hu L": "Hu+", "E e": "E"}
    n = {t: len(g[a]) for t, a in pairs.items()} | {
        t: len(a) // 2 if t == "D0" else len(a) for t, (a, _) in types(m).items()
    }
    out["pairs"] = n
    out["extras"] = sum(n.values()) - 1
    frac = [
        t
        for t in n
        if t == "D0"
        or t[0] == "("
        and is_fractional(json.loads(t.replace("(", "[").replace(")", "]")))
    ]
    out["fractional"] = {t: n[t] for t in frac}
    out["neutral fields"] = len(m.s)
    mo = vc.Monomials(m, 2)
    a, bottom = flavour(m, mo)
    out["up"] = ratio(a)
    out["down"] = ratio(tensor(m, ("Q", "d", "L-")))
    out["cubic"] = {
        n: int((tensor(m, x) > 0).sum())
        for n, x in (("udd", ("u1", "d2", "d")), ("LLe", ("L+", "L-", "e")))
    }
    out["order of Q d L for the Q with a cubic top"] = bottom
    print(r["name"], json.dumps(out), round(time.time() - t0), "s", flush=True)
    if out["up"] is None or out["up"]["least s2/s1"] > 0.05:
        out["fails"] = "4: " + ("no cubic top" if out["up"] is None else "charm too heavy")
        return out
    par = characters(m, vc.Monomials(m, 1))
    good = [p for p in par if not p["udd"] or not (p["QLd"] or p["LLe"])]
    both = [p for p in good if not (p["udd"] or p["QLd"] or p["LLe"])]
    out["characters"] = {
        "flat, masses by phase": len(par),
        "no udd": sum(not p["udd"] for p in par),
        "no QLd, LLe": sum(not (p["QLd"] or p["LLe"]) for p in par),
        "both": len(both),
        "orders of both": Counter(p["order"] for p in both),
    }
    print(r["name"], out["characters"], round(time.time() - t0), "s", flush=True)
    out["masses, all neutral"] = masses(m, m.s, min(kmax, 6))
    res = []
    top = np.argwhere(a > 0)
    for p in both or good:
        ids = [int(m.s[i]) for i in p["even"]]
        x = masses(m, ids, kmax)
        # is a cubic top compatible with the light H_u of this parity?
        ph = p["phase Hu+"]
        ok = {int(k) for _, _, k in top if p["hu"] == [None] or ph[k] in p["hu"]}
        res.append(
            {
                "n": p["n"],
                "order": p["order"],
                "even fields": len(ids),
                "udd": p["udd"],
                "QLd": p["QLd"],
                "LLe": p["LLe"],
                "light Hu": p["light Hu"],
                "H_u with cubic top": sorted(ok),
                "masses": {t: v["order"] for t, v in x.items()},
                "ranks": {t: v for t, v in x.items() if v["order"] is None},
            }
        )
        print("  ", json.dumps(res[-1]), round(time.time() - t0), "s", flush=True)
    out["parities"] = res
    if not good:
        out["fails"] = "5: no parity"
    return out


def main(path, out, kmax=7):
    for line in open(path, encoding="utf8"):
        r = json.loads(line)
        x = study(r, int(kmax))
        with open(out, "a", encoding="utf8") as f:
            f.write(json.dumps(x) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
