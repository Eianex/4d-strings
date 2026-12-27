# ruff: noqa: E501
"""Second method for the candidates of a2cubed_proton_vacuum.py: fields, momenta and rules of a2cubed_rules.py (branch
a2cubed-28, another author) in place of a2cubed_rank_fields.py, and lattice membership in place of phases.

For the set S of vevs: (1) sum |v|^2 q = - sum q over all fields, exact fractions; (2) an operator is allowed if its label
minus that of W is in the lattice spanned by S and by the picture changes. Every choice of fields, light or heavy, of the
six operators is compared with the phases of the kept group.
Run: python FILE CHECK.jsonl VACUA.jsonl [LINE ...]   (a2cubed_definitions.json next to a2cubed_rules.py)
"""

import itertools
import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr

import a2cubed_proton_sym as ps
import a2cubed_proton_vacuum as pv
import a2cubed_rank_fields as rf
import a2cubed_rules as ru
import numpy as np


def main(check, vacua, *lines):
    known = ps.rows(check)
    todo = [json.loads(x) for x in open(vacua, encoding="utf8")]
    for k, r in enumerate(todo):
        if (lines and str(k) not in lines) or "set" not in r:
            continue
        row = r["row"]
        o, t, _ = known[row]
        _, _, mod, fr = next(ru.cm.models(ru.DATA / "a2cubed_definitions.json", row, (o,), (t,), (0,)))
        fl = ru.Fields(row, mod, fr)
        f = rf.load(ru.DATA / "a2cubed_definitions.json", row, o, t)
        g = ps.Group(f)
        # the same fields in both lists: sector, H-momentum, P_R (even part), charge of the state
        where = defaultdict(list)
        for i, x in enumerate(fl.f):
            where[x.n, tuple((-x.r).tolist()), x.charge].append(i)
        used, mine = Counter(), {}
        for c, (i, h) in enumerate(g.comp):
            m = f.mult[i]
            key = m["g"], tuple(m["rB"]), tuple(int(v) for v in m["high"][h])
            mine[c] = where[key][used[key]]
            used[key] += 1
        n_fields = len(fl.f), sum(f.mult[i]["dim"] // f.mult[i]["hdim"] for i, _ in g.comp)
        lab = [[*x.charge, *x.n, *x.r.tolist(), *x.pr.tolist()] for x in fl.f]
        at = {c: j for j, c in enumerate(g.comp)}
        s = [mine[at[tuple(c)]] for c in r["set"]]
        total = np.sum([np.array(x.charge, dtype=object) for x in fl.f], 0)
        flat = None
        if r["exact D-flat"]:
            v = [Fr(x) for x in r["|v|^2"]]
            flat = all(sum(a * fl.f[i].charge[j] for a, i in zip(v, s, strict=True)) == -total[j] for j in range(22))
        rel = [[0] * 22 + [6, 0] + [0] * 9, [0] * 22 + [0, 3] + [0] * 9]
        for i, sr in enumerate(fl.s):
            rel += [[0] * 24 + [6 * (j == i) for j in range(3)] + (-a).tolist() for a in sr[0]]
        w = [0] * 24 + [6, 6, 6] + [0] * 6
        a, b, wk = f.sm
        roots = [[*map(int, x), *[0] * 11] for x in (a, b, wk)]  # operators are compared up to colour and weak weights
        base = ps.echelon([lab[i] for i in s] + rel + roots)
        gens = pv.kept(g, [g.s.index(at[tuple(c)]) for c in r["set"]])
        x, pw, _, md = g.phases(gens)
        ops = {"udd": (ps.U, ps.D, ps.D), "QLd": (ps.Q, ps.L, ps.D), "LLe": (ps.L, ps.L, ps.E), "LHu": (ps.L, ps.HU),
               "QQQL": (ps.Q, ps.Q, ps.Q, ps.L), "uude": (ps.U, ps.U, ps.D, ps.E), "Q u Hu": (ps.Q, ps.U, ps.HU),
               "Q d L": (ps.Q, ps.D, ps.L), "D d": (ps.bar(ps.D), ps.D)}
        out = {}
        for name, ty in ops.items():
            tab, memo = Counter(), {}
            for c in itertools.product(*({x[i]: i for i in g.set[z]}.values() for z in ty)):  # one field of each phase
                p = all(sum(x[i][q] for i in c) % n == pw[q] for q, n in enumerate(md))
                v = np.sum([np.array(lab[mine[i]], dtype=object) for i in c], 0) - np.array(w, dtype=object)
                tab[p, member(base, v)] += 1
            for c in itertools.islice(itertools.product(*(g.set[z] for z in ty)), 0, None, 37):  # and a sample of all
                p = all(sum(x[i][q] for i in c) % n == pw[q] for q, n in enumerate(md))
                v = tuple(sum(z) - y for z, y in zip(zip(*(lab[mine[i]] for i in c), strict=True), w, strict=True))
                if v not in memo:
                    memo[v] = member(base, v)
                tab[p, memo[v]] += 1
            out[name] = {"both allow": tab[True, True], "both forbid": tab[False, False], "differ": tab[True, False] + tab[False, True]}
        print(json.dumps({"row": row, "line": k, "grade": r["grade"], "fields": n_fields, "D = 0 exact": flat, "operators": out}),
              round(ru.cm.memory()), "MB", flush=True)


def member(basis, v):
    try:
        ps.coords(basis, v)
    except AssertionError:
        return False
    return True


if __name__ == "__main__":
    main(*sys.argv[1:])
