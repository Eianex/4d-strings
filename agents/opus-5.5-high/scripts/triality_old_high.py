# ruff: noqa: E501
"""High orders of a few entries (triality-old): first the invariant fields that can appear at all in a term with at most K vevs (linear programme on charges and r_B),
then the exact enumeration with those fields only. Default: the masses of the Q pairs, the entries that content 47 lacks up to eight vevs.
Run: python FILE ROW CLASSES.json CLASS K OUT.json [FIELD.FIELD ...]   entries as names joined by +, e.g. 26.0+90.0
"""

import json
import sys

import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import numpy as np
import triality_old_ceiling as tl
import triality_old_classes as tc
import triality_old_terms as tt
from scipy.optimize import linprog


def useful(m, ids, k):
    """Positions in m.vev that some solution uses; [] if there is none. Relaxed: real exponents, of which one must reach 1, so nothing is lost."""
    a, n = np.c_[m.qf[m.vev], m.rf[m.vev]].T, len(m.vev)
    c, r = -sum(m.qf[i] for i in ids), -sum(m.rf[i] for i in ids) - 1
    out = []
    for j in range(n):
        o = np.zeros(n)
        o[j] = -1
        z = linprog(o, A_eq=a[:-3], b_eq=c, A_ub=np.vstack([a[-3:], np.ones(n)]), b_ub=np.r_[r, k], bounds=(0, None), method="highs")
        if z.status:
            return []
        if z.fun < -1 + 1e-6:
            out.append(j)
    return out


def least(m, ids):
    a, n = np.c_[m.qf[m.vev], m.rf[m.vev]].T, len(m.vev)
    z = linprog(np.ones(n), A_eq=a[:-3], b_eq=-sum(m.qf[i] for i in ids), A_ub=a[-3:], b_ub=-sum(m.rf[i] for i in ids) - 1, bounds=(0, None), method="highs")
    return None if z.status else round(float(z.fun), 3)


def main(row, path, c, k, out, *which):
    tc.watch()
    m, k = tc.model(row), int(k)
    m.symmetry([(np.array(tl.representatives(path)[int(c)][0], dtype=object), 3)])
    full, idx, res = list(m.vev), {m.name(i): i for i in range(len(m.g.comp))}, []
    for e in [tuple(idx[x] for x in w.split("+")) for w in which] or list(tt.entries(m, ps.Q)):
        m.vev = full
        low, u = least(m, e), useful(m, e, k)
        x = []
        print([m.name(i) for i in e], "from", low, "fields", len(u), flush=True)
        if u:
            m.vev = [full[j] for j in u]
            x = tt.Terms(m, k)(e, k)
        names = [[o, [m.name(m.vev[i]) for i in range(len(u)) if s >> i & 1]] for o, s in x]
        res.append({"entry": [m.name(i) for i in e], "charges allow from": low, "fields that can appear": len(u), "terms": names})
        print("content", row, "class", c, [m.name(i) for i in e], "charges and r_B alone allow from", low, "| fields", len(u), "of", len(full), "| minimal terms up to", k, ":", len(names), names[:4], round(cm.memory()), "MB", flush=True)
    json.dump({"row": row, "class": int(c), "K": k, "entries": res}, open(out, "w", encoding="utf8", newline="\n"), separators=(",", ":"))


if __name__ == "__main__":
    main(*sys.argv[1:])
