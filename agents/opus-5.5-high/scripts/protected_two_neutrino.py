# ruff: noqa: E501
"""Dirac neutrino coupling L H_u N of the best sets of protected-two (B + L - 2Y is kept: no Majorana mass, three net N).

N, Nbar = neutral components charged under the kept group. Mass matrix N Nbar with real terms up to K vevs ; massless N = its null space, with and without
the directions eaten by charged hidden vectors (the two agree only if F = 0: with F != 0 the eaten ones are not null vectors);
rank of L H_u N by order on the massless lepton doublets, the massless H_u (or H_u asked, if mu exists) and the massless N. Also the lowest order without any projection.
Run: python FILE DEFS.json a2cubed_wide.json protected_two_sets.json OUT.json K [KY]
     KY: vevs in L H_u N (default K).
"""

import json
import sys

import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_proton_vacuum as pv
import a2cubed_rank_fields as rf
import numpy as np
import protected_two_all_on as ao
import protected_two_fzero as fz
import wide_proton_scan as ws
import wide_proton_set as st
import wide_proton_yukawa as wy

TOL = 1e-9


def coupling(x, sets, k):
    """[tensor with j vevs, j = 0..k] of the product of one component of each list."""
    f, s, out = x.f, x.st, [np.zeros([len(c) for c in sets], complex) for _ in range(k + 1)]
    for i in np.ndindex(*[len(c) for c in sets]):
        c = [sets[a][j] for a, j in enumerate(i)]
        p = sum(f.mult[a]["perp"][h] for a, h in c)
        if (p % 6).any():
            continue
        base, hs = tuple(a for a, _ in c), tuple(h for _, h in c)
        for m in s.monomials(base, -(p // 6), k, 0):
            if m or s.sm_n(base, hs):
                out[len(m)][i] += x.term(base, hs, m, None)
    return out


def rank(m, size):
    return int((np.linalg.svd(m, compute_uv=False) > TOL * max(size, 1e-300)).sum()) if m.size else 0


def sizes(ms, ys, le, ea, ep):
    """Singular values of L H_u N on the null space of the mass matrix with every vev of size ep: they include the small mixing of the massless N with the heavy ones."""
    m = sum(ep**j * z for j, z in enumerate(ms))
    m = m / np.maximum(np.linalg.norm(m, axis=0), 1e-300)
    if len(ea):
        m = np.hstack([m, (ea / np.linalg.norm(ea, axis=1)[:, None]).conj().T])
    u, sv, _ = np.linalg.svd(m)
    null = u[:, int((sv > 1e-13 * sv[0]).sum()):].conj()
    y = le.T @ sum(ep**j * z for j, z in enumerate(ys)) @ null
    return np.linalg.svd(y, compute_uv=False) if y.size else []


def main(defs, wide, sets, out, k, ky=None):
    fz.watch()
    k, ky = int(k), int(ky or k)
    known = {x["key"]: (n, x) for n, x in enumerate(ws.definitions(wide, defs))}
    last, res = None, []
    for e in json.load(open(sets, encoding="utf8")):
        rf.FULL, rf.EVEN, rf.ODD = rf.sums()
        if last != e["key"]:
            n, y = known[e["key"]]
            f = st.rf.load(defs, n, *y["engine (order of planes, torsion)"])
            g, last = ps.Group(f), e["key"]
            m = st.model(f, g, e["key"])
            idx, pos = {m.name(i): i for i in range(len(g.comp))}, {i: j for j, i in enumerate(g.s)}
        s = sorted(pos[idx[z["id"]]] for z in e["fields"])
        x = wy.Light(f, g, s, k)
        x.fields()
        gens = pv.kept(g, s)
        assert len(gens) == 1 and gens[0][1] == 3 and not any(x.w)
        hc = x.doublets[0 if x.hside else 1]
        lc = x.doublets[1 if x.hside else 0]
        h = hc.index(g.comp[idx[e["H_u"]]])
        lt = x.lt[ps.HU][0]
        hu = lt[:, 0] if lt.shape[1] == 1 else np.eye(len(hc))[h]
        ph = x.ph(g.comp[idx[e["H_u"]]])
        lep = [j for j, q in enumerate(x.lt[ps.L][1]) if q != x.op(ph)]
        le = x.lt[ps.L][0][:, lep]
        neutral = [g.comp[i] for i in g.s]
        qn = x.op(ph, x.lt[ps.L][1][lep[0]])
        a, b = [c for c in neutral if x.ph(c) == qn], [c for c in neutral if x.ph(c) == x.op(qn)]
        ms = coupling(x, (a, b), k)
        size = sum(np.linalg.norm(z) for z in ms)
        v = np.zeros(len(g.s), complex)
        v[s] = x.v
        ia = [neutral.index(c) for c in a]
        eat = [w[ia] for o in pv.hidden_action(g) for w in (o @ v, o.T @ v)]
        ea = np.array([w for w in eat if np.linalg.norm(w) > TOL]).reshape(-1, len(a))
        ranks = [rank(sum(ms[: j + 1]), size) for j in range(k + 1)]
        null = {}
        for tag, tot in (("mass matrix only", sum(ms)), ("and orthogonal to the eaten ones", np.hstack([sum(ms), size * ea.conj().T]))):
            u, sv, _ = np.linalg.svd(tot)
            null[tag] = u[:, int((sv > TOL * size).sum()):].conj()
        if ky > k:
            rf.FULL, rf.EVEN, rf.ODD = rf.sums()
            x.k = ky
            ao.deeper(x.st, ky)
        ys = coupling(x, ([c for c in lc if x.ph(c) != x.op(ph)], [hc[j] for j in np.flatnonzero(np.abs(hu) > TOL)], a), ky)
        ysz = sum(np.linalg.norm(z) for z in ys)
        full = [np.tensordot(z, hu[np.abs(hu) > TOL], (1, 0)) for z in ys]
        le = le[[j for j, c in enumerate(lc) if x.ph(c) != x.op(ph)]]
        light = {tag: [rank(le.T @ sum(full[: j + 1]) @ z, ysz) for j in range(ky + 1)] for tag, z in null.items()}
        ent = [int((np.abs(z) > TOL).sum()) for z in full]
        hier = {tag: {str(ep): [float(f"{z:.1e}") for z in sizes(ms, full, le, ea if tag.startswith("and") else ea[:0], ep)] for ep in (0.3, 0.2, 0.13, 0.1)} for tag in null}
        d = {"H_u": e["H_u"], "H_d": e["H_d"], "vevs": len(s), "K": k, "N, Nbar components": [len(a), len(b)], "N eaten by charged hidden vectors": rank(ea, 1), "rank of N Nbar by order": ranks, "KY": ky, "massless N, generic vevs": {a: z.shape[1] for a, z in null.items()},
             "massless lepton doublets": len(lep), "entries L H_u N by order, no projection": ent, "rank of L H_u N by order, massless fields": light,
             "L H_u N of the massless N for vevs of size eps (three singular values, coefficients of order one)": hier, "lowest order, massless fields": {a: next((j for j, z in enumerate(r) if z), None) for a, r in light.items()}, "second Q pair at order": e["mass ranks by order"]["Q"].index(2)}
        res.append(d)
        print(json.dumps(d), round(cm.memory()), "MB", flush=True)
    json.dump(res, open(out, "w", encoding="utf8", newline="\n"), indent=1)


if __name__ == "__main__":
    main(*sys.argv[1:])
