"""Cubic couplings Q u^c H_u allowed by selection rules in the three-family models (a2cubed).

Necessary conditions only, no coupling sizes. Every left-handed field has a full gauge charge q in
I x Q, a sector (j, k, e) of w^j phi^k n^e, and an H-momentum r with r_i = (angle of the sector)_i
mod 1, 0 <= r_i < 1 and sum 1; in the untwisted sector r = e_i, with i the plane whose phases the
momentum has. Allowed: the sectors multiply to 1, the charges add to 0, the r add to (1, 1, 1). In
sectors with n the part of the momentum reversed by nu gives further rules that are not used: true
zeros can be more. Consistency test on the way: the sign of the index must be that of the
chirality given by r, in every sector.

Rule, fixed before running: for each H_u (charge state of the hidden groups) the rank is the
largest matching of the pattern Q x u^c. `one heavy`: some H_u has rank exactly 1, i.e. one heavy
up-type quark and zero for the others at cubic order. `forces`: one-loop miss with one free mass
per type, B and C of a2cubed_forces.py (coarse grid in 1/alpha_st). The index loses pairs with the
same charge in the same sector, so the counts of H_u are lower bounds; `engine` repeats the test
with all states and the H-momenta of the exact engine.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE TABLE [forces]
     PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE engine TABLE ROW
"""

import json
import sys
from collections import Counter

import a2cubed_forces as fo
import a2cubed_hit as hit
import a2cubed_index as ai
import a2cubed_lattices as al
import e6_dot_three_forces as f
import numpy as np

KIND = {(0, 1, 1, 1): "Q", (1, 0, 0, -4): "u", (0, 0, 1, 3): "H"}


def fields(lat, m, fr):
    """{(kind, sector, r, charge orthogonal to colour and weak): number}, highest weights."""
    got = []
    for g in ai.HALF:
        for x in (0, 1):
            p, n = m.sector(g, x)
            ok = np.abs(n) > 1e-6
            p, n = p[ok], n[ok]
            u = np.array([*g, x])
            ang = np.round(6 * (u @ ai.ANG)).astype(int) % 6
            if not u.any():
                # only w and phi: n exchanges p and nu p, so its phase is free when they differ
                ph = np.stack([lat.ip(p, b) for b in m.A[:2]], 1)
                pl = np.array([ai.ANG[:2, i] for i in range(3)])
                hits = np.array([np.abs((d := ph - v) - np.round(d)).max(1) < 1e-4 for v in pl])
                anti = np.array([np.abs((d := ph + v) - np.round(d)).max(1) < 1e-4 for v in pl])
                assert (hits.sum(0) + anti.sum(0) == 1).all()
                sgn = np.where(hits.any(0), 1, -1)
                r = [
                    tuple(6 * (np.arange(3) == i)) for i in np.where(sgn > 0, hits, anti).argmax(0)
                ]
            else:
                s = int(ang.sum())
                r = [tuple(ang)] * len(p)
                fixed = (ang == 0).any()  # both chiralities in the same sector
                sgn = np.zeros(len(p)) if fixed else np.full(len(p), 1 if s == 6 else -1)
            got.append((u, p, n, sgn, r))
    rel = {int(np.sign(b * c)) for _, _, n, sg, _ in got for b, c in zip(n, sg, strict=True) if c}
    assert len(rel) == 1, "index sign and chirality disagree"
    sig = rel.pop()
    out = Counter()
    for u, p, n, _, r in got:
        left = np.sign(n) * sig
        w = np.abs(n) * (0.5 if not u[:2].any() else 1)
        for a, b, c, d in zip(p, left, w, r, strict=True):
            v = u if b > 0 else np.array([-u[0] % 3, -u[1] % 3, u[2]])
            t = d if b > 0 or not u.any() else tuple(-x % 6 for x in d)
            out[tuple(np.round(b * a, 6) + 0.0), tuple(v.tolist()), tuple(int(x) for x in t)] += c
    return standard(lat, out, fr)


def standard(lat, out, fr):
    """[(kind, sector, r, charge without colour and weak parts)] of the Q, u^c and H_u in
    {(charge, sector, 6 r): number}, conjugated if the families are mirrored."""
    keys = list(out)
    q = np.array([k[0] for k in keys])
    lab = hit.labels(lat, q, fr)
    net = sum(out[k] for k, t in zip(keys, lab, strict=True) if tuple(t) == (0, 1, 1, 1))
    if net < sum(out[k] for k, t in zip(keys, lab, strict=True) if tuple(t) == (1, 0, 1, -1)):
        lab = np.stack([lab[:, 1], lab[:, 0], lab[:, 2], -lab[:, 3]], 1)
        flip = True
    else:
        flip = False
    res = []
    for k, t, x in zip(keys, lab.tolist(), q, strict=True):
        name = KIND.get(tuple(t))
        if name is None:
            continue
        sm = perp(lat, x, fr, t, flip)
        num = out[k]
        assert abs(num - round(num)) < 1e-6
        res += [(name, k[1], k[2], sm)] * round(num)
    return res


def perp(lat, q, fr, t, flip):
    """q minus its colour and weak parts."""
    a, b, w, _ = fr
    l1, l2 = (t[1], t[0]) if flip else (t[0], t[1])
    # weights in terms of the roots a, b of norm 1: Dynkin labels are 2 q.a, 2 q.b
    c = (2 * l1 + l2) / 3 * a + (l1 + 2 * l2) / 3 * b
    x = q - c - t[2] * lat.ip(q, w) / abs(t[2] or 1) / lat.ip(w, w) * (w if t[2] else 0 * w)
    assert np.abs([lat.ip(x, y) for y in (a, b, w)]).max() < 1e-4
    return x


def matching(m):
    """Largest matching of a boolean matrix."""
    match = {}

    def go(i, seen):
        for j in np.flatnonzero(m[i]):
            if j not in seen:
                seen.add(j)
                if j not in match or go(match[j], seen):
                    match[j] = i
                    return True
        return False

    return sum(go(i, set()) for i in range(len(m)))


def engine_fields(lat, h, s, kappa, fr):
    """The same list from the exact engine: r = r_fermion +- 1/2 of the left-handed states."""
    import a2cubed_engine as en

    m = en.Model(lat, h, s)
    m.choice = en.torsion(m, lat, h, s, kappa)[0]
    out = Counter()
    for g, st in en.spectrum(m, stream=True).items():
        for (ch, r, _), k in st.items():
            if abs(r[0]) != en.HALF or (r[0] > 0 and en.PAIRED[g] == g):
                continue
            sg = 1 if r[0] < 0 else -1  # right-handed: take the CPT image
            x = [sg * y for y in r[1:]]
            good = [
                tuple(int(6 * t * (y + z)) for y in x)
                for t in (1, -1)
                for z in (en.HALF, -en.HALF)
                if sum(y + z for y in x) == t and all(0 <= t * (y + z) <= 1 for y in x)
            ]
            if not good:
                assert len({abs(y) for y in x}) == 1, (g, r)  # gaugino
                continue
            assert len(good) == 1, (g, r)
            c = tuple(np.round(sg * en.charges(m, [ch])[0], 6) + 0.0)
            j, b = sg * g[0], sg * g[1]
            # theta^j = w^(j mod 3) n^(j mod 2), since w = theta^4 and n = theta^3
            out[c, (j % 3, b % 3, j % 2), good[0]] += k
    return standard(lat, out, fr)


def from_engine(table, i):
    row = json.loads(open(table, encoding="utf8").read().splitlines()[int(i)])["row"]
    lat, h, s, fr = hit.rebuild(row)
    a = engine_fields(lat, h, s, row["kappa"], fr)
    b = fields(lat, ai.Index(lat, h, s, row["kappa"]), fr)
    key = [Counter((x[0], x[1], x[2], tuple(np.round(x[3], 4) + 0.0)) for x in y) for y in (a, b)]
    nq, nu, ranks = top(a)
    rec = {
        "content row": int(i),
        "Q, u, H_u": [nq, nu, len(ranks)],
        "H_u by rank": dict(sorted(Counter(str(r[0]) for r in ranks).items())),
        "couplings": [
            {"H_u sector w, phi, n": list(r[2]), "pairs (Q, u)": r[3]} for r in ranks if r[1]
        ],
        "in the index list and not in the engine": [str(x[:3]) for x in (key[1] - key[0])],
        "in the engine and not in the index list": [str(x[:3]) for x in (key[0] - key[1])],
    }
    print(json.dumps(rec, indent=1))
    d = json.loads(hit.DATA.read_text())
    d.setdefault("cubic top from the engine", []).append(rec)
    hit.DATA.write_text(json.dumps(d, indent=1) + "\n", encoding="utf8", newline="\n")


def top(fs):
    q, u, h = ([x for x in fs if x[0] == k] for k in "QuH")
    ranks = []
    for a in h:
        pat = np.zeros((len(q), len(u)), bool)
        for i, b in enumerate(q):
            for j, c in enumerate(u):
                s = np.array([a[1], b[1], c[1]]).sum(0)
                r = np.array([a[2], b[2], c[2]]).sum(0)
                pat[i, j] = (
                    not (s % (3, 3, 2)).any()
                    and (r == 6).all()
                    and np.abs(a[3] + b[3] + c[3]).max() < 1e-4
                )
        ranks.append((matching(pat), int(pat.sum()), a[1], np.argwhere(pat).tolist()))
    return len(q), len(u), ranks


def main(table, *more):
    rows = [json.loads(x) for x in open(table, encoding="utf8")]
    lats = list(al.cases().values())
    res = []
    for i, x in enumerate(rows):
        row = x["row"]
        _, h, s, fr = hit.rebuild(row, lats)
        lat = lats[row["case"]]
        m = ai.Index(lat, h, s, row["kappa"])
        nq, nu, ranks = top(fields(lat, m, fr))
        rec = {
            "content row": i,
            "Q, u, H_u": [nq, nu, len(ranks)],
            "H_u by rank": dict(sorted(Counter(str(r[0]) for r in ranks).items())),
            "allowed couplings": sum(r[1] for r in ranks),
            "one heavy": any(r[0] == 1 for r in ranks),
            "SM-charged vectors beyond the SM": x["roots with SM charge beyond the SM"],
            "charged pairs": x["charged pairs"],
        }
        if more:
            name = f"row {i}"
            f.CASES[name] = fo.case({"multiplets (l1, l2, 2T, 6Y): [left, conjugate]": x["table"]})
            for level in "BC":
                xs, v = f.scan(name, level, xs=np.arange(3, 26, 0.5), one_susy=True)
                rec["miss " + level] = round(max(float(v.min()), 0), 2)
        al.guard()
        res.append(rec)
        print(json.dumps(rec), flush=True)
    d = json.loads(hit.DATA.read_text())
    d["cubic top and forces, all contents"] = res
    hit.DATA.write_text(json.dumps(d, indent=1) + "\n", encoding="utf8", newline="\n")


if __name__ == "__main__":
    if sys.argv[1] == "engine":
        from_engine(*sys.argv[2:])
    else:
        main(*sys.argv[1:])
