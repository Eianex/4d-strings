# ruff: noqa: E501
"""All massless left-handed chiral multiplets of a2cubed models, from the independent engine (a2cubed-check).

Run: PYTHONPATH=agents/opus-5.5-high/scripts python FILE DEFINITIONS.json OUT.json CONTENT:TORSION[:ORDER] ...
"""

import json
import sys
from collections import Counter
from fractions import Fraction as Fr

import a2cubed_check_models as cm
import numpy as np

NOTE = (
    "Left-handed chiral multiplets (gauginos removed). Left coordinates: simple roots of the blocks, in the "
    "order of the definition; charge = nu-even part of P_L times 432; product x.y = x gram y / 432^2 with "
    "the block Cartan matrices. rep = Dynkin labels for `simple roots`, in that order; `charge` is the "
    "highest weight, `components` all weights. 6Y as usual (Q: 1, u^c: -4, d^c: 2, L: -3, e^c: 6). "
    "r = H-momentum with the twist included (r + n v): `6 r_F` of the left-handed fermion, `6 r_B` of the "
    "scalar, 6 r_B = 6 r_F + (3, -3, -3, -3); first entry four-dimensional helicity, then planes 1, 2, 3; "
    "v_theta = (0, 1/6, 1/6, -1/3), v_phi = (0, 1/3, -1/3, 0). Cubic term of W: sectors add up to (0 mod 6, "
    "0 mod 3), charges to 0, 6 r_B to (0, -6, -6, -6). All signs may be flipped together (CPT). Not stored: "
    "P_R, the nu-odd part of P_L, oscillators. The conjugate fields sit in the inverse sectors."
)


def simple_roots(sp, fr):
    """a, b, w of the frame first, then one positive root for each hidden A1 (others: not handled)."""
    lat = sp.lat
    out = [np.round(x * cm.U).astype(int) for x in fr[:3]]
    roots = [np.array(q) for q in sp.gauge if any(q)]
    s = np.array(out)
    for r in roots:
        if np.abs(lat.ip(r, s)).max() < 1e-3 and next(x for x in r if x) > 0:
            out.append(r)
    hidden = np.array(out[3:]).reshape(-1, 22)
    g = lat.ip(hidden, hidden)
    assert np.abs(g - np.diag(np.diag(g))).max(initial=0) < 1e-3, "hidden factor larger than A1"
    assert len(roots) == 8 + 2 * len(hidden)
    return np.array(out)


def multiplets(states, s, lat):
    """[(highest weight, labels, copies, components)] of {charge: number}, by peeling characters."""
    raw = Counter(states)
    nrm = np.einsum("ni,ij,nj->n", s, lat.gram, s)
    rho = (s / nrm[:, None]).sum(0)  # positive on every simple root of A1 and A2
    out = []
    while raw:
        top = max(raw, key=lambda q: (round(float(lat.ip(np.array(q), rho)), 6), q))
        n = raw[top]
        q = np.array(top)
        lab = 2 * lat.ip(q, s) / nrm
        lab_i = np.round(lab).astype(int)
        assert np.abs(lab - lab_i).max() < 1e-6 and lab_i.min() >= 0 and n > 0
        weights = Counter()
        for (l1, l2, t), c in cm.character(*map(int, lab_i[:3])).items():
            d1, d2 = lab_i[0] - l1, lab_i[1] - l2
            x, y = (2 * d1 + d2) // 3, (d1 + 2 * d2) // 3
            weights[tuple(q - x * s[0] - y * s[1] - (lab_i[2] - t) // 2 * s[2])] += c
        for j in range(3, len(s)):
            new = Counter()
            for k, c in weights.items():
                for m in range(lab_i[j] + 1):
                    new[tuple(np.array(k) - m * s[j])] += c
            weights = new
        comp = []
        for k, c in weights.items():
            k = tuple(int(v) for v in k)
            raw[k] -= n * c
            assert raw[k] >= 0, "not a sum of representations"
            if not raw[k]:
                del raw[k]
            comp += [list(k)] * c
        out.append((list(top), [int(v) for v in lab_i], n, comp))
    return out


def fields(sp, fr):
    lat, s = sp.lat, simple_roots(sp, fr)
    a, b, w, f = fr
    y = f - (4 * a + 2 * b) / 3 - w
    gau = Counter(sp.gauge)
    out = []
    for g, (st, _) in sp.spectrum.items():
        by = {}
        for (q, r), n in st.items():
            if r[0] == -3:
                by.setdefault(r, Counter())[q] += n
        for r, states in sorted(by.items()):
            if g == (0, 0) and all(states[q] >= n for q, n in gau.items()) and len(set(r[1:])) == 1:
                states = states - gau  # gauginos: (-1/2; -1/2, -1/2, -1/2) in the untwisted sector
                assert r == (-3, -3, -3, -3)
                gau = Counter()
            for top, lab, n, comp in multiplets(states, s, lat):
                yy = 6 * float(lat.ip(np.array(top) / cm.U, y))
                assert abs(yy - round(yy)) < 1e-4
                for _ in range(n):
                    out.append(
                        {
                            "id": len(out),
                            "sector": list(g),
                            "rep": lab,
                            "6Y": round(yy),
                            "6 r_F": list(r),
                            "6 r_B": [r[0] + 3, *(x - 3 for x in r[1:])],
                            "charge": top,
                            "components": comp,
                        }
                    )
    assert not gau, "gauginos not found"
    return out, s, y


def main(path, out, *which):
    res = {"note": NOTE}
    for w in which:
        row, tor, *o = map(int, w.split(":"))
        for _, m, mod, fr in cm.models(path, row, (o[0] if o else 0,), (tor,), (0,)):
            sp = cm.Spectrum(mod)
            fl, s, y = fields(sp, fr)
            assert sum(len(x["components"]) for x in fl) == sum(sp.chiral.values())
            _, tv = cm.anomalies(sp, fr)
            tot = Counter()
            for x in fl:
                tot[tuple(x["rep"][:3]), x["6Y"]] += len(x["components"]) // len(
                    list(cm.character(*x["rep"][:3]).elements())
                )
            res[f"content {row}"] = {
                "definition": {
                    "blocks": mod.lat.kinds,
                    "code": mod.lat.code.tolist(),
                    "perm": mod.lat.perm,
                    "sign": mod.lat.sign,
                    "432 h": m["432 h"],
                    "432 s": m["432 s"],
                    "432 (r1, r2, r3)": np.round(432 * mod.R).astype(int).tolist(),
                    "torsion (a2cubed_check_engine)": tor,
                    "author's kappa": m["kappa"],
                },
                "simple roots (over 432): a, b (colour), w (weak), hidden A1": s.tolist(),
                "levels": [round(2 / float(mod.lat.ip(x, x)) * cm.U**2) for x in s],
                "Y (over 432)": [str(Fr(float(v)).limit_denominator(999)) for v in 432 * y],
                "t, Tr q = q.t (over 432)": [
                    str(Fr(float(v)).limit_denominator(999)) for v in 432 * tv
                ],
                "432 basis of the charge lattice's dual I": np.round(432 * mod.lat.I)
                .astype(int)
                .tolist(),
                "family sign (-1: Q is stored as its conjugate, flip all signs)": (
                    1 if tot[((0, 1, 1), 1)] > tot[((1, 0, 1), -1)] else -1
                ),
                "count (l1, l2, 2T, 6Y)": {str((*k[0], k[1])): v for k, v in sorted(tot.items())},
                "chiral components": sum(sp.chiral.values()),
                "fields": fl,
            }
            print(row, tor, len(fl), "multiplets", dict(tot), flush=True)
    text = json.dumps(res)
    text = text.replace('{"id"', '\n{"id"').replace('"content ', '\n"content ')
    with open(out, "w", encoding="utf8") as fo:
        fo.write(text + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
