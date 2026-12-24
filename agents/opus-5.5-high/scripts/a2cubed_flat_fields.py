# ruff: noqa: E501
"""Left-handed chiral components of an a2cubed model with P_R and the odd part of P_L (a2cubed-flat).

Uses the engine of a2cubed-check (a2cubed_check_engine.py, _models.py, _left.py, _export.py of branch
local-a2cubed-check; put their folder in PYTHONPATH). Every state of an even sector is one orbit {P, N P};
the sums over orbits must be the integers of the engine, and charges, sectors and H-momenta those of its
exported list. Output: one row per component, integer charges x = 2592 q.b_i on the basis b of I.
Run: PYTHONPATH=agents/opus-5.5-high/scripts;ENGINE_FOLDER python FILE DEFINITIONS EXPORT ROW OUT
"""

import json
import sys
from collections import Counter, defaultdict

import a2cubed_check_engine as eng
import a2cubed_check_export as ex
import a2cubed_check_models as cm
import numpy as np


class Detailed(eng.Model):
    """Model.sector at zero energy, keeping P_L, P_R (only on the helicity -1/2 fermions)."""

    def detail(self, g):
        lat, u, odd = self.lat, self.shift(g), g[0] % 2
        rs = [x for x in self.right_states(g, 0.0) if abs(x[2][0] + 0.5) < 1e-6]
        top = 2 - (lat.n / 8 if odd else 0)
        if not rs or top < -1e-7:
            return {}
        pl = lat.projected(u[:22], top) if odd else lat.dual(u[:22], top)
        lev = (top - np.einsum("ni,ij,nj->n", pl, lat.gram, pl)) / 2
        f = 2 if odd else 1
        ok = np.abs(f * lev - np.round(f * lev)) < 1e-5
        pl, lev = pl[ok], np.round(f * lev[ok]) / f
        if not len(pl):
            return {}
        keep = [2] if odd and self.nr else None
        groups = defaultdict(list)
        for i, x in enumerate(self.label(pl - u[:22], keep)):
            groups[x].append(i)
        fixed = np.abs(pl @ lat.nu - pl).max(1) < 1e-6
        n, r0 = lat.n, lat.r
        acc = defaultdict(complex)
        for t, pr, r in rs:
            fr = np.abs(pr @ self.sig - pr).max() < 1e-6
            labels = [(t[2],)] if keep else [lb for lb, cs in self.right["glue"].items() if t in cs]
            for idx in (groups[lb] for lb in labels if lb in groups):
                p = np.hstack([pl[idx], np.tile(np.concatenate([pr, r]), (len(idx), 1))])
                lv = lev[idx]
                one = lv == 1
                if odd:
                    w = self.d * np.where(lv == 0, 1, np.where(one, n * (n + 1) // 2 + r0, n))
                    w = {0: w, 1: w}
                else:
                    w = {
                        0: np.where(one, 22, 1),
                        1: np.where(one, r0 - n, 1) * fixed[idx] * fr,
                    }
                tot = np.zeros(len(idx), complex)
                for h in eng.G18:
                    ph = np.exp(2j * np.pi * (self.base(g, h, p, lv) + self.c[g, h])) / 18
                    tot += ph * w[h[0] % 2]
                for i, a in zip(idx, tot, strict=True):
                    if abs(a) < 1e-6:
                        continue
                    a1 = tuple(np.round(1296 * np.concatenate([pl[i], pr])).astype(int).tolist())
                    if odd:
                        orb = a1
                    else:
                        im = np.concatenate([pl[i] @ lat.nu, pr @ self.sig])
                        orb = min(a1, tuple(np.round(1296 * im).astype(int).tolist()))
                    acc[orb, tuple(eng.ints(6 * r).tolist()), float(lev[i])] += a
        out = {}
        for k, v in acc.items():
            m = round(v.real)
            assert abs(v - m) < 1e-4 and m >= 0, (g, v)
            if m:
                out[k] = m
        return out


def currents(mod):
    """S_i: right roots a (6 coordinates) of the current that rotates with plane i: a.V_g + r_g,i integer
    for the generators without swap, theta^2 and phi."""
    rt = []
    for i in range(3):
        for a in ((1, 0), (0, 1), (1, 1)):
            for s in (1, -1):
                x = np.zeros(6)
                x[2 * i : 2 * i + 2] = [s * a[0], s * a[1]]
                rt.append(x)
    rt = np.array(rt)
    res = []
    for i in range(3):
        ok = np.ones(len(rt), bool)
        for g in ((2, 0), (0, 1)):
            w = mod.shift(g)
            y = rt @ mod.gr @ w[22:28] + w[29 + i]
            ok &= np.abs(y - np.round(y)) < 1e-6
        res.append(rt[ok].astype(int).tolist())
    return res


def main(path, export, row, out):
    old = json.load(open(export, encoding="utf8"))[f"content {row}"]
    tor = old["definition"]["torsion (a2cubed_check_engine)"]
    (_, _, mod, fr) = next(iter(cm.models(path, int(row), (0,), (tor,), (0,))))
    mod.__class__ = Detailed
    lat = mod.lat
    s = ex.simple_roots(type("S", (), {"lat": lat, "gauge": gauge(mod)})(), fr)
    assert s.tolist() == old["simple roots (over 432): a, b (colour), w (weak), hidden A1"]
    b = np.round(6 * lat.I).astype(int)
    gram = np.round(lat.gram).astype(int)
    a, bb, w, f = fr
    y = f - (4 * a + 2 * bb) / 3 - w
    rows, gaugini = [], 0
    for g in eng.G18:
        for (orb, r, lev), n in sorted(mod.detail(g).items()):
            if g == (0, 0) and r == (-3, -3, -3, -3):
                gaugini += n
                continue
            pl = np.array(orb[:22])  # units 1/1296
            ev = pl @ lat.proj
            q = np.round(ev / 3).astype(int)
            assert np.abs(ev / 3 - q).max() < 1e-3
            odd = np.zeros(22) if g[0] % 2 else pl - ev
            lab = [round(float(2 * lat.ip(q, z) / lat.ip(z, z))) for z in s]
            rb = [r[0] + 3, *(x - 3 for x in r[1:])]
            for _ in range(n):
                rows.append(
                    {
                        "g": list(g),
                        "R": [-x for x in rb[1:]],
                        "q432": q.tolist(),
                        "x": (q @ gram @ b.T).tolist(),
                        "lab": lab,
                        "6Y": round(float(6 * lat.ip(q / 432, y))),
                        "36 P_R": np.round(np.array(orb[22:]) / 36).astype(int).tolist(),
                        "odd": np.round(odd).astype(int).tolist(),
                        "osc": lev,
                    }
                )
                assert np.abs(np.array(orb[22:]) / 36 - rows[-1]["36 P_R"]).max() < 1e-3
    mine = Counter((tuple(r["g"]), tuple(r["R"]), tuple(r["q432"])) for r in rows)
    his = Counter(
        (tuple(x["sector"]), tuple(-t for t in x["6 r_B"][1:]), tuple(c))
        for x in old["fields"]
        for c in x["components"]
    )
    print(
        "components",
        len(rows),
        "difference with the export",
        sum(((mine - his) + (his - mine)).values()),
    )
    assert mine == his
    rt = [list(map(int, q)) for q in gauge(mod) if any(q)]
    res = {
        "row": int(row),
        "family sign": old["family sign (-1: Q is stored as its conjugate, flip all signs)"],
        "roots x": (np.array(rt) @ gram @ b.T).tolist(),
        "simple x": (s @ gram @ b.T).tolist(),
        "6 I basis": b.tolist(),
        "I gram x 36": (b @ gram @ b.T).tolist(),
        "currents 36 x roots": (36 * np.array(currents(mod))).tolist(),
        "right swap planes": [int(v) for v in mod.sw],
        "gaugini": gaugini,
        "fields": rows,
    }
    text = json.dumps(res).replace('{"g"', '\n{"g"')
    open(out, "w", encoding="utf8", newline="\n").write(text + "\n")
    print("currents", res["currents 36 x roots"], "gaugini", gaugini, "roots", len(rt))


_GAUGE = {}


def gauge(mod):
    """Charged and neutral vectors of the untwisted sector (the engine finds none elsewhere)."""
    if id(mod) not in _GAUGE:
        st, _ = eng.Model.sector(mod, (0, 0))
        _GAUGE[id(mod)] = Counter({q: n for (q, r), n in st.items() if r[0] == 6})
    return _GAUGE[id(mod)]


if __name__ == "__main__":
    main(*sys.argv[1:])
