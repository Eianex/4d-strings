# ruff: noqa: E501
"""551D40AD725A, best degree-7 point: the forces check with the string thresholds of the content (task 551d-thresholds).

The running, the grids and the pair masses are those of s551d_checks.py, unchanged. The only change is the target at M_s:
1/alpha_a(M_s) = k_a x + Delta_a / 4 pi instead of k_a x, so the miss is max_a |F_a - Delta_a / 4 pi| with F_a = 1/alpha_a(M_s) - k_a x.

  draws  CERT DIR N              s551d_checks.count unchanged (Delta = 0), storing per draw the pair masses, the m_S that dimension 5 asks and the items
  forces DIR THR.json OUT.json   before and after for the first draw of the first code and for every stored draw; windows; shares
DIR is the folder of s551d_second.py / s551d_checks.py (w_terms.npz, tensor_terms.json.gz, check_terms.json.gz). Stops above 190 MB of private bytes.
"""

import json
import sys
from math import log, pi
from pathlib import Path

import b565_second_terms as bt
import numpy as np
import s551d_checks as ck

TYPES6 = ("Q", "d", "e", "L", "W3", "octet")
KEY = "551D40AD725A"


def draws(cert, out, n="200"):
    store, orig = [], ck.summarise

    def summarise(per):
        store.append([{"pairs": {t: (np.array(p[t]) * ck.MS).tolist() for t in TYPES6}, "need": p["need"], "items": p["items"], "forces": p["forces"]} for p in per])
        return orig(per)

    ck.summarise = summarise
    ck.count(cert, out, n)
    (Path(out) / "thr_draws.json").write_text(json.dumps(dict(zip(("A", "B"), store, strict=True)), default=float))


def two(f0, pairs, jmin=0):
    """Octet and W3 free on 1e3 to 1e11 GeV (quarter decades), x free, m_S free from the grid index jmin: (miss, log10 octet, log10 W3, x, log10 m_S)."""
    if ck.S8 is None:
        ck.S8 = np.array([ck.shift("octet", [g]) for g in ck.GRID2])
        ck.S3 = np.array([ck.shift("W3", [g]) for g in ck.GRID2])
    f = ck.total(f0, {t: m for t, m in pairs.items() if t not in ("octet", "W3")})[:, jmin:]
    out = (9e9,)
    for a in range(len(ck.GRID2)):
        g = np.abs(f[None] + ck.S8[a][None, :, jmin:] + ck.S3[:, :, jmin:]).max(3)
        k = np.unravel_index(np.argmin(g), g.shape)
        if g[k] < out[0]:
            out = (float(g[k]), float(ck.GRID2[a] / log(10)), float(ck.GRID2[k[0]] / log(10)), float(ck.XS[k[1]]), float(np.log10(ck.FMS[jmin + k[2]])))
    return out


def at_point(f0, pairs, octet, w3, jm):
    """Miss with the octet and W3 put at given log10 masses and m_S at grid index jm: (x free, best x)."""
    q = {t: np.array(m, float) for t, m in pairs.items()} | {"octet": np.array([10.0**octet]), "W3": np.array([10.0**w3])}
    g = ck.miss_grid(f0, q)[:, jm]
    return [float(g.min()), float(ck.XS[int(np.argmin(g))])]


def windows(f0, pairs, octet, w3, jm):
    q = {t: np.array(m, float) for t, m in pairs.items()} | {"octet": np.array([10.0**octet]), "W3": np.array([10.0**w3])}
    g = ck.miss_grid(f0, q)
    out = {k: {"x fixed": ck.window(f0, q, k, 0, False, jm), "x free": ck.window(f0, q, k, 0, True, jm)} for k in ("octet", "W3")}
    good = [float(np.log10(ck.FMS[k])) for k in range(len(ck.FMS)) if g[:, k].min() <= 0.5]
    out["m_S (log10 GeV), x free"] = [min(good), max(good)] if good else None
    gx = [float(ck.XS[i]) for i in range(len(ck.XS)) if g[i, jm] <= 0.5]
    out["x = 1/alpha_st at that m_S"] = [min(gx), max(gx)] if gx else None
    return out


def jmin_of(need):
    """First grid index of m_S at or above what dimension 5 asks (the count clips it to 1e9 to 1e12 GeV)."""
    ms = min(max(need, 9.0), 12.0)
    return int(np.searchsorted(np.log10(ck.FMS), ms - 1e-9))


def qs(z):
    return [float(f"{t:.3g}") for t in np.nanquantile(np.array(z, float), [0.05, 0.5, 0.95])]


def forces(out, thr, dest):
    th = json.loads(Path(thr).read_text(encoding="utf8"))
    dl = th[f"formula {KEY}"]["Delta/k"][:3]                               # colour, weak, Y
    sh = np.array([dl[2] * 10 / 3, dl[1] * 2, dl[0] * 2]) / 4 / pi         # Delta_a / 4 pi for (Y, weak, colour)
    f2 = ck.base_grid(2)
    grids = {"before (Delta = 0)": f2, "after (Delta of the content)": f2 - sh}
    res = {"Delta/k (colour, weak, Y)": dl, "Delta_a / 4 pi for (Y, weak, colour)": sh.tolist(),
           "largest difference between two of the three, in units of 1/alpha, per unit of level": float((max(dl) - min(dl)) / 4 / pi)}
    # ---- the first draw of the first code
    comp = {"Q": [16.76], "d": [11.3, 13.6, 14.05, 15.35, 16.35, 16.74, 17.36, 17.43], "e": [17.46, 17.57], "L": [11.98, 13.38, 15.67, 16.5, 17.48], "W3": [15.88], "octet": [15.62]}
    pairs = {t: 10 ** np.array(v) for t, v in comp.items()}
    ch = {t: v.copy() for t, v in pairs.items()}
    ch["Q"], ch["W3"], ch["octet"] = np.array([10**11.4]), np.array([10**13.14]), np.array([10**12.65])
    jm3 = int(np.argmin(np.abs(np.log10(ck.FMS) - np.log10(251188643150.95718))))
    ix = int(np.argmin(np.abs(ck.XS - 11.2)))
    first, keep = {}, {}
    for name, f in grids.items():
        r = {"masses as computed (least miss, x, m_S)": ck.best(ck.miss_grid(f, pairs))}
        t0 = two(f, pairs)
        t1 = two(f, pairs, jmin_of(10.96))
        r["octet and W3 chosen (miss, log10 octet, log10 W3, x, log10 m_S)"] = t0
        r["the same with m_S at least 10^10.96 GeV (dimension 5)"] = t1
        keep[name] = t1
        j1 = int(np.argmin(np.abs(np.log10(ck.FMS) - t1[4])))
        r["windows around that last point (miss at most 0.5)"] = windows(f, pairs, t1[1], t1[2], j1)
        g = ck.miss_grid(f, ch)
        r["three chosen masses of the first code (Q 11.4, W3 13.14, octet 12.65) at x = 11.2, m_S = 2.5e11"] = float(g[ix, jm3])
        r["the same, x free at that m_S (miss, x)"] = [float(g[:, jm3].min()), float(ck.XS[int(np.argmin(g[:, jm3]))])]
        r["the same, x and m_S free"] = ck.best(g)
        r["windows of the three (log10 GeV), miss at most 0.5"] = {k: {"x fixed": ck.window(f, ch, k, 0, False, jm3), "x free": ck.window(f, ch, k, 0, True, jm3)} for k in ("Q", "W3", "octet")}
        first[name] = r
        bt.guard()
    b, a = keep["before (Delta = 0)"], keep["after (Delta of the content)"]
    jb = int(np.argmin(np.abs(np.log10(ck.FMS) - b[4])))
    first["the chosen masses and m_S of 'before' kept, thresholds put in, only x free (miss, x)"] = at_point(grids["after (Delta of the content)"], pairs, b[1], b[2], jb)
    first["change of the best point, after minus before (log10 octet, log10 W3, x, log10 m_S)"] = [a[k] - b[k] for k in (1, 2, 3, 4)]
    res["first draw of the first code"] = first
    # ---- every stored draw
    p = Path(out) / "thr_draws.json"
    if p.exists():
        st = json.loads(p.read_text())
        res["draws"] = {}
        for law, per in st.items():
            rows = {n: {"free": [], "m_S at least what dimension 5 asks": []} for n in grids}
            old = []
            for d in per:
                pr = {t: np.array(d["pairs"][t]) for t in TYPES6}
                jn = jmin_of(d["need"])
                for n, f in grids.items():
                    rows[n]["free"].append(two(f, pr))
                    rows[n]["m_S at least what dimension 5 asks"].append(two(f, pr, jn) if jn < len(ck.FMS) else (9.0, np.nan, np.nan, np.nan, np.nan))
                bq = rows["before (Delta = 0)"]["m_S at least what dimension 5 asks"][-1]
                old.append(at_point(grids["after (Delta of the content)"], pr, bq[1], bq[2], int(np.argmin(np.abs(np.log10(ck.FMS) - bq[4]))))[0] if bq[0] < 9 else 9.0)
                bt.guard()
            assert np.allclose([r[0] for r in rows["before (Delta = 0)"]["free"]], [d["forces"]["octet and W3 free"][0] for d in per], atol=1e-9), "the stored count is not reproduced"
            it = np.array([[d["items"][k] for k in d["items"]] for d in per])
            names = list(per[0]["items"])
            k45 = names.index("4-5")
            lw = {"draws": len(per), "pass by item, as stored": dict(zip(names, it.mean(0).round(3).tolist(), strict=True))}
            for n in grids:
                for v, z in rows[n].items():
                    z = np.array(z, float)
                    ok = z[:, 0] <= 0.5
                    j = it.copy()
                    j[:, k45] = ok
                    lw[f"{n}, {v}"] = {"miss": qs(z[:, 0]), "largest miss": float(z[:, 0].max()), "share with miss at most 0.5": float(ok.mean()), "log10 octet": qs(z[:, 1]), "log10 W3": qs(z[:, 2]), "x": qs(z[:, 3]), "log10 m_S": qs(z[:, 4]),
                                       "W3 at the 1 TeV floor": float((z[:, 2] <= 3.001).mean()), "items 3 to 12 together": float(j[:, :9].all(1).mean()), "items 3 to 13 passed: histogram (0 to 10)": np.bincount(j.sum(1), minlength=11).tolist()}
            za, zb = (np.array(rows[n]["m_S at least what dimension 5 asks"], float) for n in ("after (Delta of the content)", "before (Delta = 0)"))
            lw["change of the best point with m_S at least what dimension 5 asks, after minus before"] = {k: qs(za[:, i] - zb[:, i]) for i, k in ((1, "log10 octet"), (2, "log10 W3"), (3, "x"), (4, "log10 m_S"))}
            lw["the point of 'before' kept (octet, W3, m_S), thresholds put in, x free: miss; share at most 0.5"] = [qs(old), float((np.array(old) <= 0.5).mean())]
            res["draws"][law] = lw
    Path(dest).write_text(json.dumps(res, indent=1, default=float) + "\n", encoding="utf8", newline="\n")
    print(json.dumps(res, indent=1, default=float))


if __name__ == "__main__":
    {"draws": draws, "forces": forces}[sys.argv[1]](*sys.argv[2:])
