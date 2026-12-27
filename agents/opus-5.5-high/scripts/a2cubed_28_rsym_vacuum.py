# ruff: noqa: E501
"""F = D = 0 in numbers for a set protected by a one-sided R symmetry, and its light spectrum (a2cubed-28-rsym).

Solver, coefficients (exact modulus at cubic order, random 0.5 to 1.5 above, hidden SU(2) invariant) and mass matrices of
a2cubed_solve.py. Here: residual relative to the largest term of each equation, any number of light pairs, triplet exchange,
and the superpartner mass that QQQL asks for (coefficient / M_s <= 6e-12 m_S / GeV, a2cubed-28-challenge section 2).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE "[A]" [KW] [KM] [DRAWS] [NAME]
"""

import itertools
import json
import sys
import time

import a2cubed_couplings as co
import a2cubed_orders as ao
import a2cubed_solve as so
import a2cubed_vacua as av
import numpy as np

TINY = 1e-13


def residuals(vac, x, c, v):
    """{field: |sum of terms| / largest term} and the largest violation of D = 0 relative to the Fayet-Iliopoulos term."""
    names, num, k, ex = vac.equations(x, c)
    t = k * np.prod(v[vac.on] ** ex, axis=1)
    f = {i: float(abs(t[num == j].sum()) / np.abs(t[num == j]).max()) for j, i in enumerate(names)}
    d = np.abs(v) ** 2 @ vac.q + vac.t
    return f, float(np.abs(d).max() / np.abs(vac.t).max())


def operator(e, mo, sets, v, rng, km):
    """Tensor of the couplings of one component choice for each leg."""
    odd, f = e.odd, e.m.f
    a = np.zeros([len(s) for s in sets], complex)
    for i in itertools.product(*map(range, a.shape)):
        x = tuple(s[k] for s, k in zip(sets, i, strict=True))
        for k in range(max(0, 3 - len(x)), km + 1):
            for m in mo.find(x, k).tolist():
                if mo.present(x, m):
                    c = so.zs.coefficient(rng, 1)[0]
                    if k + len(x) == 3:
                        c *= odd.coefficient([co.part(f[z]) for z in (*x, *mo.ids[m])]) / abs(c)
                    a[i] += c * np.prod(v[m])
    return a


def analyse(on, kw=8, km=8, draws=3, least=0.001, tries=12, seed=1):
    t0, e = time.time(), av.Parity(int(kw), 1)
    m, km = e.m, int(km)
    e.odd = co.Odd(m.fl)
    vac, g = so.Vacuum(e, on, int(kw)), m.sets()
    mo, rng, out = ao.Monomials(m, (km + 1) // 2, [e.ids[i] for i in on]), np.random.default_rng(seed), []
    b = so.blocks(e)
    top = [g["Hu-"][i] for i in e.hu].index(121)
    qa, qb, qc = m.t[0, 1, 1, 1], m.t[1, -1, 1, 1], m.t[-1, 0, -1, 1]
    for n in range(int(draws)):
        x, c = vac.draw(rng)
        v, size, _, _ = vac.solve(rng, tries, low=float(least), drawn=(x, c))
        f, dt = residuals(vac, x, c, v)
        val = v[list(on)]
        rec = {"F relative": f, "D relative": dt, "|v| min, max": [float(np.abs(val).min()), float(np.abs(val).max())]}
        print("draw", n, {k: f"{z:.1e}" for k, z in f.items()}, "D", f"{dt:.1e}", "|v|", np.abs(val).round(3).tolist(), round(time.time() - t0), "s", flush=True)
        out.append(rec)
        if max([*f.values(), dt]) > 1e-8:
            continue
        rec["v"] = [[float(z.real), float(z.imag)] for z in val]
        low = {}
        for t, (r, k) in b.items():
            u, s, w = np.linalg.svd(so.matrix(e, mo, r, k, val, rng, km))
            z = int((s > TINY).sum())
            rec[t] = [float(f"{y:.2g}") for y in s]
            low[t] = u[:, z:].conj(), w[z:].conj()
        hu, hd = low["H H"]
        rec["light H_u, weight of the top's"] = float((np.abs(hu[top]) ** 2).sum())
        up = so.matrix(e, mo, g["Q"], g["u"], val, rng, min(km, 7), (121,))
        rec["up (H_u of the top)"] = np.linalg.svd(up, compute_uv=False).tolist()
        dn = [so.matrix(e, mo, g["Q"], g["d"], val, rng, min(km, 6), (g["L-"][i],)) for i in e.hd]
        lp = [i for j, i in enumerate(g["L+"]) if j not in e.hd]
        le = [so.matrix(e, mo, lp, g["e"], val, rng, min(km, 6), (g["L-"][i],)) for i in e.hd]
        rec["light H_d"] = len(hd)
        for k, h in enumerate(hd):
            y = sum(z * a for z, a in zip(h, dn, strict=True)) @ low["D d"][1].T
            l0 = low["h l"][1] @ sum(z * a for z, a in zip(h, le, strict=True)) @ low["E e"][1].T
            rec[f"down, lepton with H_d {k}"] = [np.linalg.svd(z, compute_uv=False).tolist() for z in (y, l0)]
        # Q Q Q L: directly and by exchange of the massive colour triplets
        d4 = operator(e, mo, (qb, qc, g["D"]), val, rng, min(km, 5))
        ql = operator(e, mo, (m.t[0, 1, -1, 1], lp, g["d"]), val, rng, min(km, 5))
        mt = so.matrix(e, mo, g["D"], g["d"], val, rng, km)
        s = np.linalg.svd(mt, compute_uv=False)
        inv = np.linalg.pinv(mt, rcond=TINY / s[0])                                  # d x D, massive ones only
        ex = np.einsum("ijx,yx,kly,al->ijka", d4, inv, ql, low["h l"][1])
        uu = np.linalg.svd(up)[0].conj()
        ex = np.abs(np.einsum("ijka,ip,jq,kr->pqra", ex, uu, uu, uu))
        nt = ex[1:, 1:, 1:].max()
        dr = operator(e, mo, (qa, qb, qc, [g["L-"][j] for j in range(len(g["L-"])) if j not in e.hd]), val, rng, 4)
        dr = np.abs(np.einsum("ijkl,al,ip,jq,kr->pqra", dr, low["h l"][1], uu, uu, uu))[1:, 1:, 1:].max()
        # massless triplets couple through these
        z = low["D d"]
        rec["massless triplets"] = {"pairs besides the families": len(z[0].T), "largest Q Q Dbar": float(np.abs(np.einsum("ijx,xk->ijk", d4, z[0])).max(initial=0)),
                                    "largest Q L d": float(np.abs(np.einsum("kly,py->klp", ql, z[1])).max(initial=0))}
        rec["QQQL without top: exchange, direct"] = [float(nt), float(dr)]
        rec["m_S for the proton, GeV"] = float(max(nt, dr) / 6e-12)
        for k, z in rec.items():
            if k != "v":
                print("    ", k, z)
        print(round(time.time() - t0), "s", flush=True)
    return out


if __name__ == "__main__":
    a = json.loads(sys.argv[1])
    r = analyse(a, *map(int, sys.argv[2:5]))
    if len(sys.argv) > 5:
        p = av.sy.ru.DATA / "a2cubed_28_rsym_vacua.json"
        old = json.loads(p.read_text()) if p.exists() else {}
        old[sys.argv[5]] = {"A": a, "draws": r}
        p.write_text(json.dumps(old, separators=(",", ":"), default=float) + "\n")
