# ruff: noqa: E501
"""551D40AD725A, degree-7 point of 551d-real: the second lever (task 551d-levers).

Search on the zero set of F = D = 0 of the stored W (degree 7) for points where the forces come out with nothing fitted and m_S from proton dimension 5.
  rules   CERT DIR OUT.json                 which vevs enter which pair mass; first derivatives of all pair masses and of D1, D2 along the flat directions
  search  CERT DIR THR.json OUT.json [N]    local search in the support (S) and with fields outside it allowed (O), N draws per law (default 4); checks at the best points
  neutral CERT DIR OUT.json [N]             odd neutral states: charges under the unbroken U(1), eaten directions removed, massless states and Dirac couplings in 40 digits
The zero set, the masses and the checks are those of s551d_unify.py / s551d_checks.py. Stops above 190 MB of private bytes.
"""

import gzip
import json
import sys
from math import log, pi
from pathlib import Path

import numpy as np
import s551d_unify as u

ck, tf, bt, s = u.ck, u.tf, u.bt, u.s
say = bt.say
N = u.N
C6 = -9.89
FORCED = ("(69, 0)", "(27, 2)", "(59, 2)", "(76, 2)")
D1 = {"Q": 1.0, "d": -1.0, "e": 0.0, "L": 1.0, "W3": 2.0, "octet": -3.0}
D2 = {"Q": 1.4, "d": -0.2, "e": -0.6, "L": 0.2, "W3": 1.0, "octet": 0.0}


def start(cert_path, out):
    u.SUPPORT[0], u.COEF6[0] = True, complex(C6)
    z = u.Zero(cert_path)
    names = [f["name"] for f in z.cert["fields"]]
    w = np.linalg.eigh(np.eye(z.nd) - z.dproj)[1][:, -1] if z.unbroken else np.zeros(z.nd)
    return z, names, w


def set_off(z, off):
    """Freeze the fields `off` (positions) and nothing else; the D directions under which no free field is charged are projected out."""
    z.off = np.array(sorted(off), int)
    live = np.setdiff1d(np.arange(N), z.off)
    z.dproj = np.eye(z.nd)
    _, sq, vq = np.linalg.svd(z.q[live])
    for w in vq[np.r_[sq, np.zeros(z.nd - len(sq))] < 1e-12]:
        z.dproj -= np.outer(w, w)
    z.unbroken = int(round(z.nd - np.trace(z.dproj)))


def flat(z, v, tol=1e-9):
    """Orthonormal flat directions at v among the free coordinates, gauge directions removed: (124, d)."""
    live = np.setdiff1d(np.arange(2 * N), np.r_[z.off, N + z.off])
    _, sv, vl = np.linalg.svd(z.jac(v)[:, live])
    null = np.zeros((len(live) - int((sv > tol).sum()), 2 * N))
    null[:, live] = vl[int((sv > tol).sum()):]
    g = z.gauge(v)
    g[:, np.r_[z.off, N + z.off]] = 0
    ug, sg, _ = np.linalg.svd(g.T, full_matrices=False)
    gq = ug[:, sg > 1e-9]
    null = null.T - gq @ (gq.T @ null.T)
    uu, ss, _ = np.linalg.svd(null, full_matrices=False)
    out = uu[:, ss > 1e-8]
    out[np.r_[z.off, N + z.off]] = 0                                      # exact zeros on the frozen coordinates: rounding noise there would switch the fields on
    return out


def logm(ms, v, co):
    p = ms.pairs(v, co)
    lab, val = [], []
    for t in u.T6:
        for k, m in enumerate(np.sort(p[t])):
            lab.append(f"{t} {k + 1}")
            val.append(np.log(max(m, 1e-300)))
    return lab, np.array(val), p


def rules(cert_path, out, dest):
    z, names, w = start(cert_path, out)
    ms = u.Masses(cert_path, out)
    v = z.v0
    on = set(np.flatnonzero(v != 0).tolist())
    with gzip.open(Path(out) / "tensor_terms.json.gz", "rt", encoding="utf8") as h:
        tt = json.load(h)
    use = {}
    for r in tt["rows"]:
        if r[0] in ("MQ", "Md", "Me", "ML", "MW3", "Moctet") and 2 + r[2] <= 7 and r[4] and set(r[4]) <= on:
            use.setdefault(r[0], {}).setdefault(tuple(sorted(set(r[4]))), 0)
            use[r[0]][tuple(sorted(set(r[4])))] += 1
    res = {"fields on": len(on), "flat directions in the support, gauge removed (real)": None}
    fields = {t: sorted({i for k in d for i in k}) for t, d in use.items()}
    res["mass monomials that are on at the point (all their vevs in the support), by tensor"] = {t: int(sum(d.values())) for t, d in use.items()}
    res["fields of the support that enter the mass monomials of each type"] = {t: [names[i] for i in f] for t, f in fields.items()}
    allf = set().union(*fields.values())
    res["fields that enter only one type"] = {t: [names[i] for i in f if not any(i in g for u_, g in fields.items() if u_ != t and not {u_, t} == {"MW3", "Moctet"})] for t, f in fields.items()}
    res["fields of the support in no mass monomial"] = [names[i] for i in sorted(on - allf)]
    b = flat(z, v)
    res["flat directions in the support, gauge removed (real)"] = int(b.shape[1])
    out_d = {}
    for law in ("A", "B"):
        co = ms.coef(law, 0)
        lab, l0, p0 = logm(ms, v, co)
        eps = 1e-6
        jac = np.array([(logm(ms, v + eps * (b[:N, k] + 1j * b[N:, k]), co)[1] - l0) / eps for k in range(b.shape[1])]).T      # (masses, directions)
        sv = np.linalg.svd(jac, compute_uv=False)
        typ = [x.split()[0] for x in lab]
        g1 = -np.array([D1[t] for t in typ]) @ jac / 2 / pi
        g2 = -np.array([D2[t] for t in typ]) @ jac / 2 / pi
        no8 = np.array([0.0 if t in ("W3", "octet") else 1.0 for t in typ])
        h1, h2 = -(np.array([D1[t] for t in typ]) * no8) @ jac / 2 / pi, -(np.array([D2[t] for t in typ]) * no8) @ jac / 2 / pi
        k2 = int(np.argmax(np.abs(h2)))
        d = h2 / np.linalg.norm(h2)
        col = jac @ d
        out_d[law] = {"log10 masses as generated": {x: float(l0[i] / log(10)) for i, x in enumerate(lab)}, "rank of d ln(mass) / d(flat direction) (singular values above 1e-6 of the largest)": int((sv > 1e-6 * sv[0]).sum()),
                      "singular values": sv.tolist(), "largest change of D1, D2 per unit step along a flat direction (one loop, pairs above m_S)": [float(np.linalg.norm(g1)), float(np.linalg.norm(g2))],
                      "the same without the octet and W3": [float(np.linalg.norm(h1)), float(np.linalg.norm(h2))], "cosine between the two gradients (D1, D2) without octet and W3": float(h1 @ h2 / np.linalg.norm(h1) / np.linalg.norm(h2)),
                      "steepest direction of D2 without octet and W3: change of ln(mass) per unit step": {x: float(col[i]) for i, x in enumerate(lab) if abs(col[i]) > 0.05},
                      "that direction: fields moved (relative change per unit step above 0.05)": {names[i]: float(abs((b @ d)[i] + 1j * (b @ d)[N + i]) / abs(v[i])) for i in sorted(on) if abs((b @ d)[i] + 1j * (b @ d)[N + i]) / abs(v[i]) > 0.05},
                      "largest single basis direction for D2": k2}
    res["first derivatives at the point, draw 0 of each law"] = out_d
    Path(dest).write_text(json.dumps(res, indent=1) + "\n", encoding="utf8", newline="\n")
    print(json.dumps(res, indent=1))


def objective(ms, fa, v, co, jmin):
    """(max-norm miss, 2-norm miss, pairs) with nothing fitted and m_S from grid index jmin; inf below the experimental floors."""
    p = ms.pairs(v, co)
    p6 = {t: p[t] for t in u.T6}
    if any(p6[t].min() <= u.FLOOR[t] for t in u.T6):
        return np.inf, np.inf, p6
    f = ck.total(fa, p6)[:, jmin:]
    return float(np.abs(f).max(2).min()), float(np.sqrt((f**2).sum(2)).min()), p6


def descend(z, ms, fa, v, co, jmin, iters, rng):
    f, f2, _ = objective(ms, fa, v, co, jmin)
    b = flat(z, v, 1e-6)
    for it in range(iters):
        if it % 20 == 0 and b.shape[1]:
            eps = 1e-6
            gr = np.array([(objective(ms, fa, v + eps * (b[:N, k] + 1j * b[N:, k]), co, jmin)[1] - f2) / eps for k in range(b.shape[1])])
            if np.isfinite(gr).all() and np.linalg.norm(gr) > 0:
                d = -(b @ gr) / np.linalg.norm(gr)
                trial = [(sz, d) for sz in (0.1, 0.03, 0.01, 0.003, 0.001, 3e-4, 1e-4)]
            else:
                trial = []
        else:
            d = b @ rng.normal(size=b.shape[1])
            trial = [(10 ** rng.uniform(-4, -1), d / np.linalg.norm(d))]
        for sz, d in trial:
            w, _, ok = z.solve(v + sz * (d[:N] + 1j * d[N:]), tol=2e-15, iters=25)
            if not ok or np.abs(w).max() > u.BOUND:
                continue
            g, g2, _ = objective(ms, fa, w, co, jmin)
            if g < f - 1e-9 or (g <= f + 1e-12 and g2 < f2 - 1e-9):
                v, f, f2 = w, g, g2
                b = flat(z, v, 1e-6)
                break
        bt.guard()
    return v, f


def search(cert_path, out, thr, dest, draws="4"):
    draws = int(draws)
    z, names, w = start(cert_path, out)
    ms = u.Masses(cert_path, out)
    cnt = u.Count(cert_path, out)
    fa = ck.base_grid(2) - u.thr_shift(thr)
    i10 = int(np.argmin(np.abs(ck.XS - 10.0)))
    v0 = z.v0
    off_s = np.flatnonzero(v0 == 0)
    charged = [i for i in range(N) if abs(z.q[i] @ w) > 1e-9]
    off_o = sorted({names.index(n) for n in FORCED} | set(charged))
    assert all(v0[i] == 0 for i in off_o)
    res = {"fields frozen in (S)": len(off_s), "fields frozen in (O): (69,0), the three forced by D, and those charged under the unbroken U(1)": [names[i] for i in off_o], "draws per law": draws, "laws": {}}
    b0 = abs(np.prod(v0[list(u.IB)]))
    for law in ("A", "B"):
        per = []
        for dr in range(draws):
            rng = u.RNG(7820 + dr)
            co = ms.coef(law, dr)
            set_off(z, off_s)
            o0 = cnt.run(None, 1, dr, law, False)
            p0 = ms.pairs(v0, co)
            i0 = u.items_of(o0, fa, p0)
            ref = {t: np.array(i0["pairs"][t]) for t in u.T6}
            j0 = min(tf.jmin_of(i0["need"]), len(ck.FMS) - 1)
            row = {"draw": dr, "stored point": {"need": i0["need"], "nothing fitted, m_S from dimension 5 (miss, x, m_S)": i0["miss, nothing chosen, m_S at least what dimension 5 asks"], "nothing fitted, m_S free": i0["miss, nothing chosen, m_S free"],
                                                "octet and W3 fitted by hand, m_S from dimension 5 (miss, octet, W3, x, m_S)": tf.two(fa, ref, j0), "items": i0["items"], "p6": i0["p6"], "pairs log10 GeV": i0["pairs log10 GeV"], "mu GeV": i0["mu GeV"]}}
            for mode, off in (("S", off_s), ("O", off_o)):
                set_off(z, off)
                jmin = tf.jmin_of(11.0)
                starts = [("stored point", v0)]
                for tag, lg in (("line, octet at 1e13.7 GeV", 13.7), ("line, octet at 1e10 GeV", 10.0)):
                    v1, fr, _, _ = u.lower_b(z, v0, 10.0**lg / s.MS / 2 / abs(C6), u.IB[2])
                    if fr == 1:
                        starts.append((tag, v1))
                best = None
                for tag, vs in starts:
                    v, f = descend(z, ms, fa, vs, co, jmin, 500, rng)
                    say(law, dr, mode, tag, "start", round(objective(ms, fa, vs, co, jmin)[0], 3), "end", round(f, 3))
                    if best is None or f < best[1]:
                        best = (v, f, tag)
                info = {"best start": best[2], "miss in the search (double precision, m_S at least 1e11 GeV)": best[1]}
                for rnd in range(2):
                    v = best[0]
                    x, pot = z.certify(v)
                    xd = np.array([complex(t) for t in x])
                    o1 = cnt.run(x, 1, dr, law, True)
                    io = u.items_of(o1, fa, ms.pairs(xd, co))
                    info |= {"V in 50 digits": pot, "certified (V < 1e-50)": bool(pot < 1e-50), "largest vev": float(np.abs(xd).max()), "distance from the stored point": float(np.linalg.norm(xd - v0)), "fields on": int((np.abs(xd) > 0).sum()),
                             "fields switched on": [names[i] for i in range(N) if v0[i] == 0 and xd[i] != 0], "fields moved by more than 30 %": {names[i]: [float(abs(v0[i])), float(abs(xd[i]))] for i in range(N) if v0[i] != 0 and abs(abs(xd[i]) / abs(v0[i]) - 1) > 0.3},
                             "|b| over the stored |b|": float(abs(np.prod(xd[list(u.IB)])) / b0), "checks": {k: v_ for k, v_ in io.items() if k != "pairs"}, "pairs": io["pairs"], "rounds": rnd + 1}
                    pr = {t: np.array(io["pairs"][t]) for t in u.T6}
                    tot = ck.total(fa, pr)
                    jn = min(tf.jmin_of(io["need"]), len(ck.FMS) - 1)
                    info["miss with x from 10, m_S from dimension 5"] = float(np.abs(tot[i10:, jn:]).max(2).min())
                    info["octet and W3 fitted by hand at this point, m_S from dimension 5"] = tf.two(fa, pr, jn)
                    if abs(io["need"] - 11.0) <= 0.4 or rnd == 1 or tf.jmin_of(io["need"]) >= len(ck.FMS):
                        break
                    v2, f2 = descend(z, ms, fa, v, co, tf.jmin_of(io["need"]), 300, rng)
                    best = (v2, f2, best[2] + ", second search with the m_S of that point")
                row[mode] = info
                c_ = info["checks"]
                say(law, dr, mode, "BEST", info["best start"], "V", info["V in 50 digits"], "need", round(c_["need"], 2), "miss", c_["miss, nothing chosen, m_S at least what dimension 5 asks"], "free", c_["miss, nothing chosen, m_S free"][0],
                    "items", "".join(str(int(b_)) for b_ in c_["items"].values()), "p6", round(c_["p6"], 2))
            per.append(row)
            res["laws"][law] = per
            Path(dest).write_text(json.dumps(res, default=float) + "\n", encoding="utf8", newline="\n")
    say("search done")


def neutral(cert_path, out, dest, draws="6"):
    draws = int(draws)
    z, names, w = start(cert_path, out)
    c, cert, f62, x, _ = bt.setup(cert_path)
    with gzip.open(Path(out) / "check_terms.json.gz", "rt", encoding="utf8") as h:
        l2 = json.load(h)["legs"]
    # the U(1) basis of the certificate in terms of the 22 lattice charges
    a_map, resid, _, _ = np.linalg.lstsq(c.q[f62].astype(float), z.q, rcond=None)
    fit = float(np.abs(c.q[f62].astype(float) @ a_map - z.q).max())
    ch = lambda i: float(c.q[i].astype(float) @ a_map @ w)  # noqa: E731
    unit = min(abs(ch(i)) for i in f62 if abs(ch(i)) > 1e-9)
    q_even = {names[k]: round(ch(i) / unit, 6) for k, i in enumerate(f62) if abs(ch(i)) > 1e-9}
    n_states = [i for _, i, _ in l2["MN"][0]]
    qn = np.array([ch(i) / unit for i in n_states])
    res = {"map from the lattice charges to the U(1) basis of the certificate: largest error": fit, "unbroken U(1) directions": z.unbroken, "even fields charged under it (all off)": q_even,
           "fields of the support charged under it": int(sum(1 for k, i in enumerate(f62) if z.v0[k] != 0 and abs(ch(i)) > 1e-9)),
           "odd neutral states": len(n_states), "of them with charge +, -, 0": [int((qn > 1e-6).sum()), int((qn < -1e-6).sum()), int((np.abs(qn) <= 1e-6).sum())], "charges that occur": sorted({round(float(t), 6) for t in qn}),
           "charge of every Standard Model multiplet (largest)": float(max(abs(ch(c.top[k])) / unit for k in c.top if c.name[k] != "1"))}
    # eaten directions: odd hidden roots on the vevs (as in s551d_checks.count), with their charges
    ops, _ = s.hidden_ops(c)
    pos = {t: k for k, t in enumerate(f62)}
    npos = {i: k for k, i in enumerate(n_states)}
    gold = []
    for pair in ops.values():
        for lk in pair.values():
            g = np.zeros(len(npos), complex)
            for a, b, zz in lk:
                if a in npos and b in pos:
                    g[npos[a]] += zz * z.v0[pos[b]]
            if np.abs(g).max() > 1e-12:
                gold.append(g)
    gold = np.array(gold)
    rk = int(np.linalg.matrix_rank(gold, 1e-9)) if len(gold) else 0
    res["eaten directions among the odd neutral states (odd hidden roots on the vevs): vectors, rank"] = [len(gold), rk]
    res["charges of the states in the eaten directions"] = sorted({round(float(qn[k]), 6) for g in gold for k in np.flatnonzero(np.abs(g) > 1e-12)})
    ug = np.linalg.svd(gold.conj())[2][:rk] if rk else np.zeros((0, len(npos)))
    eat_plus = int(np.linalg.matrix_rank(ug[:, qn > 1e-6], 1e-9)) if rk and (qn > 1e-6).any() else 0
    eat_minus = int(np.linalg.matrix_rank(ug[:, qn < -1e-6], 1e-9)) if rk and (qn < -1e-6).any() else 0
    npl, nmi = int((qn > 1e-6).sum()) - eat_plus, int((qn < -1e-6).sum()) - eat_minus
    res["physical odd neutral states with charge +, -: numbers after removing the eaten ones"] = [npl, nmi]
    res["massless N protected by the unbroken U(1), at every order: |N+ - N-|"] = abs(npl - nmi)
    # the broken U(1) directions do not act on the odd states: their Goldstones are combinations of the even fields that have vevs
    res["do the broken U(1) generators act on odd neutral states at the vacuum"] = "no: a U(1) generator maps a vev to itself times its charge, an even field; only the odd hidden roots map vevs to odd states"
    # the two charge sectors separately, 40 digits, own draw of the coefficients (seed 7830 + law): singular values and the coupling L H_u N of the lightest states
    with gzip.open(Path(out) / "check_terms.json.gz", "rt", encoding="utf8") as h:
        r2 = json.load(h)["rows"]
    tab, fa_, v = s.exact_table(), np.array(f62), z.v0
    shy = tuple(len(a) for a in l2["yn"])
    qi = np.round(qn).astype(int)
    res["sectors"] = {}
    for law in ("A", "B"):
        rng = u.RNG(7830 + (law == "B"))
        m, y, bad = np.zeros((len(n_states),) * 2, complex), np.zeros(shy, complex), 0
        for n, e, k, _fl, kp, row in r2:
            if n not in ("MN", "yn") or not kp or (2 if n == "MN" else 3) + k > 7:
                continue
            val = np.prod(v[row]) if row else 1.0
            idx = np.unravel_index(e, m.shape if n == "MN" else shy)
            st = tuple(sorted(([n_states[idx[0]], n_states[idx[1]]] if n == "MN" else [l2["yn"][a][t_][1] for a, t_ in enumerate(idx)]) + fa_[row].tolist()))
            if (2 if n == "MN" else 3) + k <= 4:
                co = tab.get(st, 0.0)
                if abs(co) < 1e-9:
                    continue
            else:
                u1, ph = rng.uniform(), rng.uniform(0, 2 * np.pi)
                co = (0.5 + u1 if law == "A" else 3.0 ** (2 * u1 - 1)) * np.exp(1j * ph)
            if n == "MN":
                bad += int(val != 0 and qi[idx[0]] + qi[idx[1]] != 0)
                m[idx] += co * val
            else:
                bad += int(val != 0 and qi[idx[2]] != 0)
                y[idx] += co * val
        m = m + m.T
        sec_out = {"terms that are on and violate the U(1) charge": bad}
        mp_ = u.mp
        mp_.mp.dps = 40
        for tag, sec in (("neutral", np.flatnonzero(qi == 0)), ("charged", np.flatnonzero(qi != 0))):
            g = gold[:, sec]
            g = g[np.abs(g).max(1) > 1e-12]
            rg = int(np.linalg.matrix_rank(g, 1e-9))
            pn = np.linalg.svd(g.conj())[2][rg:].conj().T
            pm = mp_.matrix(pn.tolist())
            _, sv_, vv = mp_.svd_c(pm.T * mp_.matrix(m[np.ix_(sec, sec)].tolist()) * pm)
            svf = [float(t_) for t_ in sv_]
            vn = np.array([[complex(vv[i, j]) for j in range(vv.cols)] for i in range(vv.rows)])
            sec_out[tag] = {"physical states (eaten removed)": int(pn.shape[1]), "least singular values, string units": svf[-6:][::-1],
                            "largest |L H_u N| of the five lightest": [float(np.abs(np.einsum("abc,c->ab", y[:, :, sec], pn @ vn[-k].conj())).max()) for k in range(1, 6)]}
        res["sectors"][law] = sec_out
        say("sectors", law, json.dumps(sec_out))
    cnt = u.Count(cert_path, out)
    res["laws"] = {}
    for law in ("A", "B"):
        rows = []
        for dr in range(draws):
            o = cnt.run(None, 1, dr, law, True)["consistent"]
            rows.append({"N without mass (40 digits, eaten directions removed first)": o["N without mass"], "least singular values of the N masses, GeV": o["least singular values of the N masses (GeV)"],
                         "singular values of L H_u N on the massless N": o["singular values of L H_u N on the massless N"], "Dirac eV, all": o["Dirac eV, all"], "seesaw nu eV": o["nu eV"], "lightest massive N GeV": o["lightest massive N GeV"]})
            say(law, dr, json.dumps(rows[-1]))
            bt.guard()
        res["laws"][law] = rows
    Path(dest).write_text(json.dumps(res, indent=1) + "\n", encoding="utf8", newline="\n")
    print(json.dumps({k: v for k, v in res.items() if k != "laws"}, indent=1))


if __name__ == "__main__":
    {"rules": rules, "search": search, "neutral": neutral}[sys.argv[1]](*sys.argv[2:])
