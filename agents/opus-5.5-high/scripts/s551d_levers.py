# ruff: noqa: E501
"""551D40AD725A, degree-7 point of 551d-real: the second lever (task 551d-levers).

Search on the zero set of F = D = 0 of the stored W (degree 7) for points where the forces come out with nothing fitted and m_S from proton dimension 5.
  rules   CERT DIR OUT.json                 which vevs enter which pair mass; first derivatives of all pair masses and of D1, D2 along the flat directions
  search  CERT DIR THR.json OUT.json [N]    local search in the support (S) and with fields outside it allowed (O), N draws per law (default 4); checks at the best points
  pareto  CERT DIR THR.json A2.json OUT.json [N] [ITERS]   search with every check but the neutrinos in the cost; stores vevs and W
  front   CERT DIR PARETO.json OUT.json    Pareto set, fields per check, monomials of the Dirac coupling
  pulls   CERT DIR THR.json A2.json PARETO.json OUT.json [K,K]      joint shares and logarithmic derivatives at the named points
  longgrid CERT DIR THR.json A2.json PARETO.json OUT.json [TOP]     the stored points judged with m_S up to 10^TOP GeV
  recertify CERT DIR THR.json A2.json PARETO.json OUT.json QUOTED.json [K,K]   the stored points corrected to zeros of W exactly as stored; QUOTED holds everything needed to check them
  neutral CERT DIR OUT.json [N]             odd neutral states: charges under the unbroken U(1), eaten directions removed, massless states and Dirac couplings in 40 digits
The zero set, the masses and the checks are those of s551d_unify.py / s551d_checks.py. Stops above 190 MB of private bytes.
"""

import functools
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


# ---------------------------------------------------------------- everything in the cost (fifth part)
@functools.cache
def tensors(cert_path, out):
    return s.load_tensors(cert_path, out)


class Fast:
    """The per-draw part of s551d_checks.count in double precision (no neutral sector): pair masses, mu, top, Yukawas, proton dimension 5 and 6."""

    def __init__(self, cert_path, out, cut=7, on=None):
        """cut: largest total degree of the mass terms kept (7: consistent with the zero; up to 10 only to see how much the next orders move the numbers). on: fields allowed to be nonzero."""
        _, _, _, _, rows, shape, par, _, keep, _, deg, exact = tensors(cert_path, out)
        wide = max(5, cut - 2)
        keep = keep.copy()
        keep[list(u.DROP)] = False
        ok = lambda a: deg[a] <= cut and keep[a] and (deg[a] > 4 or abs(np.nan_to_num(exact[a])) > 1e-9) and (on is None or set(rows[a][4]) <= on)  # noqa: E731
        self.sel = np.array([a for a in range(len(rows)) if ok(a)])
        self.nrows, self.shape, self.par = len(rows), shape, par
        self.nm = [rows[a][0] for a in self.sel]
        self.ent = [tuple(int(t) for t in np.unravel_index(rows[a][1], shape[rows[a][0]])) for a in self.sel]
        self.pos = np.array([list(rows[a][4]) + [N] * (wide - len(rows[a][4])) for a in self.sel], int)
        self.fix = np.array([exact[a] if deg[a] <= 4 else np.nan for a in self.sel])
        self.c6 = [k for k, a in enumerate(self.sel) if rows[a][0] in ("Moctet", "MW3") and tuple(rows[a][4]) == u.IB]
        self.top = [int(np.unravel_index(e, shape["yu"])[2]) for a, (n, e, k, _fl, _row) in enumerate(rows) if n == "yu" and k == 0 and abs(np.nan_to_num(exact[a])) > 1e-9][0]
        with gzip.open(Path(out) / "check_terms.json.gz", "rt", encoding="utf8") as h:
            tt = json.load(h)
        l2, r2 = tt["legs"], tt["rows"]
        self.sh2 = {t_: tuple(len(a) for a in l2[t_]) for t_ in l2}
        tab, f62 = s.exact_table(), np.array(bt.setup(cert_path)[2])
        self.n2 = len(r2)
        sel2, ent2, pos2, fix2, nm2 = [], [], [], [], []
        for a, (n, e, k, _fl, kp, row) in enumerate(r2):
            d = len(self.sh2[n]) + k
            if n not in ("A", "Ap", "B", "Bp", "F", "R") or d > cut or not kp or not (on is None or set(row) <= on):
                continue
            idx = tuple(int(t_) for t_ in np.unravel_index(e, self.sh2[n]))
            ex = np.nan
            if d <= 4:
                ex = tab.get(tuple(sorted([l2[n][q][i][1] for q, i in enumerate(idx)] + f62[row].tolist())), np.nan)
                if not abs(np.nan_to_num(ex)) > 1e-9:
                    continue
            sel2.append(a)
            ent2.append(idx)
            pos2.append(list(row) + [N] * (wide - len(row)))
            fix2.append(ex)
            nm2.append(n)
        self.sel2, self.ent2, self.pos2, self.fix2, self.nm2 = np.array(sel2), ent2, np.array(pos2, int), np.array(fix2), nm2

    def coefs(self, law, dr):
        """The coefficients of draw dr of s551d_checks.count (same generator, same order), with the computed octet/W3 coefficient."""
        rng = u.RNG(7740 + dr)
        u1, phase = rng.uniform(0, 1, self.nrows), rng.uniform(0, 2 * np.pi, self.nrows)
        u2, ph2 = rng.uniform(0, 1, self.n2), rng.uniform(0, 2 * np.pi, self.n2)
        md = (lambda x: 0.5 + x) if law == "A" else (lambda x: 3.0 ** (2 * x - 1))
        co = np.where(np.isnan(self.fix), (md(u1) * np.exp(1j * phase))[self.sel], self.fix)
        co[self.c6] = C6
        co2 = np.where(np.isnan(self.fix2), (md(u2) * np.exp(1j * ph2))[self.sel2], self.fix2)
        return co, co2

    def group(self, nm, ent, key):
        if not hasattr(self, key):
            g = {n: [k for k, a in enumerate(nm) if a == n] for n in dict.fromkeys(nm)}
            setattr(self, key, {n: (np.array(ks), tuple(np.array([ent[k] for k in ks]).T)) for n, ks in g.items()})
        return getattr(self, key)

    def eval(self, v, cc):
        co, co2 = cc
        ve = np.append(v, 1.0)
        val = co * ve[self.pos].prod(1)
        ten = {t_: np.zeros(self.shape[t_], complex) for t_ in self.shape}
        for nm, (ks, ix) in self.group(self.nm, self.ent, "g1").items():
            np.add.at(ten[nm], ix, val[ks])
        val2 = co2 * ve[self.pos2].prod(1)
        t2 = {t_: np.zeros(self.sh2[t_], complex) for t_ in ("A", "Ap", "B", "Bp", "F", "R")}
        for nm, (ks, ix) in self.group(self.nm2, self.ent2, "g2").items():
            np.add.at(t2[nm], ix, val2[ks])
        out, light, fam = {}, {}, {}
        for name, typ in (("MQ", "Q"), ("Md", "d"), ("Me", "e"), ("ML", "L")):
            bl = s.blocks(self.par, name)
            fp = next(p for p, (r, c_) in bl.items() if len(c_) - len(r) == 3)
            fam[typ] = fp
            r, c_ = bl[fp]
            m = []
            if len(r):
                _, sv, vh = np.linalg.svd(ten[name][np.ix_(r, c_)])
                light[typ] = (c_, vh[len(r):].conj().T)
                m = sv.tolist()
            else:
                light[typ] = (c_, np.eye(3))
            r2_, c2_ = bl[1 - fp]
            if name == "ML":
                uu, sv, vh = np.linalg.svd(ten[name][np.ix_(r2_, c2_)])
                hd, hu = (c2_, vh[-1].conj()), (r2_, uu[:, -1].conj())
                out["mu"] = float(sv[-1] * s.MS)
                out["top weight"] = float(abs(hu[1][list(r2_).index(self.top)]) ** 2) if self.top in r2_ else 0.0
                m += sv[:-1].tolist()
            elif len(r2_):
                m += np.linalg.svd(ten[name][np.ix_(r2_, c2_)], compute_uv=False).tolist()
            out[typ] = np.sort(np.array(m)) * s.MS
        out["W3"], out["octet"] = np.abs(2 * ten["MW3"]).ravel() * s.MS, np.abs(2 * ten["Moctet"]).ravel() * s.MS
        ucol = np.flatnonzero(self.par["yu"][1] == np.bincount(self.par["yu"][1]).argmax())
        (qc, lq), (dc, ld), (ec, le_), (lc, ll) = light["Q"], light["d"], light["e"], light["L"]
        yu = np.einsum("abk,ai,k->ib", ten["yu"][np.ix_(qc, ucol, hu[0])], lq, hu[1])
        yd = np.einsum("abk,ai,bj,k->ij", ten["yd"][np.ix_(qc, dc, hd[0])], lq, ld, hd[1])
        ye = np.einsum("abk,ai,bj,k->ij", ten["ye"][np.ix_(lc, ec, hd[0])], ll, le_, hd[1])
        rot = {}
        for nm, y in (("yu", yu), ("yd", yd), ("ye", ye)):
            a_, sv_, b_ = np.linalg.svd(y)
            od = np.argsort(sv_)
            out[nm] = np.sort(sv_)[-3:]
            rot[nm] = (a_[:, od].conj(), b_[od].conj().T)
        rr, c_ = s.blocks(self.par, "Md")[1 - fam["d"]]
        ua, st, vbh = np.linalg.svd(ten["Md"][np.ix_(rr, c_)])
        order = np.argsort(st)
        ua, st, vbh = ua[:, order], st[order], vbh[order]
        a_t = t2["A"] + t2["A"].transpose(1, 0, 2) * (1 - np.eye(3))[:, :, None]
        f_t = t2["F"] + t2["F"].transpose(1, 0, 2, 3) * (1 - np.eye(3))[:, :, None, None]
        zz = {"A": np.einsum("abd,ds->abs", a_t, ua.conj()), "Ap": np.einsum("ued,eb,ds->ubs", t2["Ap"], le_, ua.conj()), "B": np.einsum("qld,la,sd->qas", t2["B"], ll, vbh.conj()),
              "Bp": np.einsum("ucd,ca,sd->uas", t2["Bp"], ld, vbh.conj()), "F": np.einsum("abcl,lm->abcm", f_t, ll), "R": np.einsum("uvde,da,eb->uvab", t2["R"], ld, le_), "S": np.maximum(st, 1e-15),
              "qu": rot["yu"][0], "ur": rot["yu"][1], "dr": rot["yd"][1], "le": rot["ye"][0], "er": rot["ye"][1], "yd": out["yd"], "ye": out["ye"]}
        p5, p6, _ = ck.proton(zz)
        out["need"], out["p6"] = 10 + p5 / 2, p6
        out["light L, H_u"] = (ll, hu[1])                                    # for the neutral sector (551d-joint)
        return out


MARGIN = 0.05


def judge(o, fa, free_mu):
    """Violations (forces in 1/alpha, the others in decades) and the items, with one m_S of the grid for forces, dimension 5 and mu. o: output of Fast.eval or the same numbers from count."""
    p6_ = {t_: np.asarray(o[t_], float) for t_ in u.T6}
    lms = np.log10(ck.FMS)
    viol = {}
    floors = min(float(np.log10(p6_[t_].min() / u.FLOOR[t_])) for t_ in u.T6)
    viol["8 pairs"] = max(0.0, -floors) + max(0.0, 6.0 - float(np.log10(p6_["octet"].min())))
    mj = np.abs(ck.total(fa, p6_)).max(2).min(0) if floors > -50 else np.full(len(lms), 9.0)          # least miss over x at each m_S
    need, lmu = float(o["need"]), float(np.log10(max(o["mu"], 1e-300)))
    lo = max(need, lmu) if not free_mu else need
    ok = lms >= lo - 1e-9
    if ok.any():
        j = int(np.flatnonzero(ok)[np.argmin(mj[ok])])
        viol["4-5 forces"], ms_used = max(0.0, float(mj[j]) - 0.5 + MARGIN), float(lms[j])
        short = 0.0
    else:
        j = len(lms) - 1
        viol["4-5 forces"], ms_used, short = max(0.0, float(mj[j]) - 0.5 + MARGIN), float(lms[j]), lo - float(lms[-1])
    viol["6 dimension 5"] = max(0.0, need - 12.0) + (max(0.0, need - float(lms[-1])) if need > lmu or free_mu else 0.0)
    viol["3 mu"] = 0.0 if free_mu else max(0.0, lmu - max(float(lms[-1]), 0)) if short and lmu >= need else 0.0
    viol["7 dimension 6"] = max(0.0, float(o["p6"]) + MARGIN)
    up, dn, lep = (np.asarray(o[k], float) for k in ("yu", "yd", "ye"))
    lg = lambda a, b: float(np.log10(max(a, 1e-300) / max(b, 1e-300)))  # noqa: E731
    viol["9 top"] = max(0.0, -lg(up[2] * o["top weight"] ** 0.5, 0.4)) + max(0.0, -lg(up[2], 0.4))
    viol["10 up"] = max(0.0, lg(up[1], 0.03 * up[2])) + max(0.0, lg(up[0], 1e-3 * up[2])) + max(0.0, -lg(up[0], 1e-7 * up[2]))
    viol["11 bottom/top"] = max(0.0, -lg(dn[2], 1e-3 * up[2])) + max(0.0, lg(dn[2], 0.6 * up[2]))
    viol["12 tau/bottom"] = max(0.0, -lg(lep[2], 0.1 * dn[2])) + max(0.0, lg(lep[2], 10 * dn[2]))
    viol = {k: min(v_, 30.0) for k, v_ in viol.items()}
    items = {"3": bool(not free_mu and lmu <= ms_used + 1e-9), "4-5": bool(mj[j] <= 0.5 and not short), "6": bool(need <= min(12.0, ms_used + 1e-9)), "7": bool(o["p6"] <= 0), "8": viol["8 pairs"] == 0,
             "9": bool(up[2] * o["top weight"] ** 0.5 >= 0.4 and up[2] >= 0.4), "10": bool(up[2] > 0 and up[1] <= 0.03 * up[2] and 1e-7 * up[2] <= up[0] <= 1e-3 * up[2]),
             "11": bool(1e-3 <= dn[2] / max(up[2], 1e-300) <= 0.6), "12": bool(dn[2] > 0 and 0.1 <= lep[2] / dn[2] <= 10)}
    cost = 2 * viol["4-5 forces"] + 2 * short + sum(v_ for k, v_ in viol.items() if k != "4-5 forces")
    return cost, items, {"miss at the m_S used": float(mj[j]), "log10 m_S used": ms_used, "need": need, "log10 mu": lmu, "p6": float(o["p6"]), "violations": viol}


def descend2(z, cost, v, iters, rng):
    """Local descent of cost(v) on the zero set: gradient steps by finite differences along the flat directions, and random flat steps."""
    f = cost(v)
    b = flat(z, v, 1e-6)
    for it in range(iters):
        if it % 15 == 0 and b.shape[1]:
            eps = 1e-6
            gr = np.array([(cost(v + eps * (b[:N, k] + 1j * b[N:, k])) - f) / eps for k in range(b.shape[1])])
            trial = [(sz, -(b @ gr) / np.linalg.norm(gr)) for sz in (0.1, 0.03, 0.01, 0.003, 0.001, 3e-4, 1e-4)] if np.isfinite(gr).all() and np.linalg.norm(gr) > 0 else []
        else:
            d = b @ rng.normal(size=b.shape[1])
            trial = [(10 ** rng.uniform(-4, -1), d / np.linalg.norm(d))]
        for sz, d in trial:
            w, _, ok = z.solve(v + sz * (d[:N] + 1j * d[N:]), tol=2e-15, iters=25)
            if not ok or np.abs(w).max() > u.BOUND:
                continue
            g = cost(w)
            if g < f - 1e-9:
                v, f = w, g
                b = flat(z, v, 1e-6)
                break
        if f == 0:
            break
        bt.guard()
    return v, f


def w_of(z):
    return {"monomials (exponents of the 62 fields, sparse: [[position, power], ...])": z.cert["W"]["exponents"], "coefficients (re, im) as stored in the certificate": z.cert["W"]["coefficients"]}


def pareto(cert_path, out, thr, a2_path, dest, draws="4", iters="250"):
    import mpmath as mp

    draws, iters = int(draws), int(iters)
    z, names, w = start(cert_path, out)
    rule = json.loads((Path(__file__).resolve().parents[1] / "data" / "s551d_levers_zero_rule.json").read_text())
    u.DROP.update(r[0] for r in rule["rows"] if r[5] == "zero")
    fast = Fast(cert_path, out)
    cnt = u.Count(cert_path, out)
    fa = ck.base_grid(2) - u.thr_shift(thr)
    v0 = z.v0
    a2 = np.array([complex(float(a), float(b)) for a, b in json.loads(Path(a2_path).read_text())["v (re, im), 45 digits"]])
    off_s = np.flatnonzero(v0 == 0)
    off_o = sorted({names.index(n) for n in FORCED} | {i for i in range(N) if abs(z.q[i] @ w) > 1e-9})
    all_cc = {(law, dr): fast.coefs(law, dr) for law in ("A", "B") for dr in range(draws)}
    # control of the double-precision copy against count, stored point, draw 0 of law A
    o_c = cnt.run(None, 1, 0, "A", False)
    o_f = fast.eval(v0, all_cc[("A", 0)])
    ctl = {"need": [o_c["need"], o_f["need"]], "p6": [o_c["consistent"]["p6"], o_f["p6"]], "mu GeV": [o_c["mu GeV"], o_f["mu"]], "y_t": [o_c["yu"][2], float(o_f["yu"][2])], "up/top": [o_c["yu"][0] / o_c["yu"][2], float(o_f["yu"][0] / o_f["yu"][2])],
           "tau/bottom": [o_c["ye"][2] / o_c["yd"][2], float(o_f["ye"][2] / o_f["yd"][2])], "lightest d": [min(o_c["d"]) * s.MS, float(o_f["d"].min())], "top weight": [o_c["top weight"], o_f["top weight"]]}
    say("control, count against the double-precision copy:", json.dumps(ctl))
    assert all(abs(a - b) <= 1e-5 * max(abs(a), abs(b), 1e-30) or abs(a - b) < 1e-6 for a, b in ctl.values()), "the double-precision copy does not reproduce count"
    res = {"label": "W real to degree 5, degree-7 point of 551d-real @ d30f8c98", "zero-rule terms removed from the mass lists": len(u.DROP), "control of the double-precision copy (count, copy)": ctl, "fields": names,
           "W": w_of(z), "points": []}
    b0 = abs(np.prod(v0[list(u.IB)]))
    for law in ("A", "B"):
        for dr in range(draws):
            cc = all_cc[(law, dr)]
            for mode, off in (("S", off_s), ("O", off_o)):
                set_off(z, off)
                for ver, free_mu in (("M1: mu below m_S", False), ("M2: mu free, one more chosen number", True)):
                    rng = u.RNG(7830 + 100 * dr + (law == "B") * 10 + (mode == "O") * 2 + free_mu)

                    def cost(v, cc=cc, free_mu=free_mu):
                        try:
                            return judge(fast.eval(v, cc), fa, free_mu)[0]
                        except np.linalg.LinAlgError:
                            return 1e9

                    starts = [("A2", a2), ("stored point", v0)]
                    v1, fr, _, _ = u.lower_b(z, v0, 10.0**13.7 / s.MS / 2 / abs(C6), u.IB[2])
                    if fr == 1:
                        starts.append(("line, octet at 1e13.7 GeV", v1))
                    bf = flat(z, a2, 1e-6)
                    for k in range(3):
                        d = bf @ rng.normal(size=bf.shape[1])
                        wv, _, ok = z.solve(a2 + 0.1 * (d[:N] + 1j * d[N:]) / np.linalg.norm(d), tol=2e-15, iters=40)
                        if ok and np.abs(wv).max() <= u.BOUND:
                            starts.append((f"A2 displaced {k}", wv))
                    best = None
                    for tag, vs in starts:
                        v, f = descend2(z, cost, vs, iters, rng)
                        if best is None or f < best[1]:
                            best = (v, f, tag)
                    v = best[0]
                    x, pot = z.certify(v, beta=complex(np.prod(v[list(u.IB)])))
                    xd = np.array([complex(t_) for t_ in x])
                    o1 = cnt.run(x, 1, dr, law, True)
                    io = u.items_of(o1, fa, fast.eval(xd, cc))
                    of = {t_: io["pairs"][t_] for t_ in u.T6} | {"need": o1["need"], "mu": o1["mu GeV"], "p6": o1["consistent"]["p6"], "yu": o1["yu"], "yd": o1["yd"], "ye": o1["ye"], "top weight": o1["top weight"]}
                    c_mp, items, info = judge(of, fa, free_mu)
                    nu = o1["consistent"]
                    nuv = max(nu["nu eV"][-1] if nu["nu eV"] else 0, nu["Dirac eV"])
                    items["13"] = bool(0.03 <= nuv <= 0.5)
                    share = np.mean([[b_ for b_ in judge(fast.eval(xd, all_cc[k]), fa, free_mu)[1].values()] for k in all_cc], 0)
                    mp.mp.dps = 50
                    pt = {"law": law, "draw": dr, "set": mode, "version": ver, "best start": best[2], "cost in the search": best[1], "cost in 40 digits": c_mp, "V in 50 digits": pot, "certified (V < 1e-50)": bool(pot < 1e-50),
                          "items with one m_S (3, 4-5, 6, 7, 8, 9, 10, 11, 12, 13)": items, "passed of 3 to 12": int(sum(v_ for k, v_ in items.items() if k != "13")), "chosen numbers": 4 if free_mu else 3, "numbers": info,
                          "share of the draws in which each item passes at this point (3 to 12, double precision)": dict(zip(list(items)[:9], share.round(3).tolist(), strict=True)),
                          "items of the base definition": io["items"], "ratios": io["ratios"], "pairs log10 GeV": io["pairs log10 GeV"], "N without mass": nu["N without mass"], "Dirac eV": nu["Dirac eV"], "seesaw nu eV": nu["nu eV"],
                          "lightest massive N GeV": nu["lightest massive N GeV"], "largest vev": float(np.abs(xd).max()), "distance from the stored point": float(np.linalg.norm(xd - v0)), "fields on": int((np.abs(xd) > 0).sum()),
                          "|b| over the stored |b|": float(abs(np.prod(xd[list(u.IB)])) / b0), "vevs that changed by more than a factor 2": {names[i]: [float(abs(v0[i])), float(abs(xd[i]))] for i in range(N) if abs(xd[i]) > 0 and not 0.5 < abs(xd[i]) / max(abs(v0[i]), 1e-300) < 2},
                          "v (re, im), 45 digits": [[mp.nstr(mp.re(t_), 45), mp.nstr(mp.im(t_), 45)] for t_ in x]}
                    res["points"].append(pt)
                    say(law, dr, mode, ver[:2], "start", best[2], "cost", round(best[1], 3), round(c_mp, 3), "V", f"{pot:.1e}", "items", "".join(str(int(b_)) for b_ in items.values()), "miss", round(info["miss at the m_S used"], 3), "mS", info["log10 m_S used"],
                        "need", round(info["need"], 2), "mu", round(info["log10 mu"], 2), "p6", round(info["p6"], 2), "Dirac", f"{nu['Dirac eV']:.2e}")
                    Path(dest).write_text(json.dumps(res, default=float) + "\n", encoding="utf8", newline="\n")
    say("pareto done")


def front(cert_path, out, pareto_path, dest):
    """Pareto set of the stored end points, which fields enter which check (selection rules), and the Dirac coupling of the unprotected N by monomial at three points."""
    import mpmath as mp

    z, names, w = start(cert_path, out)
    res = json.loads(Path(pareto_path).read_text(encoding="utf8"))
    pts = res["points"]
    keys = ["3", "4-5", "6", "7", "8", "9", "10", "11", "12"]
    vec = [tuple(bool(p["items with one m_S (3, 4-5, 6, 7, 8, 9, 10, 11, 12, 13)"][k]) for k in keys) for p in pts]
    dom = lambda a, b: all(x >= y for x, y in zip(vec[a], vec[b], strict=True)) and pts[a]["chosen numbers"] <= pts[b]["chosen numbers"] and (vec[a] != vec[b] or pts[a]["chosen numbers"] < pts[b]["chosen numbers"])  # noqa: E731
    par = [k for k in range(len(pts)) if pts[k]["certified (V < 1e-50)"] and not any(dom(a, k) for a in range(len(pts)) if a != k)]
    seen, front_ = set(), []
    for k in par:
        sig_ = (vec[k], pts[k]["chosen numbers"])
        if sig_ in seen:
            continue
        seen.add(sig_)
        same = [a for a in par if (vec[a], pts[a]["chosen numbers"]) == sig_]
        p = pts[k]
        front_.append({"passes": [x for x, y in zip(keys, vec[k], strict=True) if y], "fails": [x for x, y in zip(keys, vec[k], strict=True) if not y], "passed of 3 to 12": sum(vec[k]), "chosen numbers": p["chosen numbers"], "points with this pattern": len(same),
                       "example (index in the file, law, draw, set)": [k, p["law"], p["draw"], p["set"]], "numbers": p["numbers"], "share of draws at the example": p["share of the draws in which each item passes at this point (3 to 12, double precision)"],
                       "Dirac eV": p["Dirac eV"], "N without mass": p["N without mass"]})
    out_ = {"label": res["label"], "end points": len(pts), "certified": int(sum(p["certified (V < 1e-50)"] for p in pts)), "Pareto set (patterns)": sorted(front_, key=lambda f: -f["passed of 3 to 12"]),
            "how often each item passes over the end points": {k: float(np.mean([v_[i] for v_ in vec])) for i, k in enumerate(keys)},
            "pairs of items that never pass together": [[a, b] for i, a in enumerate(keys) for j, b in enumerate(keys) if i < j and any(v_[i] for v_ in vec) and any(v_[j] for v_ in vec) and not any(v_[i] and v_[j] for v_ in vec)]}
    fd6 = [k for k in range(len(pts)) if vec[k][1] and vec[k][2] and vec[k][3]]
    out_["points with forces, dimension 5 and dimension 6 together, nothing fitted"] = [[k, pts[k]["law"], pts[k]["draw"], pts[k]["set"], pts[k]["version"][:2], sum(vec[k]), pts[k]["numbers"]["miss at the m_S used"]] for k in fd6]
    # selection rules: fields of the support in the terms of each check
    with gzip.open(Path(out) / "tensor_terms.json.gz", "rt", encoding="utf8") as h:
        tt = json.load(h)
    on = set(np.flatnonzero(z.v0 != 0).tolist())
    par_ = {t_: [np.array([p_ for _, _, p_ in lg]) for lg in tt["legs"][t_]] for t_ in tt["legs"]}
    hb = s.blocks(par_, "ML")
    fpar = next(p_ for p_, (r, c_) in hb.items() if len(c_) - len(r) == 3)
    use = {}
    for n, e, k, _fl, row in tt["rows"]:
        if n not in ("MQ", "ML", "yu", "yd", "ye", "MW3") or len(tt["legs"][n]) + k > 7 or not row or not set(row) <= on:
            continue
        idx = np.unravel_index(e, tuple(len(a) for a in tt["legs"][n]))
        tag = n if n != "ML" else ("ML, Higgs block (mu)" if par_["ML"][0][idx[0]] != fpar else "ML, family block")
        use.setdefault(tag, set()).update(row)
    out_["fields of the support in the terms of"] = {t_: sorted(names[i] for i in f_) for t_, f_ in use.items()}
    lever = {names.index("(48, 0)"), names.index("(56, 0)")}
    out_["of the two lever fields (48,0) and (56,0), which enter"] = {t_: sorted(names[i] for i in f_ & lever) for t_, f_ in use.items()}
    out_["fields shared by the Higgs block of ML and the up Yukawa"] = sorted(names[i] for i in use.get("ML, Higgs block (mu)", set()) & use.get("yu", set()))
    # the Dirac coupling of the unprotected N by monomial
    c, cert, f62, x_, _ = bt.setup(cert_path)
    with gzip.open(Path(out) / "check_terms.json.gz", "rt", encoding="utf8") as h:
        tc = json.load(h)
    l2, r2 = tc["legs"], tc["rows"]
    a_map = np.linalg.lstsq(c.q[f62].astype(float), z.q, rcond=None)[0]
    n_states = [i for _, i, _ in l2["MN"][0]]
    qv = np.array([float(c.q[i].astype(float) @ a_map @ w) for i in n_states])
    neu = np.flatnonzero(np.abs(qv) < 1e-9 * np.abs(qv).max())
    tab, fa_ = s.exact_table(), np.array(f62)
    shy = tuple(len(a) for a in l2["yn"])
    fast = Fast(cert_path, out)
    ops, _ = s.hidden_ops(c)
    pos, npos = {t_: k for k, t_ in enumerate(f62)}, {i: k for k, i in enumerate(n_states)}
    named = {"stored point": z.v0}
    for k in sorted({f["example (index in the file, law, draw, set)"][0] for f in out_["Pareto set (patterns)"][:2]} | set(fd6[:1])):
        named[f"end point {k}"] = np.array([complex(float(a), float(b)) for a, b in pts[k]["v (re, im), 45 digits"]])
    out_["Dirac coupling of the massless neutral N, by monomial"] = {}
    mp.mp.dps = 40
    for tag, v in named.items():
        rng = u.RNG(7840)
        m, terms_ = np.zeros((len(n_states),) * 2, complex), []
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
                co = (0.5 + rng.uniform()) * np.exp(1j * rng.uniform(0, 2 * np.pi))
            if n == "MN":
                m[idx] += co * val
            elif val != 0:
                terms_.append((idx, co * val, row))
        m = m + m.T
        gold = []
        for pair in ops.values():
            for lk in pair.values():
                g = np.zeros(len(npos), complex)
                for a, b, zz in lk:
                    if a in npos and b in pos:
                        g[npos[a]] += zz * v[pos[b]]
                if np.abs(g).max() > 1e-12:
                    gold.append(g)
        g = np.array(gold)[:, neu]
        g = g[np.abs(g).max(1) > 1e-12]
        pn = np.linalg.svd(g.conj())[2][int(np.linalg.matrix_rank(g, 1e-9)):].conj().T
        pm = mp.matrix(pn.tolist())
        _, sv_, vv = mp.svd_c(pm.T * mp.matrix(m[np.ix_(neu, neu)].tolist()) * pm)
        n0 = np.zeros(len(n_states), complex)
        n0[neu] = pn @ np.array([complex(vv[vv.rows - 1, j]) for j in range(vv.cols)]).conj()
        o = fast.eval(v, fast.coefs("A", 0))
        del o
        contrib = {}
        for idx, cv, row in terms_:
            if abs(n0[idx[2]]) < 1e-14:
                continue
            key = tuple(sorted(row))
            contrib[key] = contrib.get(key, 0) + abs(cv * n0[idx[2]])
        topc = sorted(contrib.items(), key=lambda t_: -t_[1])[:6]
        out_["Dirac coupling of the massless neutral N, by monomial"][tag] = {"least singular values of the neutral block, string units": [float(t_) for t_ in sv_][-3:][::-1], "weight of the massless state by N state (largest four)": sorted(((float(abs(n0[k]) ** 2), int(k)) for k in neu), reverse=True)[:4],
                                                                             "largest contributions to L H_u N before the projection on the light L and H_u: [vevs, size]": [[[names[i] for i in key], float(val_)] for key, val_ in topc]}
        say(tag, json.dumps(out_["Dirac coupling of the massless neutral N, by monomial"][tag]))
        bt.guard()
    Path(dest).write_text(json.dumps(out_, indent=1, default=float) + "\n", encoding="utf8", newline="\n")


def pulls(cert_path, out, thr, a2_path, pareto_path, dest, which="28,23"):
    """No search: the stored point, A2 and named end points judged by one rule over the 8 draws (joint shares), and the logarithmic derivatives of the checked numbers in each vev."""
    z, names, w = start(cert_path, out)
    root = Path(__file__).resolve().parents[1] / "data"
    zero = [r[0] for r in json.loads((root / "s551d_levers_zero_rule.json").read_text())["rows"] if r[5] == "zero"]
    ms_all = u.Masses(cert_path, out)
    u.DROP.update(zero)
    fast = Fast(cert_path, out)
    fa = ck.base_grid(2) - u.thr_shift(thr)
    rd = lambda v_: np.array([complex(float(a), float(b)) for a, b in v_])  # noqa: E731
    pts = json.loads(Path(pareto_path).read_text(encoding="utf8"))["points"]
    named = {"stored point": z.v0, "A2": rd(json.loads(Path(a2_path).read_text())["v (re, im), 45 digits"])}
    named |= {f"end point {k}": rd(pts[int(k)]["v (re, im), 45 digits"]) for k in which.split(",")}
    draws = {(law, d): fast.coefs(law, d) for law in ("A", "B") for d in range(4)}
    res = {"zero-rule rows: were they in the mass table before, are they in it after": [[int(a in ms_all.sel), int(a in fast.sel)] for a in zero], "points": {}}
    quant = {"up": lambda o: o["yu"][0], "charm": lambda o: o["yu"][1], "mu": lambda o: o["mu"], "Q": lambda o: o["Q"][0], "octet": lambda o: o["octet"][0], "tau/bottom": lambda o: o["ye"][2] / o["yd"][2],
             "L1": lambda o: o["L"][0], "L2": lambda o: o["L"][1], "L3": lambda o: o["L"][2], "d1": lambda o: o["d"][0], "rate6": lambda o: 10.0 ** o["p6"]}
    for tag, v in named.items():
        per = {}
        for k, cc in draws.items():
            o = fast.eval(v, cc)
            c1, i1, n1 = judge(o, fa, False)
            _, i2, n2 = judge(o, fa, True)
            per[f"{k[0]} {k[1]}"] = {"M1": i1, "M2": i2, "miss M1, M2": [n1["miss at the m_S used"], n2["miss at the m_S used"]], "m_S M1, M2": [n1["log10 m_S used"], n2["log10 m_S used"]], "need": o["need"], "log10 mu": float(np.log10(o["mu"])), "p6": o["p6"], "up/top": float(o["yu"][0] / o["yu"][2]), "tau/bottom": float(o["ye"][2] / o["yd"][2])}
        al = lambda ver, ks, per=per: float(np.mean([all(q[ver][k] for k in ks) for q in per.values()]))  # noqa: E731
        info = {"by draw": per, "share: forces": al("M2", ["4-5"]), "share: forces, dimension 5 and 6": al("M2", ["4-5", "6", "7"]), "share: 3 to 12 except forces": al("M1", ["3", "6", "7", "8", "9", "10", "11", "12"]),
                "share: 3 to 12 except mu and up": al("M2", ["4-5", "6", "7", "8", "9", "11", "12"])}
        cc = draws[("A", 0)]
        o0 = fast.eval(v, cc)
        ld = {}
        for i in np.flatnonzero(np.abs(v) > 1e-12):
            vv = v.copy()
            vv[i] *= 1 + 1e-4
            o = fast.eval(vv, cc)
            for q, f in quant.items():
                d = float(np.log(f(o) / f(o0)) / np.log(1 + 1e-4)) if f(o0) > 0 and f(o) > 0 else 0.0
                if abs(d) > 0.2:
                    ld.setdefault(q, {})[names[i]] = round(d, 2)
        info["d ln(quantity) / d ln(vev), one vev at a time, draw 0 of law A"] = ld
        set_off(z, np.flatnonzero(z.v0 == 0) if tag != "end point 23" else np.flatnonzero(np.abs(v) < 1e-12))
        b = flat(z, v, 1e-6)
        mono_ = [names.index(n) for n in ("(3, 0)", "(35, 1)", "(60, 0)", "(80, 0)")]
        g = np.array([sum((b[i, k] + 1j * b[N + i, k]) / v[i] for i in mono_).real for k in range(b.shape[1])])
        info["Dirac monomial (3,0)(35,1)(60,0)(80,0): size, largest d ln / d(unit flat step)"] = [float(abs(np.prod(v[mono_]))), float(np.linalg.norm(g))]
        info["vevs of (60,0) and (80,0)"] = [float(abs(v[mono_[2]])), float(abs(v[mono_[3]]))]
        res["points"][tag] = info
        bt.guard()
    Path(dest).write_text(json.dumps(res, indent=1, default=float) + "\n", encoding="utf8", newline="\n")


def longgrid(cert_path, out, thr, a2_path, pareto_path, dest, top="14.0"):
    """No search: every stored end point and A2 judged again with the m_S grid continued to 10^top GeV (the grid of the base ends at 10^11.8), one m_S for forces, dimension 5 and mu."""
    root = Path(__file__).resolve().parents[1] / "data"
    u.DROP.update(r[0] for r in json.loads((root / "s551d_levers_zero_rule.json").read_text())["rows"] if r[5] == "zero")
    z, names, w = start(cert_path, out)
    fast = Fast(cert_path, out)
    short = ck.base_grid(2)
    n0 = len(ck.FMS)
    ck.FMS = 10 ** np.arange(3.4, float(top) + 0.01, 0.4)
    full = ck.base_grid(2)
    assert np.allclose(full[:, :n0], short), "the longer grid changes the old part"
    fa = full - u.thr_shift(thr)
    rd = lambda v_: np.array([complex(float(a), float(b)) for a, b in v_])  # noqa: E731
    pts = json.loads(Path(pareto_path).read_text(encoding="utf8"))["points"]
    cases = [("A2", rd(json.loads(Path(a2_path).read_text())["v (re, im), 45 digits"]), "A", 2)] + [(f"end point {k}", rd(p["v (re, im), 45 digits"]), p["law"], p["draw"]) for k, p in enumerate(pts)]
    draws = {(law, d): fast.coefs(law, d) for law in ("A", "B") for d in range(4)}
    res = {"m_S grid, log10 GeV": [3.4, float(np.log10(ck.FMS[-1]))], "points": {}}
    for tag, v, law, dr in cases:
        own = judge(fast.eval(v, draws[(law, dr)]), fa, False)
        every = [judge(fast.eval(v, c_), fa, False)[1] for c_ in draws.values()]
        res["points"][tag] = {"own draw": [law, dr], "items": own[1], "passed of 3 to 12": int(sum(own[1].values())), "numbers": {k: x for k, x in own[2].items() if k != "violations"},
                              "share of 8 draws: forces, mu, dimension 5 with one m_S": float(np.mean([e["3"] and e["4-5"] and e["6"] for e in every])), "the same and dimension 6": float(np.mean([e["3"] and e["4-5"] and e["6"] and e["7"] for e in every]))}
        bt.guard()
    Path(dest).write_text(json.dumps(res, indent=1, default=float) + "\n", encoding="utf8", newline="\n")


def recertify(cert_path, out, thr, a2_path, pareto_path, dest, quoted, which="28,23,26"):
    """Every stored point corrected to a zero of W exactly as stored in the certificate (70-digit coefficients); QUOTED: self-contained file of A2 and the named points."""
    import hashlib

    import mpmath as mp

    root = Path(__file__).resolve().parents[1] / "data"
    z, names, w = start(cert_path, out)
    u.DROP.update(r[0] for r in json.loads((root / "s551d_levers_zero_rule.json").read_text())["rows"] if r[5] == "zero")
    fast = Fast(cert_path, out)
    fa = ck.base_grid(2) - u.thr_shift(thr)
    pts = json.loads(Path(pareto_path).read_text(encoding="utf8"))["points"]
    a2 = json.loads(Path(a2_path).read_text())
    cases = [("A2", a2["v (re, im), 45 digits"], "A", 2, True)] + [(f"end point {k}", p["v (re, im), 45 digits"], p["law"], p["draw"], p["version"].startswith("M2")) for k, p in enumerate(pts)]
    res, keep = {}, {}
    for tag, vs, law, dr, free in cases:
        mp.mp.dps = 60
        x0 = [mp.mpc(mp.mpf(a), mp.mpf(b)) for a, b in vs]
        x0 = [t if abs(t) > mp.mpf(10) ** -30 else mp.mpc(0) for t in x0]
        d0 = np.array([complex(t) for t in x0])
        set_off(z, np.flatnonzero(d0 == 0))
        v_before = float(z.potential(x0)[3])
        x, _ = z.certify(d0, rounds=60)
        mp.mp.dps = 60
        f, dt, rt, pot = z.potential(x)
        d1 = np.array([complex(t) for t in x])
        cc = fast.coefs(law, dr)
        (_, i0, n0), (_, i1, n1) = judge(fast.eval(d0, cc), fa, free), judge(fast.eval(d1, cc), fa, free)
        res[tag] = {"V of the point as stored before, exact W": v_before, "V after the correction, exact W": float(pot), "largest |F|": float(max(abs(t) for t in f)), "largest |D| (unbroken U(1) left out)": float(max(abs(t) for t in dt)), "moved": float(np.linalg.norm(d1 - d0)),
                    "fields on": int((d1 != 0).sum()), "unbroken U(1)": z.unbroken, "items unchanged": i0 == i1, "largest change of the numbers judged": max(abs(n0[k] - n1[k]) for k in n0 if k != "violations")}
        keep[tag] = (x, law, dr)
        say(tag, json.dumps(res[tag]))
    Path(dest).write_text(json.dumps(res, indent=1) + "\n", encoding="utf8", newline="\n")
    mp.mp.dps = 60
    raw = Path(cert_path).read_bytes()
    st = lambda t: [mp.nstr(mp.re(t), 58), mp.nstr(mp.im(t), 58)]  # noqa: E731
    q = {"label": "W real to degree 5, degree-7 point of 551d-real @ d30f8c98", "source": {"branch": "opus-5.5-high/551d-real @ d30f8c98", "file": Path(cert_path).name, "sha256": hashlib.sha256(raw).hexdigest()},
         "fields (order of every list; name = (multiplet, component), 22 lattice charges)": z.cert["fields"], "D: Q (field, direction)": z.cert["Q"], "D: xi, 58 digits (sum of Q |v|^2 at the stored point of the source)": [mp.nstr(t, 58) for t in z.xi_mp],
         "D: direction of the unbroken hidden U(1) (no field of the support is charged; Q along it is rounding noise of 1e-17)": w.tolist(), "hidden root (to, from, coefficient)": z.cert["roots"], "W": z.cert["W"],
         "computed coefficient of the degree-6 octet and W3 mass term": C6, "points": {k: {"law": keep[k][1], "draw": keep[k][2], "v (re, im)": [st(t) for t in keep[k][0]]} for k in ["A2", *(f"end point {i}" for i in which.split(","))]}}
    Path(quoted).write_text(json.dumps(q) + "\n", encoding="utf8", newline="\n")


if __name__ == "__main__":
    {"rules": rules, "search": search, "neutral": neutral, "pareto": pareto, "front": front, "pulls": pulls, "longgrid": longgrid, "recertify": recertify}[sys.argv[1]](*sys.argv[2:])
