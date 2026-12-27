# ruff: noqa: E501, B023, B008, B007, F841
"""0D0A9B9832EE, character 41: second code for the point of real-w (task real-w-second). Part 2: masses, Yukawas, group, forces, proton, neutrinos.

Built on real_w_second.py and on my older second-code helpers (b565_second_*, s551d_*); imports nothing of the first code.
  bridge STORED.json EXPORT OUT CARRY   the stored table on the states of the committed field list, in the sign frame of the stored point (data/real_w_second_exact.json), the
                                        hidden generators solved from the table, and a certificate in my own format with the stored point
  terms  OUT                            mass, Yukawa, proton and neutrino terms to total degree 8 (rules G, S, H, P, N)
  group  OUT                            unbroken gauge generators at the point (whole algebra on full multiplets) and flat directions
  masses OUT EXPORT DRAWS               everything per draw of the unknown coefficients (laws A and B, drawn per hidden invariant), singular values with 50 digits
Mass matrices are written on component states: a row or a column is one state of the field list, so no convention between components of a multiplet enters.
Memory: stops itself above 190 MB of private bytes (b565_second_terms.guard).
"""

import gzip
import itertools
import json
import sys
import zlib
from collections import Counter, defaultdict
from math import log, pi
from pathlib import Path

import b565_second_terms as bt
import goldstone as gs
import mpmath as mp
import numpy as np
import real_w_second as rw
import s551d_checks as ck

s, be = ck.s, ck.be
FIELDS = "a2cubed_0D0A9B9832EE_fields.json"
EXACT = "real_w_second_exact.json"
bt.FIELDS, s.EXACT = FIELDS, EXACT
say, MS, VH = bt.say, s.MS, 174.0
DELTA_K = (-2.60025148, -2.56625087, -3.20762406)                       # colour, weak, hypercharge (class_thresholds.py, formula and integral)
EIGHT = ("F", "R", "MN", "yn")
NINE = ("MQ", "Mu", "Md", "Me", "ML", "MW3", "Moctet", "yu", "yd", "ye")


def point_bits():
    bt.FIELDS, s.EXACT = FIELDS, EXACT


def bridge(stored, export, out, carry):
    point_bits()
    out = Path(out)
    c, ex = bt.Content(), rw.load_export(export)
    names = ex["fields"]
    st, sign, group = rw.frame(c, ex, out)
    cr = json.loads((out / "cross_ident.json").read_text())
    sid, bit = cr["state of field number"], cr["sign of state"]
    _, cub, qua = rw.load_table(stored)
    tab = {"C3": [], "lambda": []}
    for key, part in (("C3", cub), ("lambda", qua)):
        for m, z in part:
            sts = [int(sid[a]) for a in m]
            tab[key].append([sts, float(z.real) * (-1) ** sum(bit[t] for t in sts)])
    # generators of the hidden roots, from the fresh table (same numbers as the stored one, in the frame of the labels)
    idf = json.loads((out / "fresh" / "ident.json").read_text())["state of field number"]
    g = np.load(out / "fresh" / "gens.npz")
    n = len(c.q)
    gens, info = [], {"largest imaginary part after one phase per root": 0.0, "largest |[E, E^T] - H| on the fields of the table": 0.0}
    lone = [st[nm] for nm in names if nm.startswith("77.")] + [i for i in range(n) if c.id[i][0] == c.id[st["77.0"]][0] and i not in [st[nm] for nm in names if nm.startswith("77.")]]
    pos = {nm: k for k, nm in enumerate(names)}
    their = {}
    for e in ex["roots"]:
        for a, b, v in e:
            their[(st.get(names[a]), st.get(names[b]))] = v * sign.get(names[a], 1) * sign.get(names[b], 1)
    mats = {}
    for ci, r in enumerate(c.hroots):
        ri = next(k for k, x in enumerate(c.allroots) if np.array_equal(x, r))
        e0 = g[f"g{ri}"]
        ph = e0.ravel()[np.argmax(np.abs(e0))]
        e0 = e0 / (ph / abs(ph))
        info["largest imaginary part after one phase per root"] = max(info["largest imaginary part after one phase per root"], float(np.abs(e0.imag).max()))
        e = np.zeros((n, n))
        for j, i in zip(*np.nonzero(np.abs(e0) > 1e-9), strict=True):
            e[idf[j], idf[i]] = e0[j, i].real
        mats[ci] = e
    # multiplet 77 enters no cubic or quartic, so the table does not give its links. They come from the weights; signs: the root matrices of the export where they exist, +1 for one
    # more (a redefinition of a field without vev), and the last one from [E(q), E(p)] = n E(p + q) with n read on the other multiplets.
    link = {(ci, j, i): their.get((j, i), their.get((i, j))) for ci, r in enumerate(c.hroots) for i in lone for j in lone if np.array_equal(c.q[j], c.q[i] + r)}
    info["links of multiplet 77: all, with a sign from the export"] = [len(link), sum(v_ is not None for v_ in link.values())]
    chain = [(a_, b_, s_) for a_ in link for b_ in link for s_ in link if a_[2] != b_[2] and a_[1] == b_[2] and s_[2] == a_[2] and s_[1] == b_[1]]   # x -p-> y -q-> z and x -(p+q)-> z
    assert len(chain) == 1, chain
    kp, kq, ks = chain[0]
    cm = mats[kq[0]] @ mats[kp[0]] - mats[kp[0]] @ mats[kq[0]]
    nn = float(np.vdot(mats[ks[0]], cm) / np.vdot(mats[ks[0]], mats[ks[0]]))
    info["[E(q), E(p)] = n E(p + q) on the multiplets of the table: n, residual"] = [nn, float(np.abs(cm - nn * mats[ks[0]]).max())]
    free = [k for k in (kp, kq, ks) if link[k] is None]
    for k in free[:-1]:
        link[k] = 1.0
    if free:
        k = free[-1]
        link[k] = link[kq] * link[kp] / nn if k == ks else nn * link[ks] / link[kq if k == kp else kp]
    info["links of multiplet 77 (root, to, from, value)"] = [[k[0], k[1], k[2], float(v_)] for k, v_ in link.items()]
    for (ci, j, i), v_ in link.items():
        mats[ci][j, i] = v_
    cm = mats[kq[0]] @ mats[kp[0]] - mats[kp[0]] @ mats[kq[0]]
    info["the same relation with multiplet 77 included: residual"] = float(np.abs(cm - nn * mats[ks[0]]).max())
    for ci, r in enumerate(c.hroots):
        e = mats[ci]
        info["largest |[E, E^T] - H| on the fields of the table"] = max(info["largest |[E, E^T] - H| on the fields of the table"], float(np.abs(e @ e.T - e.T @ e - np.diag(c.hw[:, ci])).max()))
        for sgn, m in ((1, e), (-1, e.T)):
            gens.append([(sgn * r).tolist(), [[int(j), int(i), float(m[j, i]), 0.0] for j, i in zip(*np.nonzero(m), strict=True)]])
    # their root matrices on the 49 against mine (after the signs of the labels): one sign per root
    cmp_ = []
    for e in ex["roots"]:
        ra = [(st.get(names[a]), st.get(names[b]), v * sign.get(names[a], 1) * sign.get(names[b], 1)) for a, b, v in e]
        hit = []
        for ch, links in gens:
            d = {(j, i): v for j, i, v, _ in links}
            if all((a, b) in d for a, b, _ in ra):
                hit.append(sorted({round(d[(a, b)] / v, 6) for a, b, v in ra}))
        cmp_.append(hit)
    info["root matrices of the export over my generators, link by link (one list per root; one number = equal up to that sign)"] = cmp_
    (bt.DATA / EXACT).write_text(json.dumps({"note": "0D0A9B9832EE: the stored cubic and quartic numbers of real_w_0D0A9B9832EE.json on the states of a2cubed_0D0A9B9832EE_fields.json (index of the state in that list), "
                                             "identified from the table alone (real_w_second.py table, cross) and put in the sign frame of the labels of the stored points; W = sum C3 phi^3/sym + 1.12 sum lambda phi^4/sym. "
                                             "generators: the hidden root generators solved from the gauge identities of the table, [charge of the root, [to, from, value, 0]].", **tab, "generators": gens}, separators=(",", ":")))
    # certificate in my own format
    keys = {nm: c.id[st[nm]] for nm in st} | {nm: (int(nm.split(".")[0]), 0) for nm in group}
    zrec = [json.loads(t) for t in open(carry, encoding="utf8")][3]["zeros"][0]
    mp.mp.dps = 60
    v = [[mp.nstr(sign.get(nm, 1) * mp.mpf(zrec["x"][nm][k]), 45) if nm in zrec["x"] else "0" for k in (0, 1)] for nm in names]
    par = Counter(f"{ {'T1,1,0,0': 'octet', 'T0,0,2,0': 'W3'}.get(x['type'], x['type'])}{x['parity']}" for x in ex["labels"] if x["type"] != "1")
    cert = {"fields": [{"name": str(keys[nm]), "label": nm, "charges": c.q[c.top[keys[nm]]].tolist(), "sign of the label in this frame": sign.get(nm, 1)} for nm in names],
            "points": {"stored zero": {"v": v, "V at storing": zrec["V"]}}, "parities": dict(par), "note": "the three combination singlets 60.0, 61.0, 62.0 stand at the states (60,0), (61,0), (62,0); they have no vev"}
    with gzip.open(out / "cert.json.gz", "wt", encoding="utf8") as h:
        json.dump(cert, h)
    info["entries"] = [len(tab["C3"]), len(tab["lambda"])]
    # the frame: exact coefficients of W on the 49 from this table against the export (monomials without a combination singlet)
    look = {tuple(sorted(m)): (1.0 if key == "C3" else s.GST) * z / np.prod([__import__("math").factorial(e) for e in Counter(m).values()]) for key in ("C3", "lambda") for m, z in tab[key]}
    worst, cnt = 0.0, 0
    for m, co, kind, _ in ex["W"]:
        if kind.startswith("exact") and all(names[i] in st for i in m):
            mine = look.get(tuple(sorted(st[names[i]] for i in m)), 0.0) * np.prod([sign[names[i]] for i in m])
            worst, cnt = max(worst, abs(mine - float(co[0]))), cnt + 1
    info["exact coefficients of W on the 49 rebuilt from this table against the export: monomials, largest difference"] = [cnt, worst]
    (out / "bridge.json").write_text(json.dumps(info, indent=1))
    print(json.dumps(info))


def setup(out):
    point_bits()
    cert_path = Path(out) / "cert.json.gz"
    rec = bt.load_cert(cert_path)["parities"]
    bt.PARITIES = lambda: rec
    return cert_path, bt.setup(cert_path)


def legs8(c, x):
    g = lambda t, w, p=None: [(k, c.comp(k, *w)) for k in c.by[t] if p is None or x[k] == p]  # noqa: E731
    n_odd = [(k, c.top[k]) for k in c.by["1"] if x[k] == 1]
    return {"F": (g("Q", (0, 1, 1), 0), g("Q", (1, -1, -1), 0), g("Q", (-1, 0, 1), 0), g("L", (0, 0, -1), 0)), "R": (g("u", (1, 0, 0), 1), g("u", (-1, 1, 0), 1), g("d", (0, -1, 0), 1), g("e", (0, 0, 0), 1)),
            "MN": (n_odd, n_odd), "yn": (g("L", (0, 0, -1), 0), g("H", (0, 0, 1), 1), n_odd)}


def terms(out):
    cert_path, (c, cert, f49, x, info) = setup(out)
    say(json.dumps(info))
    assert dict(Counter(f"{c.name[k]}{x[k]}" for k in c.top if c.name[k] != "1")) == cert["parities"], "parity of the certificate"
    bt.tensors(cert_path, out, 8)
    j, f = bt.Join(c, f49), np.array(f49)
    lg = legs8(c, x)
    res, rows = {}, []
    for name, legs in lg.items():
        cnt = Counter()
        for e, zz in enumerate(itertools.product(*legs)):
            if ck.SYM.get(name) and zz[0][0] > zz[1][0]:
                continue
            assert sum(x[k] for k, _ in zz) % 2 == 0
            sts = [i for _, i in zz]
            extra = int(sum(int(c.hq[i]) for i in sts)) & bt.MASK
            for k in range(0 if len(zz) >= 3 else 1, 8 - len(zz) + 1):
                p = j.solve(extra, k)
                if not len(p):
                    continue
                ok, flag, _ = c.rules(np.c_[np.tile(sts, (len(p), 1)), f[p]])
                for row in np.sort(p[ok], axis=1).tolist():
                    rows.append((name, e, k, False, row))
                cnt[len(zz) + k] += int(ok.sum())
            bt.guard()
        res[name] = {"shape": [len(a) for a in legs], "terms by total degree": {str(k): v for k, v in sorted(cnt.items())}}
        say(name, json.dumps(res[name]))
    with gzip.open(Path(out) / "check_terms.json.gz", "wt", encoding="utf8") as h:
        json.dump({"legs": {nm: [[[list(k), int(i), int(x[k])] for k, i in a] for a in legs] for nm, legs in lg.items()}, "rows": rows}, h, separators=(",", ":"))
    (Path(out) / "term_counts.json").write_text(json.dumps(res | {"nine": json.loads((Path(out) / "tensor_counts.json").read_text())}, indent=1))


class Inv:
    """Hidden invariants on full multiplets, with their null bases kept: verdict (inside the support of an invariant) and coefficients drawn per invariant."""

    def __init__(self, c):
        import b565_second_round2 as r2

        point_bits()
        self.f2 = r2.Full2(c, range(len(c.q)), True)
        self.c, self.cache = c, {}
        self.ops = self.f2.ops
        self.hw = c.hw

    def block(self, key):
        if key not in self.cache:
            parts = [list(itertools.combinations_with_replacement(g, e)) for g, e in Counter(key).items()]
            monos = [m for m in (tuple(sorted(itertools.chain(*comb))) for comb in itertools.product(*parts)) if not self.hw[list(m)].sum(0).any()]
            nb = s.null(monos, self.ops) if monos else np.zeros((0, 0))
            self.cache[key] = ({m: k for k, m in enumerate(monos)}, nb.astype(np.float64))
            bt.guard()
        return self.cache[key]

    def split(self, states):
        ch = tuple(sorted(t for t in states if t in self.f2.charged))
        return ch, tuple(sorted(t for t in states if t not in self.f2.charged)), tuple(sorted(self.f2.grp[t] for t in ch))


def group(out, export):
    """Unbroken generators at the stored point (null space of: parameters of the hidden algebra and of the Cartan -> variation of the vevs, on full multiplets), and flat directions."""
    cert_path, (c, cert, f49, x, _) = setup(out)
    mp.mp.dps = 50
    v = be.load_points(cert)["stored zero"]
    n = len(c.q)
    phi = np.zeros(n, complex)
    for p, i in enumerate(f49):
        phi[i] = complex(v[p])
    gens, _ = s.hidden_ops(c)
    a = c.q / bt.U @ np.linalg.cholesky(c.g.astype(float))
    _, sv, vt = np.linalg.svd(a, full_matrices=False)
    basis = vt[sv > 1e-9]
    ops, tags = [np.diag(a @ b_).astype(complex) * 1j for b_ in basis], [("Cartan", k) for k in range(len(basis))]
    for ci, pair in gens.items():
        e = np.zeros((n, n))
        for j, i, z in pair[1]:
            e[j, i] = z
        ops += [(e - e.T).astype(complex), 1j * (e + e.T)]
        tags += [("root", ci, "re"), ("root", ci, "im")]
    m = np.array([o @ phi for o in ops]).T
    _, sv, vt = np.linalg.svd(np.r_[m.real, m.imag])
    rank = int((sv > 1e-9 * sv[0]).sum())
    null = vt[rank:]
    charged = np.array([c.name[c.id[i]] != "1" for i in range(n)])
    tt = [sum(co * o for co, o in zip(vec, ops, strict=True)) for vec in null]
    rr = np.array([t[np.ix_(charged, charged)].ravel() for t in tt])
    ss = np.array([(np.diag(c.sm[:, k].astype(float)).astype(complex) * 1j)[np.ix_(charged, charged)].ravel() for k in range(4)])
    beyond = rr - (rr @ np.linalg.pinv(ss)) @ ss
    rootpart = null[:, len(basis):]
    w = np.abs(rootpart).max(0).reshape(-1, 2)
    cart_only = np.linalg.matrix_rank(np.r_[m.real[:, : len(basis)], m.imag[:, : len(basis)]], tol=1e-9)
    on = np.abs(phi) > 0
    res = {"vevs": int(on.sum()), "parameters: Cartan (rank of the charges), hidden root generators": [len(basis), len(ops) - len(basis)], "rank on the vevs": rank, "singular values around the gap (relative)": [float(t / sv[0]) for t in sv[max(rank - 2, 0): rank + 2]],
           "unbroken generators": len(ops) - rank, "unbroken Cartan directions": len(basis) - int(cart_only), "hidden roots whose generators annihilate the vevs": [int(ci) for ci in gens if np.linalg.norm(ops[len(basis) + 2 * list(gens).index(ci)] @ phi) < 1e-12],
           "hidden roots that enter an unbroken generator (largest coefficient)": {str(ci): float(w[k].max()) for k, ci in enumerate(gens) if w[k].max() > 1e-8}, "rank of the unbroken generators on the fields with Standard Model charge": int(np.linalg.matrix_rank(np.c_[rr.real, rr.imag], tol=1e-8)),
           "of it beyond the Cartan generators of the Standard Model (0 = exactly the Standard Model group on charged fields; colour and weak roots act on no vev)": int(np.linalg.matrix_rank(np.c_[beyond.real, beyond.imag], tol=1e-8)),
           "6Y of the hidden roots": [int(6 * (r @ c.g @ c.y36) // (36 * bt.U)) for r in c.hroots], "norm of E phi by hidden root, times M_s in GeV": {str(ci): float(np.linalg.norm((ops[len(basis) + 2 * k] @ phi - 1j * (ops[len(basis) + 2 * k + 1] @ phi)) / 2) * MS) for k, ci in enumerate(gens)}}
    # gauge directions that stay inside the support of the vevs
    brk = vt[:rank]
    tang = np.array([sum(co * o for co, o in zip(vec, ops, strict=True)) @ phi for vec in brk])
    off = np.c_[tang[:, ~on].real, tang[:, ~on].imag]
    res["broken generators (gauge directions in the space of all fields)"] = rank
    res["gauge directions inside the support of the 32 vevs"] = rank - int(np.linalg.matrix_rank(off, tol=1e-9))
    # flat directions on the support: Jacobian of F and D with the exported W (labels; the count does not depend on the signs of the fields)
    ex = rw.load_export(export)
    names = ex["fields"]
    xs = np.array([complex(float(mp.re(t)), float(mp.im(t))) for t in v]) * np.array([f["sign of the label in this frame"] for f in cert["fields"]])
    act = np.flatnonzero(np.abs(xs) > 0)
    jac = np.zeros((len(names), len(names)), complex)
    for mon, co, _, _ in ex["W"]:
        z = complex(float(co[0]), float(co[1]))
        if not z:
            continue
        e = Counter(mon)
        for i in e:
            for b_ in e:
                ex2 = dict(e)
                ex2[i] -= 1
                if ex2[b_] < 1:
                    continue
                cf = z * e[i] * ex2[b_]
                ex2[b_] -= 1
                if any(xs[k] == 0 and p_ > 0 for k, p_ in ex2.items()):
                    continue
                jac[i, b_] += cf * np.prod([xs[k] ** p_ for k, p_ in ex2.items()])
    jf = jac[:, act]
    qmat = np.array([lab["charges"] for lab in ex["labels"]], float)
    qn = {lab["name"]: np.array(lab["charges"], float) for lab in ex["labels"]}
    del qmat
    dq = np.array([qn[names[k]] for k in act]).T / bt.U
    rows_ = [np.c_[jf.real, -jf.imag], np.c_[jf.imag, jf.real], np.c_[2 * dq * xs[act].real, 2 * dq * xs[act].imag]]
    pos = {k: t for t, k in enumerate(act)}
    for e in ex["roots"]:
        re_, im_ = np.zeros(2 * len(act)), np.zeros(2 * len(act))
        for a_, b_, val in e:                                           # z = sum val conj(x_a) x_b
            if a_ in pos:
                re_[pos[a_]] += (val * xs[b_]).real
                re_[len(act) + pos[a_]] += (val * xs[b_]).imag
                im_[pos[a_]] += (val * xs[b_]).imag
                im_[len(act) + pos[a_]] -= (val * xs[b_]).real
            if b_ in pos:
                re_[pos[b_]] += (val * np.conj(xs[a_])).real
                re_[len(act) + pos[b_]] -= (val * np.conj(xs[a_])).imag
                im_[pos[b_]] += (val * np.conj(xs[a_])).imag
                im_[len(act) + pos[b_]] += (val * np.conj(xs[a_])).real
        rows_ += [re_[None], im_[None]]
    sj = np.linalg.svd(np.vstack(rows_), compute_uv=False)
    res["Jacobian of F and D on the support: real unknowns, singular values over the largest (last 40, log10)"] = [2 * len(act), [round(float(np.log10(max(t / sj[0], 1e-99))), 1) for t in np.r_[sj, np.zeros(2 * len(act) - len(sj))][-40:]]]
    for thr in (1e-6, 1e-9, 1e-12):
        nz = 2 * len(act) - int((sj > thr * sj[0]).sum())
        res[f"null directions with threshold {thr:g}: all, not gauge"] = [nz, nz - res["gauge directions inside the support of the 32 vevs"]]
    (Path(out) / "group.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res))


def svals(a, dps=50):
    """Singular values (descending, mp) of a matrix of mp numbers."""
    a = np.asarray(a, dtype=object)
    if 0 in a.shape:
        return []
    m = mp.matrix(a.tolist())
    return sorted(mp.svd_c(m, compute_uv=False), reverse=True)


def null_right(a, least):
    """Right null vectors (columns, numpy complex) of an mp matrix: singular value below `least` times the largest; and the singular values."""
    a = np.asarray(a, dtype=object)
    r, cdim = a.shape
    if r == 0:
        return np.eye(cdim, dtype=complex), []
    u, sv, vh = mp.svd_c(mp.matrix(a.tolist()), full_matrices=True)
    sv = [sv[i] for i in range(len(sv))]
    top = max(sv) if sv else mp.mpf(1)
    keep = [i for i in range(cdim) if i >= len(sv) or sv[i] < least * top]
    return np.array([[complex(mp.conj(vh[i, j])) for i in keep] for j in range(cdim)]), sv


def masses(out, export, draws=12):
    draws = int(draws)
    import b565_second_round2 as r2

    cert_path, (c, cert, f49, x, _) = setup(out)
    mp.mp.dps = 50
    rows = r2.Rows(out, f49)
    legs, names, deg = rows.legs, rows.name, rows.deg
    shape = {t: tuple(len(a) for a in legs[t]) for t in legs}
    par = {t: [np.array([p for _, _, p in lg]) for lg in legs[t]] for t in legs}
    inv = Inv(c)
    v = be.load_points(cert)["stored zero"]
    vd = np.array([complex(t) for t in v])
    on = np.abs(vd) > 0
    live = np.array([all(on[i] for i in rows.vev(a)) for a in range(len(rows))])
    # groups of terms that share their multiplets: one draw per hidden invariant
    grp, col, ins = defaultdict(list), np.zeros(len(rows), np.int32), np.zeros(len(rows), bool)
    for a in np.flatnonzero(live):
        ch, rest, key = inv.split(rows.states(a))
        cols, nb = inv.block(key)
        k = cols.get(ch)
        if k is None or not (nb[:, k] ** 2).sum() > 1e-12:
            continue
        ins[a], col[a] = True, k
        grp[(key, rest)].append(a)
    tab = s.exact_table()
    exact = np.array([tab.get(tuple(sorted(rows.states(a))), np.nan) if deg[a] <= 4 else np.nan for a in range(len(rows))])
    has = np.abs(np.nan_to_num(exact)) > 1e-9
    use = live & ins & ((deg >= 5) | has)
    info = {"terms": len(rows), "with every vev on": int(live.sum()), "inside a hidden invariant": int(ins.sum()), "of total degree 3 and 4": int((live & ins & (deg <= 4)).sum()), "of them non-zero in the stored table": int((live & ins & has).sum()),
            "of total degree 3 and 4 allowed by my rules but absent from the stored table": int((live & ins & (deg <= 4) & np.isnan(exact)).sum()), "used, by tensor": {t: int((use & (names == t)).sum()) for t in legs},
            "used, by total degree": {int(k): int(n_) for k, n_ in zip(*np.unique(deg[use], return_counts=True), strict=True)}, "groups of terms (one draw per invariant)": len(grp), "largest block": max((len(v_[0]) for v_ in inv.cache.values()), default=0)}
    say(json.dumps(info))
    vals = {}
    for a in np.flatnonzero(use):
        t = mp.mpc(1)
        for i in rows.vev(a):
            t *= v[i]
        vals[a] = t
    # Goldstone directions: generators of the hidden roots on the vevs
    n = len(c.q)
    phi = np.zeros(n, dtype=object)
    for p, i in enumerate(f49):
        phi[i] = v[p]
    gens, _ = s.hidden_ops(c)
    gold = []
    for ci, pair in gens.items():
        for sgn in (1, -1):
            w = np.array([mp.mpc(0)] * n, dtype=object)
            for j, i, z in pair[sgn]:
                w[j] += z * phi[i]
            gold.append((ci, sgn, w))
    at = {t: [{i: k for k, (_, i, _) in enumerate(lg)} for lg in legs[t]] for t in legs}

    def gvec(t, leg):
        """Goldstone directions restricted to the states of one leg of a tensor (mp vectors, non-zero ones)."""
        o = []
        for _ci, _sg, w in gold:
            vec = [w[i] for _, i, _ in legs[t][leg]]
            if max(abs(z) for z in vec) > mp.mpf(10) ** -40:
                o.append(vec)
        return o

    def strip(mat, left, right):
        """Take the Goldstone directions out of a mass matrix (rows: left states, columns: right states): orthonormal bases of the complements."""
        def comp(vecs, dim, conj):
            if not vecs:
                return mp.eye(dim)
            g = mp.matrix([[mp.conj(z) if conj else z for z in vec] for vec in vecs])
            _, sv, vh = mp.svd_c(g, full_matrices=True)
            r = sum(1 for i in range(len(sv)) if sv[i] > mp.mpf(10) ** -20 * max(sv))   # the stored vevs have 42 digits: a combination that vanishes exactly shows up near 1e-35
            return mp.matrix([[mp.conj(vh[i, j]) for i in range(r, dim)] for j in range(dim)])
        pl, pr = comp(left, mat.rows, True), comp(right, mat.cols, True)
        return pl.T * mat * pr, pl, pr

    # weak raising between the two components of every L: sign per doublet, from the generators solved from the table (the leptons of L L e are taken on the upper component)
    idf = json.loads((Path(out) / "fresh" / "ident.json").read_text())["state of field number"]
    gz = np.load(Path(out) / "fresh" / "gens.npz")
    inv_id = {st_: k for k, st_ in enumerate(idf)}
    wk = [k for k, r in enumerate(c.allroots) if np.array_equal(r, c.smroots[2]) or np.array_equal(r, -c.smroots[2])]
    wsign = np.ones(len(legs["ye"][0]))
    for k_, (_, up, _) in enumerate(legs["ye"][0]):
        dn = legs["ML"][1][k_][1]
        z = [gz[f"g{w_}"][inv_id[a], inv_id[b]] for w_ in wk for a, b in ((up, dn), (dn, up))]
        z = max(z, key=abs)
        wsign[k_] = float(np.sign(z.real)) if abs(z) > 1e-9 else np.nan
    weak_phase = gz[f"g{wk[0]}"].ravel()[np.argmax(np.abs(gz[f"g{wk[0]}"]))]
    info["weak raising between the components of the lepton doublets: signs (relative)"] = (wsign * wsign[0]).tolist()
    wsign = wsign * wsign[0]
    del weak_phase
    # the W of the point fixes part of every invariant: a block that contains monomials of the 49 even fields has those coefficients given by the export (the mass terms are the
    # same W). Only what is left free is drawn. This keeps the Goldstone directions exact null vectors, as gauge invariance asks.
    ex = rw.load_export(export)
    sgn = [f_["sign of the label in this frame"] for f_ in cert["fields"]]
    single = {st_: k for k, st_ in enumerate(f49) if "." in cert["fields"][k]["label"] and cert["fields"][k]["label"].split(".")[0] not in ("60", "61", "62")}
    wco = {tuple(sorted(mon)): float(co_[0]) * float(np.prod([sgn[i] for i in mon])) for mon, co_, _, _ in ex["W"]}
    fixed, tie = {}, {"groups": 0, "groups with coefficients fixed by W": 0, "invariants": 0, "invariants fixed by W": 0, "largest misfit of the W coefficients to the invariants": 0.0}
    for (key, rest), members in grp.items():
        cols, nb = inv.block(key)
        tie["groups"] += 1
        tie["invariants"] += len(nb)
        if not all(t in single for t in rest):
            continue
        kn = [(k, wco.get(tuple(sorted(single[t] for t in (*ch, *rest))), 0.0)) for ch, k in cols.items() if all(t in single for t in ch)]
        if not kn:
            continue
        a_k = nb[:, [k for k, _ in kn]].T
        val = np.array([z for _, z in kn])
        sol, _, rk, _ = np.linalg.lstsq(a_k, val, rcond=1e-9)
        tie["largest misfit of the W coefficients to the invariants"] = max(tie["largest misfit of the W coefficients to the invariants"], float(np.abs(a_k @ sol - val).max()))
        _, sv_, vt_ = np.linalg.svd(a_k, full_matrices=True)
        r_ = int((sv_ > 1e-9 * max(sv_[0], 1e-300)).sum()) if len(sv_) else 0
        fixed[(key, rest)] = (nb.T @ sol, vt_[r_:])
        tie["groups with coefficients fixed by W"] += 1
        tie["invariants fixed by W"] += r_
    info["tie to the W of the point"] = tie
    say(json.dumps(tie))
    f0 = ck.base_grid(2)
    sh = np.array([DELTA_K[2] * 10 / 3, DELTA_K[1] * 2, DELTA_K[0] * 2]) / 4 / pi
    grid = np.log(10.0 ** np.arange(3, 17.01, 1.0))
    sg = {t: np.array([ck.shift(t, [g_]) for g_ in grid]) for t in ("u", "d", "e")}
    per = []
    for law in ("A", "B"):
        for dr in range(draws):
            co = np.where(deg <= 4, np.nan_to_num(exact), 0.0)
            for (key, rest), members in grp.items():
                cols, nb = inv.block(key)
                rng = np.random.default_rng([zlib.crc32(repr((key, rest)).encode()), dr, law == "B"])
                u = rng.normal(size=nb.shape[1]) + 0.5 * np.sign(rng.normal(size=nb.shape[1])) if law == "A" else np.exp(rng.uniform(-np.log(3), np.log(3), nb.shape[1])) * np.sign(rng.normal(size=nb.shape[1]))
                if (key, rest) in fixed:
                    w0, free_ = fixed[(key, rest)]
                    nbf = free_ @ nb                                     # invariants that the W of the point leaves free
                    w = nbf.T @ (nbf @ u) if len(nbf) else np.zeros(nb.shape[1])
                else:
                    w0, w = 0.0, nb.T @ (nb @ u)
                nw = np.linalg.norm(w)
                w = w0 + (w * (np.linalg.norm(u[np.abs(w) > 1e-12 * max(nw, 1e-300)]) / nw) if nw > 0 else w)
                for a in members:
                    if deg[a] >= 5:
                        co[a] = w[col[a]]
            ten = {t: np.full(shape[t], mp.mpc(0), dtype=object) for t in legs}
            for a in np.flatnonzero(use):
                ten[names[a]][rows.ent[a]] += mp.mpf(float(co[a])) * vals[a]
            for t in ("MN",):
                ten[t] = ten[t] + ten[t].T
            o, blocks, light = {"law": law, "draw": dr}, {}, {}
            least = mp.mpf(10) ** -30
            for t, typ, lr in (("MQ", "Q", "Qb"), ("Mu", "u", "ub"), ("Md", "d", "db"), ("Me", "e", "eb"), ("ML", "L", "H")):
                for p in (0, 1):
                    r_, c_ = np.flatnonzero(par[t][0] == p), np.flatnonzero(par[t][1] == p)
                    if not len(c_):
                        continue
                    sub = mp.matrix(ten[t][np.ix_(r_, c_)].tolist()) if len(r_) else mp.matrix(0, len(c_))
                    gl = [[vec[i] for i in r_] for vec in gvec(t, 0)]
                    gr = [[vec[i] for i in c_] for vec in gvec(t, 1)]
                    gl, gr = [g_ for g_ in gl if max(abs(z) for z in g_) > mp.mpf(10) ** -40] if len(r_) else [], [g_ for g_ in gr if max(abs(z) for z in g_) > mp.mpf(10) ** -40]
                    if len(r_):
                        red, pl, pr = strip(sub, gl, gr)
                        nv, sv = null_right(np.array(red.tolist(), dtype=object).reshape(red.rows, red.cols), least)
                        nv = np.array(pr.tolist(), dtype=complex).reshape(len(c_), -1) @ nv
                    else:
                        red = sub
                        pr = strip(mp.matrix(1, len(c_)), [], gr)[2] if gr else mp.eye(len(c_))
                        nv, sv = np.array(pr.tolist(), dtype=complex).reshape(len(c_), -1), []
                    top = max(sv) if sv else mp.mpf(0)
                    blocks[f"{typ}{p}"] = {"shape": [len(r_), len(c_)], "eaten (rows, columns)": [len(r_) - red.rows if len(r_) else 0, len(c_) - pr.cols], "singular values": [float(z) for z in sorted(sv, reverse=True)],
                                           "massless pairs (below 1e-30 of the largest, 50 digits)": int(sum(1 for z in sv if z < least * top)), "light states left": int(nv.shape[1])}
                    light[(typ, p)] = (c_, nv)
            o["blocks"] = blocks
            o["W3"], o["octet"] = [float(abs(z)) for z in ten["MW3"].ravel()], [float(abs(z)) for z in ten["Moctet"].ravel()]   # the entry pairs the two charged components of the multiplet
            # light states: Q, u, d, e, L of the family parity; Higgs pair of the other parity of ML
            fam = {typ: next(p for p in (0, 1) if (typ, p) in light and light[(typ, p)][1].shape[1] >= 3 and blocks[f"{typ}{p}"]["shape"][1] - blocks[f"{typ}{p}"]["shape"][0] == 3) for typ in ("Q", "u", "d", "e", "L")}
            hp = 1 - fam["L"]
            hr, hc = np.flatnonzero(par["ML"][0] == hp), np.flatnonzero(par["ML"][1] == hp)
            hb = mp.matrix(ten["ML"][np.ix_(hr, hc)].tolist())
            o["mu"] = float(min(mp.svd_c(hb, compute_uv=False)))
            o["mu GeV"] = o["mu"] * MS
            o["Higgs block shape"] = [len(hr), len(hc)]
            tc = lambda t: np.array([[[complex(z) for z in r2_] for r2_ in r1] for r1 in ten[t]]) if ten[t].ndim == 3 else None  # noqa: E731
            yu_t, yd_t, ye_t = tc("yu"), tc("yd"), tc("ye")
            (qc, lq), (uc, lu), (dc, ld), (ec, le), (lc, ll) = (light[(typ, fam[typ])] for typ in ("Q", "u", "d", "e", "L"))
            hu_i, hd_i = hr[0], hc[0]
            yu = np.einsum("ab,ai,bj->ij", yu_t[qc][:, uc][:, :, hu_i], lq, lu)
            yd = np.einsum("ab,ai,bj->ij", yd_t[qc][:, dc][:, :, hd_i], lq, ld)
            ye = np.einsum("ab,ai,bj->ij", ye_t[lc][:, ec][:, :, hd_i], ll * wsign[lc][:, None], le)
            for nm, y in (("yu", yu), ("yd", yd), ("ye", ye)):
                o[nm] = sorted(np.linalg.svd(y, compute_uv=False).tolist(), reverse=True)
                o[f"{nm} shape"] = list(y.shape)
            cub = [(a, float(exact[a])) for a in np.flatnonzero((names == "yu") & (deg == 3) & has) if rows.ent[a][2] == hu_i]
            o["cubic Q u H_u couplings on the light H_u"] = [z for _, z in cub]
            o["y_t over the largest cubic"] = o["yu"][0] / max(abs(z) for _, z in cub) if cub else None
            # forces: the massless pairs get chosen masses (grid of decades 1e3..1e17 GeV), everything else as computed
            gev = lambda k: [z * MS for z in blocks[k]["singular values"]] if k in blocks else []  # noqa: E731
            pairs = {"Q": gev(f"Q{fam['Q']}"), "L": gev(f"L{fam['L']}"), "W3": [z * MS for z in o["W3"]], "octet": [z * MS for z in o["octet"]]}
            chosen = {}
            for typ in ("u", "d", "e"):
                allv = [z for p in (0, 1) for z in gev(f"{typ}{p}")]
                pairs[typ] = [z for z in allv if z > 1e-30 * MS]
                chosen[typ] = len(allv) - len(pairs[typ])
            o["chosen pair masses (massless at this order)"] = chosen
            o["massless among Q, L, W3, octet"] = {k: int(sum(z < 1e-30 * MS for z in pairs[k])) for k in ("Q", "L", "W3", "octet")}
            hyv = [float(mp.sqrt(sum(abs(z) ** 2 for z in vec))) * MS for vec in gvec("Me", 1)]
            fv = f0 - 2 * sum(ck.shift("e", [log(max(m_, 1.0))]) for m_ in hyv) if hyv else f0
            fr = {}
            for tag, base in (("no string thresholds", fv), ("with the thresholds of the content", fv - sh)):
                f1 = ck.total(base, {k: v_ for k, v_ in pairs.items() if len(v_)})
                best = (9e9,)
                ax = [range(len(grid)) if chosen[t] else [None] for t in ("u", "d", "e")]
                for iu, id_, ie in itertools.product(*ax):
                    f2 = f1 + sum(chosen[t] * sg[t][k] for t, k in (("u", iu), ("d", id_), ("e", ie)) if k is not None)
                    g_ = np.abs(f2).max(2)
                    k = np.unravel_index(np.argmin(g_), g_.shape)
                    if g_[k] < best[0]:
                        best = (float(g_[k]), float(ck.XS[k[0]]), float(ck.FMS[k[1]]), [None if t is None else float(grid[t] / log(10)) for t in (iu, id_, ie)])
                fr[tag] = best
            o["forces"] = fr
            # proton: only direct operators exist (no colour triplet of even parity)
            t2 = {t: np.array(ten[t].tolist(), dtype=complex).reshape(shape[t]) for t in ("F", "R", "yn")}
            f_t = t2["F"] + t2["F"].transpose(1, 0, 2, 3) * (1 - np.eye(shape["F"][0]))[:, :, None, None]
            rot = {}
            for nm, y in (("yu", yu), ("yd", yd[:, :3]), ("ye", ye)):
                a_, sv_, b_ = np.linalg.svd(y)
                od = np.argsort(sv_)
                rot[nm] = (a_[:, od].conj(), b_[od].conj().T)
            zz = {"A": np.zeros((3, 3, 0)), "Ap": np.zeros((3, 3, 0)), "B": np.zeros((3, 3, 0)), "Bp": np.zeros((3, 3, 0)), "S": np.zeros(0),
                  "F": np.einsum("abcl,ai,bj,ck,lm->ijkm", f_t, lq, lq, lq, ll),
                  "R": np.zeros((3, 3, 3, 3)), "qu": rot["yu"][0], "ur": rot["yu"][1], "dr": rot["yd"][1], "le": rot["ye"][0], "er": rot["ye"][1]}
            with np.errstate(all="ignore"):
                need = []
                for ms_ in (1e10,):
                    p5, p6, _ = ck.proton(zz, ms_)
                    need.append(10 + p5 / 2)
            o["proton"] = {"dimension 5 at m_S = 1e10 GeV: log10 rate over limit": p5, "log10 m_S needed (rate falls as m_S^-2)": need[0], "dimension 6: log10 rate over limit": p6, "largest |QQQL| on the light states": float(np.abs(zz["F"]).max()), "largest |QQQL| entry before the projection on the light states": float(np.abs(f_t).max()),
                           "uude terms used": int((use & (names == "R")).sum()), "largest |uude| entry": float(np.abs(np.array(ten["R"].tolist(), dtype=complex)).max()) if "R" in ten else 0.0}
            # neutral odd fields
            exact_n = dr < 2
            mn = ten["MN"]
            gn = gvec("MN", 0)
            mnc = np.array(mn.tolist(), dtype=complex).reshape(mn.shape)
            gnc = [np.array([complex(z) for z in vec]) for vec in gn]
            ward_n = [float(np.linalg.norm(mnc @ g_) / np.linalg.norm(g_)) for g_ in gnc]
            mec = np.array(ten["Me"].tolist(), dtype=complex).reshape(shape["Me"])
            ward_e = [float(np.linalg.norm(mec @ np.array([complex(z) for z in vec])) / float(mp.sqrt(sum(abs(z) ** 2 for z in vec)))) for vec in gvec("Me", 1)]
            if exact_n:
                red, pl, _ = strip(mp.matrix(mn.tolist()), gn, gn)
                red = pl.T * mp.matrix(mn.tolist()) * pl
                u_, sv, vh_ = mp.svd_c(red, full_matrices=True)
                sv = [sv[i] for i in range(len(sv))]
                top = max(sv)
                zero = np.array([z < least * top for z in sv])
                svf = np.array([float(z) for z in sv])
                pn = np.array(pl.tolist(), dtype=complex).reshape(mn.shape[0], -1)
                qn, bnh = np.array(u_.tolist(), dtype=complex).reshape(len(sv), -1), np.array(vh_.tolist(), dtype=complex).reshape(len(sv), -1)
            else:
                pn = np.eye(mn.shape[0], dtype=complex)
                if gn:
                    g_ = np.array([[complex(z) for z in vec] for vec in gn])
                    _, s_, vh0 = np.linalg.svd(g_.conj(), full_matrices=True)
                    pn = vh0[int((s_ > 1e-12 * s_[0]).sum()):].conj().T
                red = pn.T @ np.array(mn.tolist(), dtype=complex).reshape(mn.shape) @ pn
                qn, svf, bnh = np.linalg.svd(red)
                zero = svf < 1e-13 * svf[0]
            yn = np.einsum("ac,ai->ic", t2["yn"][:, 0, :], ll) @ (pn.conj() if gs.old() else pn)                # legs of L H_u N: the L of the family parity (same order as the light combinations), the one H_u
            kn = yn @ bnh.conj().T
            ksv = np.linalg.svd(kn[:, zero], compute_uv=False) if zero.any() else np.zeros(1)
            see = kn[:, ~zero] @ np.diag(1 / svf[~zero]) @ (yn @ qn.conj())[:, ~zero].T if (~zero).any() else np.zeros((3, 3))
            nu = sorted((np.linalg.svd(see, compute_uv=False) * VH**2 / MS * 1e9).tolist())
            o["neutrinos"] = {"|M_N g| / |g| for the Goldstone directions on the odd singlets": ward_n, "|M_e g| / |g| for those on the e states": ward_e, "odd singlets": int(mn.shape[0]), "Goldstone directions among them (eaten by broken hidden generators)": int(mn.shape[0] - pn.shape[1]), "without Majorana mass after taking those out": int(zero.sum()),
                              "without Majorana mass, Goldstone directions not taken out": None, "exact (50 digits)": bool(exact_n), "lightest massive N, GeV": float(svf[~zero].min(initial=1) * MS), "heaviest N, GeV": float(svf.max() * MS),
                              "Dirac masses with the massless N, eV": [float(z * VH * 1e9) for z in ksv[:3]], "seesaw masses, eV": nu, "largest |L H_u N| entry": float(np.abs(t2["yn"]).max()), "L H_u N terms used": int((use & (names == "yn")).sum())}
            if exact_n:
                sv0 = svals(mn)
                o["neutrinos"]["without Majorana mass, Goldstone directions not taken out"] = int(sum(1 for z in sv0 if z < least * sv0[0]))
            per.append(o)
            bt.guard()
            say(law, dr, json.dumps({k: o[k] for k in ("mu GeV", "yu", "yd", "ye", "chosen pair masses (massless at this order)")}), json.dumps(o["forces"]["no string thresholds"]), json.dumps(o["neutrinos"]))
        (Path(out) / "masses.json").write_text(json.dumps({"info": info, "draws": per}, default=float))


if __name__ == "__main__":
    {"bridge": bridge, "terms": terms, "group": group, "masses": masses}[sys.argv[1]](*sys.argv[2:])
