# ruff: noqa: E501
"""B565D9970A05, class 18: second code, part 2 (task b565-second). Uses the term lists of b565_second_terms.py and the stored points and coefficients of the certificate.

  compare CERT DIR ZEROS.json   my W monomials against the certificate and the list of zeros; hidden invariance from the root operators (null space by connected blocks)
  points  CERT DIR              F, D and V at every stored point (mpmath, 50 digits), W cut at each degree 3 to 10; size of every order
  masses  CERT DIR ZEROS.json   masses of the extra pairs, mu, light Higgs, Yukawa matrices at total degree <= 10; six draws of the unknown coefficients; checks 2-6 and 10-12
  frame   CERT DIR              unitary hidden rotation that turns the monomials of W off
Nothing of the first code is imported. Memory stop at 190 MB (b565_second_terms.guard).
"""

import gzip
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

import b565_second_terms as bt
import mpmath as mp
import numpy as np

say = bt.say
THEIRS = {3: 21, 4: 62, 5: 10, 6: 236, 7: 706, 8: 2584, 9: 5479, 10: 17725}
THEIRS_LEFT = {3: 21, 4: 62, 5: 10, 6: 146, 7: 160, 8: 2346, 9: 5443, 10: 15133}
VARIANTS = ("all my terms", "selection of the first code (shortcut on, their zeros removed)", "hidden invariance instead of the shortcut")
MS = 1.12 * 1.217e18                                                    # 1 / sqrt(alpha') in GeV, the unit of the first code


def cert_w(cert):
    """{sorted positions: (re, im) strings}."""
    return {tuple(sorted(i for i, p in e for _ in range(p))): z for e, z in zip(cert["W"]["exponents"], cert["W"]["coefficients"], strict=True)}


def ops_of(cert):
    """Raising and lowering operators as {i: [(j, z)]}: delta x_i = sum_j z x_j."""
    out = []
    for r in cert["roots"]:
        up, dn = defaultdict(list), defaultdict(list)
        for i, j, z in r:
            up[i].append((j, z))
            dn[j].append((i, z))
        out += [up, dn]
    return out


def images(mono, op):
    """delta of a monomial: {monomial: coefficient}."""
    out = defaultdict(float)
    for i, e in Counter(mono).items():
        for j, z in op.get(i, ()):
            new = list(mono)
            new.remove(i)
            new.append(j)
            out[tuple(sorted(new))] += e * z
    return out


def blocks_of(cert):
    """Label of the hidden multiplet of every field: connected components of the links of the root operators."""
    n = len(cert["fields"])
    lab = list(range(n))
    for r in cert["roots"]:
        for i, j, _ in r:
            la, lb = lab[i], lab[j]
            if la != lb:
                lab = [la if t == lb else t for t in lab]
    return lab


def invariants(cols, ops, lab, watch=frozenset()):
    """(dimension of the invariant space, monomials in the support of some invariant, largest block, invariants with a component on `watch`) for polynomials supported on `cols`.
    Blocks: monomials with the same hidden multiplets. Null space of the root operators from the eigenvectors of M^T M (integer entries)."""
    groups = defaultdict(list)
    for m in sorted(cols):
        groups[tuple(sorted(lab[i] for i in m))].append(m)
    dim, support, big, extra = 0, set(), 0, []
    for members in groups.values():
        at = {m: a for a, m in enumerate(members)}
        rows = defaultdict(list)
        for a, m in enumerate(members):
            for o, op in enumerate(ops):
                for im, z in images(m, op).items():
                    if z:
                        rows[(o, im)].append((a, z))
        if not rows:
            dim += len(members)
            support |= set(members)
            continue
        big = max(big, len(members))
        assert len(members) <= 2100, len(members)
        g = np.zeros((len(members), len(members)))
        for e in rows.values():
            ix, zz = np.array([a for a, _ in e]), np.array([z for _, z in e])
            g[np.ix_(ix, ix)] += np.outer(zz, zz)
        del rows
        w, vec = np.linalg.eigh(g)
        null = vec[:, w < 1e-8 * max(1.0, w[-1])].T
        dim += len(null)
        diag = (null**2).sum(0)
        support |= {m for m, a in at.items() if diag[a] > 1e-12}
        wcols = [a for m, a in at.items() if m in watch]
        if wcols and len(null):
            u, sv, _ = np.linalg.svd(null[:, wcols], full_matrices=False)
            for k in np.flatnonzero(sv > 1e-9):
                extra.append((members, u[:, k] @ null))
        del g, vec
        bt.guard()
    return dim, support, big, extra


def poly_grad(monos, coef, v):
    """value and largest |d/dx_i| of sum coef * monomial at the complex point v (double precision)."""
    val, grad = 0j, np.zeros(len(v), complex)
    for m, z in zip(monos, coef, strict=True):
        if abs(z) < 1e-13:
            continue
        cnt = Counter(m)
        t = z * np.prod([v[i] ** e for i, e in cnt.items()])
        val += t
        for i, e in cnt.items():
            grad[i] += z * e * v[i] ** (e - 1) * np.prod([v[j] ** f for j, f in cnt.items() if j != i])
    return abs(val), float(np.abs(grad).max())


def compare(cert_path, out, zeros_path):
    c, cert, f74, x, _ = bt.setup(cert_path)
    pos = {s: a for a, s in enumerate(f74)}
    z = np.load(Path(out) / "w_terms.npz")
    cw = cert_w(cert)
    zeros = {tuple(sorted(pos[i] for i in m)) for m in json.loads(Path(zeros_path).read_text())["zero monomials"] if all(i in pos for i in m)}
    ops, lab = ops_of(cert), blocks_of(cert)
    pts = {name: np.array([complex(float(a), float(b)) for a, b in p["v"]]) for name, p in cert["points"].items()}
    names = [cert["fields"][i]["name"] for i in range(len(f74))]
    res = {"hidden multiplets of the 74 (size: number)": dict(Counter(Counter(lab).values()))}
    for d in range(3, 11):
        mine = [tuple(int(a) for a in r) for r in z[f"p{d}"]]
        flag = {m for m, f in zip(mine, z[f"i{d}"], strict=True) if f}
        mine = set(mine)
        theirs = {m for m in cw if len(m) == d}
        zd = {m for m in zeros if len(m) == d}
        dim_all, sup_all, big, _ = invariants(mine, ops, lab)
        dim_th, sup_th, _, _ = invariants(theirs, ops, lab)
        dim_cut, sup_cut, _, extra = invariants(mine - zd, ops, lab, watch=frozenset(mine - zd - theirs))
        res[d] = {"mine, rules G S H P N": len(mine), "mine without those flagged by the hidden-spin shortcut": len(mine - flag), "theirs before zeros": THEIRS[d], "equal": len(mine - flag) == THEIRS[d],
                  "in the certificate": len(theirs), "certificate inside mine": theirs <= mine, "their zeros of this degree": len(zd), "zeros inside mine": zd <= mine,
                  "flagged monomials that are in the support of an invariant (the shortcut is wrong there)": len(flag & sup_all), "unflagged monomials outside every invariant": len(mine - flag - sup_all),
                  "invariants on my monomials: dimension, support": [dim_all, len(sup_all)], "after removing their zeros: dimension, support": [dim_cut, len(sup_cut)],
                  "invariants on the monomials of the certificate: dimension, support": [dim_th, len(sup_th)], "theirs left": THEIRS_LEFT[d],
                  "support after zeros equals the certificate": sup_cut == theirs, "in the certificate but not in my support": len(theirs - sup_cut), "in my support but not in the certificate": len(sup_cut - theirs),
                  "of these, flagged by the shortcut": len((sup_cut - theirs) & flag), "invariants missing in the certificate": len(extra), "largest block": big}
        if extra:
            res[d]["missing invariants at the stored points: largest |d/dx_i| with unit norm of the coefficients (max, median over the invariants)"] = {
                name: [float(max(g)), float(np.median(g))] for name, v in pts.items() for g in [[poly_grad(mm, co, v)[1] for mm, co in extra]]}
            mm, co = min(extra, key=lambda t: int((np.abs(t[1]) > 1e-9).sum()))
            res[d]["smallest missing invariant (coefficient, fields)"] = [[round(float(c0), 6), [names[i] for i in m]] for m, c0 in zip(mm, co, strict=True) if abs(c0) > 1e-9][:12]
            res[d]["example monomials (mine only), positions"] = [list(m) for m in sorted(sup_cut - theirs)[:3]]
        say("degree", d, json.dumps(res[d]))
    # invariance of the stored coefficients
    mp.mp.dps = 50
    worst = mp.mpf(0)
    for op in ops:
        acc = defaultdict(lambda: mp.mpc(0))
        for m, (a, b) in cw.items():
            zc = mp.mpc(mp.mpf(a), mp.mpf(b))
            for im, k in images(m, op).items():
                acc[im] += k * zc
        worst = max([worst, *(abs(v) for v in acc.values())])
    res["largest coefficient of (root operator) W, stored coefficients"] = float(worst)
    say("invariance of the stored W", float(worst))
    (Path(out) / "compare.json").write_text(json.dumps(res, indent=1))


def load_points(cert):
    return {name: [mp.mpc(mp.mpf(a), mp.mpf(b)) for a, b in p["v"]] for name, p in cert["points"].items()}


def gradient(mono, coef, v):
    """value of the monomial and {i: d/dx_i}."""
    cnt = Counter(mono)
    zero = [i for i in cnt if v[i] == 0]
    if len(zero) > 1 or (zero and cnt[zero[0]] > 1):
        return mp.mpc(0), {}
    if zero:
        val = coef
        for i, e in cnt.items():
            if i != zero[0]:
                val *= v[i] ** e
        return mp.mpc(0), {zero[0]: val}
    val = coef
    for i, e in cnt.items():
        val *= v[i] ** e
    return val, {i: e * val / v[i] for i, e in cnt.items()}


def points(cert_path, out):
    mp.mp.dps = 50
    cert = bt.load_cert(cert_path)
    cw = {m: mp.mpc(mp.mpf(a), mp.mpf(b)) for m, (a, b) in cert_w(cert).items()}
    n = len(cert["fields"])
    q, xi = np.array(cert["Q"]), np.array(cert["xi"])
    res = {}
    for name, v in load_points(cert).items():
        f = {d: [mp.mpc(0)] * n for d in range(3, 11)}
        s = {d: [mp.mpf(0)] * n for d in range(3, 11)}
        wval, on, biggest = {d: mp.mpc(0) for d in range(3, 11)}, 0, mp.mpf(0)
        for m, z in cw.items():
            val, g = gradient(m, z, v)
            d = len(m)
            wval[d] += val
            on += val != 0
            biggest = max(biggest, abs(val))
            for i, t in g.items():
                f[d][i] += t
                s[d][i] += abs(t)
        mod = [abs(t) ** 2 for t in v]
        dt = [sum(mod[i] * mp.mpf(float(q[i, a])) for i in range(n)) - mp.mpf(float(xi[a])) for a in range(len(xi))]
        ds = [sum(mod[i] * abs(mp.mpf(float(q[i, a]))) for i in range(n)) + abs(mp.mpf(float(xi[a]))) for a in range(len(xi))]
        rt = [sum(mp.conj(v[i]) * mp.mpf(float(zz)) * v[j] for i, j, zz in r) for r in cert["roots"]]
        dpart = sum(t**2 for t in dt) / 2 + sum(abs(t) ** 2 for t in rt)
        cut, order = {}, {}
        tot, stot = [mp.mpc(0)] * n, [mp.mpf(0)] * n
        for d in range(3, 11):
            lower = mp.sqrt(sum(t**2 for t in stot))
            part, spart = mp.sqrt(sum(abs(t) ** 2 for t in f[d])), mp.sqrt(sum(t**2 for t in s[d]))
            worst = max((abs(f[d][i]) / stot[i] for i in range(n) if stot[i] > 0 and v[i] != 0), default=mp.mpf(0))
            tot, stot = [a + b for a, b in zip(tot, f[d], strict=True)], [a + b for a, b in zip(stot, s[d], strict=True)]
            cut[d] = float(sum(abs(t) ** 2 for t in tot) + dpart)
            order[d] = {"|F part| (norm over the fields)": float(part), "norm of the sums of moduli": float(spart), "|F part| over the norm of the moduli of all lower parts": float(part / lower) if lower else None,
                        "largest over the fields that are on, |F_i part| / moduli of lower parts": float(worst), "|W part|": float(abs(wval[d]))}
        rel = max(abs(tot[i]) / stot[i] for i in range(n) if stot[i] > 0)
        reld = max(abs(a) / b for a, b in zip(dt, ds, strict=True))
        av = sorted((float(abs(t)) for t in v), reverse=True)
        res[name] = {"fields on": int(sum(t != 0 for t in v)), "largest |x|": av[0], "number of |x| > 0.3": int(sum(a > 0.3 for a in av)), "ten largest |x|": [round(a, 3) for a in av[:10]], "V with W cut at degree": cut,
                     "V stored by them": cert["points"][name]["V at storing"], "largest relative F at degree 10": float(rel), "largest relative D": float(reld), "D and root part of V": float(dpart),
                     "a zero at degree 10 (V < 1e-50, relative F and D < 1e-9)": bool(cut[10] < 1e-50 and rel < 1e-9 and reld < 1e-9), "monomials on": int(on), "largest |monomial|": float(biggest),
                     "|W| at degree 10": float(abs(sum(wval.values()))),
                     "fields on whose degree-10 moduli exceed the degree-9 ones": int(sum(1 for i in range(n) if v[i] != 0 and s[10][i] > s[9][i])), "same, degree 9 over degree 8": int(sum(1 for i in range(n) if v[i] != 0 and s[9][i] > s[8][i])),
                     "largest ratio of moduli degree 10 / degree 9 over the fields on": float(max((s[10][i] / s[9][i] for i in range(n) if v[i] != 0 and s[9][i] > 0), default=0)), "by order": order}
        say(name, json.dumps({k: w for k, w in res[name].items() if k != "by order"}))
        say("  orders", json.dumps(order))
    (Path(out) / "points.json").write_text(json.dumps(res, indent=1))


def gram_eig(a):
    """Singular values (ascending) and right singular vectors (columns) of an mp matrix, from A^H A at 40 digits."""
    e, vec = mp.eighe(a.H * a)
    return [mp.sqrt(max(t, mp.mpf(0))) for t in e], vec


def to_mp(a):
    a = np.asarray(a, dtype=object)
    return mp.matrix(a.tolist()) if a.ndim == 2 else mp.matrix([a.tolist()])


def masses(cert_path, out, zeros_path, draws=6):
    mp.mp.dps = 40
    c, cert, f74, x, _ = bt.setup(cert_path)
    with gzip.open(Path(out) / "tensor_terms.json.gz", "rt", encoding="utf8") as h:
        tt = json.load(h)
    legs, rows = tt["legs"], tt["rows"]
    zeros = {tuple(sorted(m)) for m in json.loads(Path(zeros_path).read_text())["zero monomials"]}
    shape = {t: tuple(len(lg) for lg in legs[t]) for t in legs}
    par = {t: [np.array([p for _, _, p in lg]) for lg in legs[t]] for t in legs}
    f = np.array(f74)
    # which rows the zero rules of the first code remove
    killed = []
    for name, e, _k, _fl, row in rows:
        st = [legs[name][a][i][1] for a, i in enumerate(np.unravel_index(e, shape[name]))]
        killed.append(tuple(sorted([*st, *f[row].tolist()])) in zeros)
    killed = np.array(killed)
    say("tensor terms", len(rows), "removed by their list of zeros", int(killed.sum()))
    # third selection: where every leg is neutral under the hidden roots without hypercharge, the vevs of a term must lie in a hidden invariant; elsewhere the shortcut is kept
    ops, lab = ops_of(cert), blocks_of(cert)
    hid_neutral = [ci for ci, r in enumerate(c.hroots) if (r @ c.g @ c.y36) == 0]
    groups = defaultdict(list)
    for a, (name, e, k, _fl, _row) in enumerate(rows):
        groups[(name, e, k)].append(a)
    keep, covered = np.zeros(len(rows), bool), 0
    for (name, e, _k), mem in groups.items():
        st = [legs[name][a][i][1] for a, i in enumerate(np.unravel_index(e, shape[name]))]
        if np.abs(c.hw[st][:, hid_neutral]).any():
            for a in mem:
                keep[a] = not rows[a][3]
            continue
        covered += len(mem)
        _, sup, _, _ = invariants({tuple(rows[a][4]) for a in mem}, ops, lab)
        for a in mem:
            keep[a] = tuple(rows[a][4]) in sup
    flagged = np.array([r[3] for r in rows])
    counts = {"terms": len(rows), "flagged by the shortcut": int(flagged.sum()), "removed by their list of zeros": int(killed.sum()), "terms whose legs are hidden neutral (true invariance used)": covered,
              "kept by true invariance or shortcut": int(keep.sum()), "flagged but kept (the shortcut is wrong there)": int((keep & flagged).sum()), "unflagged but outside every invariant": int((~keep & ~flagged).sum())}
    say(json.dumps(counts))
    ph = {"Q": 0, "u": 1, "d": 1, "e": 1, "L": 0, "Hu": 1, "Hd": 1}
    # the H_u of the cubic top: its cubic slice has one entry
    cub = defaultdict(set)
    for name, e, k, _fl, _row in rows:
        if name == "yu" and k == 0:
            a, b, h = np.unravel_index(e, shape["yu"])
            cub[int(h)].add((int(a), int(b)))
    hu_rows = np.flatnonzero(par["ML"][0] == ph["Hu"])
    hd_cols = np.flatnonzero(par["ML"][1] == ph["Hd"])
    tops = {h: sorted(v) for h, v in cub.items()}
    top_h = [h for h, v in tops.items() if len({a for a, _ in v}) == 1 or len({b for _, b in v}) == 1]
    info = {"cubic Q u H entries by H (index among the H: [Q, u])": {str(h): v for h, v in tops.items()}, "H keys": [k for k, _, _ in legs["yu"][2]], "Q keys": [k for k, _, _ in legs["yu"][0]], "u keys": [k for k, _, _ in legs["yu"][1]],
            "H_u candidates (rows of the Higgs block)": hu_rows.tolist()}
    say(json.dumps(info))
    assert len(top_h) >= 1
    top = top_h[0]
    # eaten e pairs: root vectors with hypercharge acting on the vevs
    at = {(c.id[i][0], tuple(c.q[i])): i for i in range(len(c.q))}
    e_state = {s: a for a, (_, s, _) in enumerate(legs["Me"][1])}
    eb_state = {s: a for a, (_, s, _) in enumerate(legs["Me"][0])}
    charged = [r for r in c.allroots if not any(r @ c.g @ zz for zz in c.smroots) and (r @ c.g @ c.y36) != 0]
    links = {"e": [], "eb": []}
    for r in charged:
        for a, s in enumerate(f74):
            j = at.get((c.id[s][0], tuple(c.q[s] + r)))
            if j in e_state:
                links["e"].append((e_state[j], a))
            if j in eb_state:
                links["eb"].append((eb_state[j], a))
    say("roots with hypercharge", len(charged), "links to e", links["e"], "to eb", links["eb"])
    res = {"info": info, "counts": counts, "eaten links": links, "points": {}}
    for name, v in load_points(cert).items():
        vals = []
        for _n, _e, _k, _fl, row in rows:
            t = mp.mpc(1)
            for a in row:
                t *= v[a]
            vals.append(t)
        vbig = float(cert["points"][name]["V at storing"])
        least = max(1e-12, 10 * vbig**0.5)
        per = []
        for variant in VARIANTS:
            for dr in range(draws):
                rng = np.random.default_rng(7700 + dr)
                mod, phase = rng.uniform(0.5, 1.5, len(rows)), rng.uniform(0, 2 * np.pi, len(rows))
                ten = {t: np.full(shape[t], mp.mpc(0), dtype=object) for t in shape}
                for a, (tn, e, k, _fl, _row) in enumerate(rows):
                    if (variant == VARIANTS[1] and (killed[a] or _fl)) or (variant == VARIANTS[2] and not keep[a]):
                        continue
                    m = 1.0 if len(shape[tn]) + k == 3 else float(mod[a])
                    ten[tn][np.unravel_index(e, shape[tn])] += mp.mpc(m * np.cos(phase[a]), m * np.sin(phase[a])) * vals[a]
                per.append({"variant": variant, "draw": dr, "Higgs block moduli": [float(abs(t)) for t in ten["ML"][np.ix_(hu_rows, hd_cols)].ravel()], **numbers(ten, par, ph, hu_rows, hd_cols, top, links, v, least)})
            bt.guard()
        res["points"][name] = {"least mass counted": least, "draws": per, "summary": summary(per)}
        say(name, json.dumps(res["points"][name]["summary"]))
    (Path(out) / "masses.json").write_text(json.dumps(res, indent=1))


def numbers(ten, par, ph, hu_rows, hd_cols, top, links, v, least):
    out = {}
    fl = lambda z: [float(t) for t in z]  # noqa: E731
    # Q
    sq, vq = gram_eig(to_mp(ten["MQ"]))
    lq = vq[:, :3]
    out["Q"] = fl(sq[3:])
    # d
    md = ten["Md"]
    ob, od = np.flatnonzero(par["Md"][0] == ph["d"]), np.flatnonzero(par["Md"][1] == ph["d"])
    eb_, ev = np.flatnonzero(par["Md"][0] != ph["d"]), np.flatnonzero(par["Md"][1] != ph["d"])
    so, vo = gram_eig(to_mp(md[np.ix_(ob, od)]))
    ld = vo[:, : len(od) - len(ob)]
    se, _ = gram_eig(to_mp(md[np.ix_(eb_, ev)]))
    out["d"] = sorted(fl(so[len(od) - len(ob):]) + fl(se))
    out["even d"] = fl(se)
    # e, with the eaten pair taken out
    me = to_mp(ten["Me"])
    g1, g2 = mp.zeros(me.cols, 1), mp.zeros(me.rows, 1)
    for a, j in links["e"]:
        g1[a] += v[j]
    for a, j in links["eb"]:
        g2[a] += v[j]
    n1, n2 = mp.norm(g1), mp.norm(g2)
    eaten = int(n1 > 1e-9 and n2 > 1e-9)
    out["vector"] = [float(mp.sqrt((n1**2 + n2**2) / 2))] if eaten else []
    p2, p1 = mp.eye(me.cols), mp.eye(me.rows)
    if eaten:
        _, q2 = mp.eighe(g1 * g1.H)
        _, q1 = mp.eighe(g2 * g2.H)
        p2, p1 = q2[:, : me.cols - 1], q1[:, : me.rows - 1]                    # orthogonal complements (eigenvalue zero first)
    mproj = p1.T * me * p2
    s_e, v_e = gram_eig(mproj)
    nlight = mproj.cols - mproj.rows
    le = p2 * v_e[:, :nlight]
    out["e"] = fl(s_e[nlight:])
    out["light e"] = nlight
    # L and Higgs
    ml = ten["ML"]
    hb = to_mp(ml[np.ix_(hu_rows, hd_cols)])
    sh, vh = gram_eig(hb)
    _, uh = gram_eig(hb.H)                                                     # right vectors of M^H: conjugates give the light H_u
    hd = vh[:, 0]
    hu = uh[:, 0].apply(mp.conj)
    out["mu"] = float(sh[0])
    out["mu GeV"] = float(sh[0]) * MS
    out["top weight"] = float(abs(hu[list(hu_rows).index(top)]) ** 2)
    la, lb = np.flatnonzero(par["ML"][0] != ph["Hu"]), np.flatnonzero(par["ML"][1] == ph["L"])
    sl, vl = gram_eig(to_mp(ml[np.ix_(la, lb)]))
    ll = vl[:, : len(lb) - len(la)]
    out["L"] = sorted(fl(sh[1:]) + fl(sl[len(lb) - len(la):]))
    out["W3"] = [float(abs(2 * t)) for t in ten["MW3"].ravel()]
    out["octet"] = [float(abs(2 * t)) for t in ten["Moctet"].ravel()]
    # Yukawas on the light states
    yu_t, yd_t, ye_t = ten["yu"], ten["yd"], ten["ye"]
    hcol = [list(np.flatnonzero(par[t][2] == p)) for t, p in (("yu", ph["Hu"]), ("yd", ph["Hd"]), ("ye", ph["Hd"]))]
    yu = mp.zeros(3, yu_t.shape[1])
    for i in range(3):
        for b in range(yu_t.shape[1]):
            yu[i, b] = sum(yu_t[a, b, hcol[0][k]] * lq[a, i] * hu[k] for a in range(yu_t.shape[0]) for k in range(len(hcol[0])))
    dcol = list(np.flatnonzero(par["yd"][1] == ph["d"]))
    yd = mp.zeros(3, 3)
    for i in range(3):
        for j in range(3):
            yd[i, j] = sum(yd_t[a, dcol[b], hcol[1][k]] * lq[a, i] * ld[b, j] * hd[k] for a in range(yd_t.shape[0]) for b in range(len(dcol)) for k in range(len(hcol[1])))
    lrow = list(np.flatnonzero(par["ye"][0] == ph["L"]))
    ye = mp.zeros(3, le.cols)
    for i in range(3):
        for j in range(le.cols):
            ye[i, j] = sum(ye_t[lrow[a], b, hcol[2][k]] * ll[a, i] * le[b, j] * hd[k] for a in range(len(lrow)) for b in range(ye_t.shape[1]) for k in range(len(hcol[2])))
    for nm, y in (("yu", yu), ("yd", yd), ("ye", ye)):
        s, _ = gram_eig(y)
        out[nm] = fl(s[-3:])
    up, dn, lep = out["yu"], out["yd"], out["ye"]
    low = lambda *t: int(sum(z < least for k in t for z in out[k]))  # noqa: E731
    out["massless"] = {k: low(k) for k in ("Q", "d", "e", "L", "W3", "octet")}
    rk = lambda y: y[0] > 1e-12  # noqa: E731
    out["checks"] = {"2 mu": out["mu GeV"] <= 1e10, "3 H_u of the top": out["top weight"] >= 0.9, "4 Q, d, octet with mass": low("Q", "d", "octet") == 0, "5 e with mass": low("e") == 0, "6 L, W3 with mass": low("L", "W3") == 0,
                     "10 up hierarchy": bool(rk(up) and up[1] <= 0.03 * up[2] and up[0] <= 1e-3 * up[2]), "11 bottom/top": bool(rk(dn) and 1e-3 <= dn[2] / up[2] <= 0.1),
                     "12 tau/bottom": bool(rk(lep) and 0.1 <= lep[2] / max(dn[2], 1e-30) <= 10)}
    out["ratios"] = {"y_t over the cubic coupling": up[2], "charm/top": up[1] / up[2], "up/top": up[0] / up[2], "bottom/top": dn[2] / up[2], "strange/bottom": dn[1] / dn[2], "down/bottom": dn[0] / dn[2], "tau/bottom": lep[2] / dn[2],
                     "mu/tau": lep[1] / lep[2], "e/tau": lep[0] / lep[2]}
    return out


def summary(per):
    out = {}
    for variant in VARIANTS:
        sel = [p for p in per if p["variant"] == variant]
        s = {"checks passed (of the draws)": {k: int(sum(p["checks"][k] for p in sel)) for k in sel[0]["checks"]}, "massless (max over the draws)": {k: max(p["massless"][k] for p in sel) for k in sel[0]["massless"]},
             "eaten e pairs": len(sel[0]["vector"]), "vector mass": sel[0]["vector"]}
        three = lambda z: [float(f"{t:.3g}") for t in (min(z), float(np.median(z)), max(z))]  # noqa: E731
        s["min, median, max"] = {k: three([p["ratios"][k] for p in sel]) for k in sel[0]["ratios"]} | {"mu GeV": three([p["mu GeV"] for p in sel]), "top weight": three([p["top weight"] for p in sel])}
        for k in ("Q", "d", "e", "L", "W3", "octet"):
            s["min, median, max"][f"lightest {k} pair, GeV"] = three([min(p[k]) * MS for p in sel])
            s["min, median, max"][f"heaviest {k} pair, GeV"] = three([max(p[k]) * MS for p in sel])
        out[variant] = s
    return out


def frame(cert_path, out, starts=12):
    from scipy.linalg import expm
    from scipy.optimize import minimize

    cert = bt.load_cert(cert_path)
    n = len(cert["fields"])
    gens = []
    for r in cert["roots"]:
        z = np.zeros((n, n))
        for i, j, w in r:
            z[i, j] = w
        gens += [z, z.T]
    basis = []                                                               # closure under commutators
    def add(m):
        if np.abs(m).max() < 1e-12:
            return False
        if basis:
            b = np.array([t.ravel() for t in basis]).T
            if np.linalg.matrix_rank(np.c_[b, m.ravel()], 1e-9) == b.shape[1]:
                return False
        basis.append(m)
        return True
    todo = [g for g in gens if add(g)]
    while todo:
        g = todo.pop()
        for h in list(basis):
            k = g @ h - h @ g
            if add(k):
                todo.append(k)
    anti = []
    for m in basis:
        for t in (m - m.T, 1j * (m + m.T)):
            if np.abs(t).max() > 1e-12:
                b = np.array([np.r_[u.ravel().real, u.ravel().imag] for u in anti]).T if anti else np.zeros((2 * n * n, 0))
                col = np.r_[t.ravel().real, t.ravel().imag]
                if np.linalg.matrix_rank(np.c_[b, col], 1e-9) > b.shape[1]:
                    anti.append(t.astype(complex))
    say("complex dimension of the algebra generated by the stored operators", len(basis), "real unitary generators", len(anti))
    ex = np.zeros((len(cert["W"]["exponents"]), n))
    for a, e in enumerate(cert["W"]["exponents"]):
        for i, p in e:
            ex[a, i] = p
    val = lambda u: np.exp(ex @ np.log(np.where(np.abs(u) > 1e-300, u, 1e-300).astype(complex)))  # noqa: E731
    res = {"complex dimension of the algebra": len(basis), "real unitary generators": len(anti)}
    for name, p in cert["points"].items():
        v = np.array([complex(float(a), float(b)) for a, b in p["v"]])
        base = float((np.abs(val(v)) ** 2).sum())
        on0 = int((ex[:, v == 0].sum(1) == 0).sum())

        def cost(t, v=v, base=base):
            return float((np.abs(val(expm(sum(x * g for x, g in zip(t, anti, strict=True))) @ v)) ** 2).sum()) / base

        rng, best = np.random.default_rng(7700), (1.0, np.zeros(len(anti)))
        for k in range(int(starts)):
            r = minimize(lambda t: np.log(cost(t) + 1e-300), rng.normal(size=len(anti)) * (0.3, 1, 3)[k % 3], method="BFGS", options={"maxiter": 150, "gtol": 1e-10})
            if cost(r.x) < best[0]:
                best = (cost(r.x), r.x)
            bt.guard()
        r = minimize(lambda t: np.log(cost(t) + 1e-300), best[1], method="BFGS", options={"maxiter": 400, "gtol": 1e-13})
        if cost(r.x) < best[0]:
            best = (cost(r.x), r.x)
        g = expm(sum(x * h for x, h in zip(best[1], anti, strict=True)))
        u = g @ v
        small = np.abs(u) < 1e-6 * np.abs(u).max()
        res[name] = {"monomials on at the stored point": on0, "of": len(ex), "least sum |monomial|^2 after a unitary rotation, over its value now": best[0], "unitary to": float(np.abs(g.conj().T @ g - np.eye(n)).max()),
                     "fields below 1e-6 of the largest after it": int(small.sum()), "monomials with no such field": int((ex[:, small].sum(1) == 0).sum()), "largest |monomial| after it over the largest now": float(np.abs(val(u)).max() / np.abs(val(v)).max()),
                     "|u| of the fields that went off, largest": float(np.abs(u[small]).max(initial=0) / np.abs(u).max())}
        say(name, json.dumps(res[name]))
    (Path(out) / "frame.json").write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    {"compare": compare, "points": points, "masses": masses, "frame": frame}[sys.argv[1]](*sys.argv[2:])
