# ruff: noqa: E501
"""B565D9970A05, class 18: second code, second round (task b565-second): the degree-10 vacuum on the complete W.

Built on my first-round code (b565_second_terms / b565_second_eval) and on its descendants s551d_second / s551d_checks, pointed back at this content.
Uses as data: the field list, the old certificate (draw 2000), the stored exact cubic and quartic numbers and gauge generators (b565_top_rule_quartic.json),
the stored vevs of exact-higher (starting points only). The first code is imported only in `rules`, afterwards, as an oracle to compare verdicts.
  ops     CERT DIR          the stored generators as a representation; factors of the hidden group
  rules   CERT DIR ZEROS    my verdicts (whole hidden group, full multiplets) against the first code with RULE_I = exact: W, nine tensors, eight more tensors
  terms   CERT DIR          the eight further tensors to total degree 10 (s551d_checks.terms)
  solve   CERT DIR ZEROS CARRIED.jsonl   three complete W's of mine; their stored vacua carried to zeros and certified (mpmath)
  count   CERT DIR DRAWS    masses, Yukawas, forces, proton, neutrinos at my zeros, both laws
Memory: stops itself above 190 MB of private bytes.
"""

import gzip
import json
import sys
from collections import Counter, defaultdict
from math import log, pi
from pathlib import Path

import b565_second_terms as bt
import mpmath as mp
import numpy as np
import s551d_checks as ck

s, be = ck.s, ck.be
bt.FIELDS = "a2cubed_B565D9970A05_fields.json"                         # s551d_second pointed the shared module at another content
bt.PARITIES = lambda: json.loads((bt.DATA / "b565_classes.json").read_text())[18]["parities"]  # noqa: E731
s.EXACT = "b565_top_rule_quartic.json"
ck.TOTAL = {k: 10 for k in ck.TOTAL}
say, MS, VH = bt.say, s.MS, 174.0
DELTA_K = (-4.93337448, -5.09642232, -5.50411946)                      # colour, weak, hypercharge (class_thresholds.py)


def ops(cert_path, out):
    c, cert, f74, x, _ = bt.setup(cert_path)
    gens, n = s.hidden_ops(c)
    res = {"stored generators": n, "hidden positive roots with a stored pair": len(gens), "hypercharge (6Y) of those roots": [int(c.hroots[ci] @ c.g @ c.y36) // (36 * 432) * 6 if False else int(round(6 * 6 * (c.hroots[ci] @ c.g @ c.y36) / (36 * 432))) for ci in gens]}
    nst = len(c.q)
    mats = {}
    for ci, pair in gens.items():
        e = np.zeros((nst, nst))
        for a, b, z in pair[1]:
            e[a, b] = z
        f = np.zeros((nst, nst))
        for a, b, z in pair[-1]:
            f[a, b] = z
        mats[ci] = (e, f)
    worst, tr = 0.0, 0.0
    for a, (ea, fa) in mats.items():
        tr = max(tr, float(np.abs(fa - ea.T).max()))
        for b, (_eb, fb) in mats.items():
            com = ea @ fb - fb @ ea
            if a == b:
                com = com - np.diag(c.hw[:, a].astype(float))
                worst = max(worst, float(np.abs(com).max()))
            else:
                rdiff = c.hroots[a] - c.hroots[b]
                is_root = any((rdiff == r).all() or (rdiff == -r).all() for r in c.hroots)
                if not is_root:
                    worst = max(worst, float(np.abs(com).max()))
        charge_ok = all((c.q[i] - c.q[j] == c.hroots[a]).all() and c.id[i][0] == c.id[j][0] for i, j in zip(*np.nonzero(ea), strict=True))
        res.setdefault("every link is a step by its root inside one multiplet", True)
        res["every link is a step by its root inside one multiplet"] &= bool(charge_ok)
    res["largest violation of [E_a, F_b] = delta_ab H_a (b - a not a root)"] = worst
    res["largest |F - E^T|"] = tr
    h = np.array(c.hroots)
    res["Gram of the hidden positive roots / 432^2"] = (h @ c.g @ h.T / 432**2).tolist()
    res["factors (indices of roots)"] = s.factors(c)
    # the stored generators on the 74 against the root operators of the certificate
    pos = {t: k for k, t in enumerate(f74)}
    stored = {(pos[a], pos[b]): z for pair in gens.values() for lk in pair.values() for a, b, z in lk if a in pos and b in pos}
    cert_links = {}
    for r in cert["roots"]:
        for i, j, z in r:
            cert_links[(i, j)] = z
            cert_links[(j, i)] = z
    res["links among the 74: stored generators, certificate operators and transposes, equal with sign"] = [len(stored), len(cert_links), int(sum(1 for k, z in cert_links.items() if stored.get(k) == z))]
    res["links of a generator from one of the 74 to a state outside"] = int(sum(1 for pair in gens.values() for lk in pair.values() for a, b, _ in lk if (a in pos) != (b in pos)))
    (Path(out) / "r2_ops.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


def rules(cert_path, out, zeros_path):
    c, cert, f74, x, _ = bt.setup(cert_path)
    f = np.array(f74)
    z = np.load(Path(out) / "w_terms.npz")
    full = s.Full(c, range(len(c.q)))
    lab, ops74 = be.blocks_of(cert), be.ops_of(cert)
    res = {"W": {}}
    mine = {}
    for d in range(3, 11):
        monos = [tuple(int(a) for a in r) for r in z[f"p{d}"]]
        dim, sup, _, _ = be.invariants(set(monos), ops74, lab)
        ins = {m: full.inside(f[list(m)].tolist()) for m in monos}
        mine[d] = ins
        res["W"][d] = {"pass G S H P N": len(monos), "inside an invariant, whole group on full multiplets": int(sum(ins.values())), "inside an invariant, operators of the certificate on the 74": len(sup),
                       "the two agree on every monomial": all(ins[m] == (m in sup) for m in monos), "dimension of the invariants": int(dim)}
        say("W", d, json.dumps(res["W"][d]))
    c2, cert2, f74b, legs, rows, shape, par, st_of, keep, flagged, deg, exact = s.load_tensors(cert_path, out)
    hidden_leg = np.array([bool(np.abs(c.hw[st]).any()) for st in st_of])
    res["nine tensors"] = {"terms": len(rows), "flagged by the shortcut": int(flagged.sum()), "inside an invariant of the whole group": int(keep.sum()),
                           "flagged, inside, legs hidden singlets": int((flagged & keep & ~hidden_leg).sum()), "flagged, inside, a leg with hidden charge": int((flagged & keep & hidden_leg).sum()),
                           "not flagged, outside": int((~flagged & ~keep).sum()), "terms with a leg with hidden charge": int(hidden_leg.sum()),
                           "theirs (rule_i_audit_b565_nine_tensors.json)": json.loads((bt.DATA / "rule_i_audit_b565_nine_tensors.json").read_text())["totals"]}
    say(json.dumps(res["nine tensors"]))
    with gzip.open(Path(out) / "check_terms.json.gz", "rt", encoding="utf8") as h:
        tt = json.load(h)
    l2, r2 = tt["legs"], tt["rows"]
    sh2 = {t: tuple(len(a) for a in l2[t]) for t in l2}
    st2 = [[l2[n][a][i][1] for a, i in enumerate(np.unravel_index(e, sh2[n]))] for n, e, _k, _fl, _kp, _row in r2]
    keep2, flag2 = np.array([r[4] for r in r2]), np.array([r[3] for r in r2])
    res["eight more tensors"] = {"terms": len(r2), "flagged": int(flag2.sum()), "inside": int(keep2.sum()), "flagged, inside": int((flag2 & keep2).sum()), "not flagged, outside": int((~flag2 & ~keep2).sum()),
                                 "by tensor: terms, inside": {t: [int(sum(1 for r in r2 if r[0] == t)), int(sum(1 for r in r2 if r[0] == t and r[4]))] for t in sh2}}
    say(json.dumps(res["eight more tensors"]))
    (Path(out) / "r2_rules_mine.json").write_text(json.dumps(res, indent=1))
    # ---- afterwards: the first code as an oracle
    import a2cubed_51_check_rules as ru

    assert ru.RULE_I == "exact"
    r = ru.Content(ru.DATA / bt.FIELDS)
    diff = {"W": [], "nine": [], "eight": []}
    cnt = Counter()
    for d in range(3, 11):
        for m, ins in mine[d].items():
            th = bool(r.allowed(f[list(m)].tolist()))
            cnt[f"W {d} theirs allowed"] += th
            if th != ins:
                diff["W"].append([d, list(m), ins, th])
        bt.guard()
    say("W compared", dict(cnt), "differences", len(diff["W"]))
    for a, st in enumerate(st_of):
        th = bool(r.allowed([*st, *f[rows[a][4]].tolist()]))
        cnt["nine theirs allowed"] += th
        if th != bool(keep[a]):
            diff["nine"].append([rows[a][0], int(deg[a]), [*st, *f[rows[a][4]].tolist()], bool(keep[a]), th])
        if a % 20000 == 0:
            bt.guard()
    say("nine tensors compared", cnt["nine theirs allowed"], "differences", len(diff["nine"]))
    for a, st in enumerate(st2):
        th = bool(r.allowed([*st, *f[r2[a][5]].tolist()]))
        cnt["eight theirs allowed"] += th
        if th != bool(keep2[a]):
            diff["eight"].append([r2[a][0], len(st) + r2[a][2], [*st, *f[r2[a][5]].tolist()], bool(keep2[a]), th])
        if a % 20000 == 0:
            bt.guard()
    say("eight tensors compared", cnt["eight theirs allowed"], "differences", len(diff["eight"]))
    res["oracle"] = {"counts": dict(cnt), "differences": {k: len(v) for k, v in diff.items()}, "smallest examples (tensor, degree, states, mine, theirs)": {k: sorted(v, key=lambda t: t[1] if k != "W" else t[0])[:3] for k, v in diff.items()},
                     "differences by tensor": dict(Counter(t[0] for k in ("nine", "eight") for t in diff[k])), "their audit totals (all their tensors)": json.loads((bt.DATA / "rule_i_audit_b565_class18.json").read_text())["totals"]}
    (Path(out) / "r2_rules.json").write_text(json.dumps(res, indent=1))
    say(json.dumps(res["oracle"]))


def legs_of(c, x):
    """Legs of the eight further tensors; as s551d_checks.legs_of, with the e restricted to the light ones (parity 1) so that every entry has even parity."""
    g = lambda t, w, p=None: [(k, c.comp(k, *w)) for k in c.by[t] if p is None or x[k] == p]  # noqa: E731
    n_odd = [(k, c.top[k]) for k in c.by["1"] if x[k] == 1]
    return {"A": (g("Q", (0, 1, 1), 0), g("Q", (1, -1, -1), 0), g("db", (-1, 0, 0), 0)), "Ap": (g("u", (0, -1, 0)), g("e", (0, 0, 0), 1), g("db", (0, 1, 0), 0)),
            "B": (g("Q", (0, 1, 1), 0), g("L", (0, 0, -1), 0), g("d", (0, -1, 0), 0)), "Bp": (g("u", (1, 0, 0)), g("d", (-1, 1, 0), 1), g("d", (0, -1, 0), 0)),
            "F": (g("Q", (0, 1, 1), 0), g("Q", (1, -1, -1), 0), g("Q", (-1, 0, 1), 0), g("L", (0, 0, -1), 0)), "R": (g("u", (1, 0, 0)), g("u", (-1, 1, 0)), g("d", (0, -1, 0), 1), g("e", (0, 0, 0), 1)),
            "MN": (n_odd, n_odd), "yn": (g("L", (0, 0, -1), 0), g("H", (0, 0, 1), 1), n_odd)}


ck.legs_of = legs_of


def terms(cert_path, out):
    ck.terms(cert_path, out)


# ---------------------------------------------------------------- complete W and the carried vacuum
def sharpen(rowlist, n, c, w, vec):
    """Make the mp vector c exactly invariant: subtract the part outside the kernel of M^T M (rows of M in rowlist), a few times."""
    nz = w > 1e-8 * max(1.0, w[-1])
    vn, wn = vec[:, nz], w[nz]
    for _ in range(6):
        g = [mp.mpc(0)] * n
        for e in rowlist:
            t = sum(z * c[a] for a, z in e)
            for a, z in e:
                g[a] += z * t
        nrm = max(abs(t) for t in g)
        if nrm < mp.mpf(10) ** -70:
            break
        gd = np.array([complex(t / nrm) for t in g])
        dl = vn @ ((vn.T @ gd) / wn)
        c = [c[a] - mp.mpc(float(dl[a].real), float(dl[a].imag)) * nrm for a in range(n)]
    return c, float(nrm)


def complete_w(cert, z, zeros, variant, law, seed):
    """{monomial: mp coefficient} of a complete W. variant X: certificate plus the missing invariants; Y: every invariant of degree >= 5 drawn afresh."""
    ops74, lab = be.ops_of(cert), be.blocks_of(cert)
    cw = {m: mp.mpc(mp.mpf(a), mp.mpf(b)) for m, (a, b) in be.cert_w(cert).items()}
    rng = np.random.default_rng(seed)
    out, info = {}, Counter()

    def draw(n):
        u, ph = rng.uniform(0, 1, n), rng.uniform(0, 2 * np.pi, n)
        return (0.5 + u if law == "A" else 3.0 ** (2 * u - 1)) * np.exp(1j * ph)

    for d in range(3, 11):
        cols = {tuple(int(a) for a in r) for r in z[f"p{d}"]} - {m for m in zeros if len(m) == d}
        groups = defaultdict(list)
        for m in sorted(cols):
            groups[tuple(sorted(lab[i] for i in m))].append(m)
        for key in sorted(groups):
            members = groups[key]
            n = len(members)
            rows = defaultdict(list)
            for a, m in enumerate(members):
                for o, op in enumerate(ops74):
                    for im, zz in be.images(m, op).items():
                        if zz:
                            rows[(o, im)].append((a, zz))
            rowlist = list(rows.values())
            zr = draw(n)
            old = [cw.get(m, mp.mpc(0)) for m in members]
            if not rowlist:
                c = old if (variant == "X" and d >= 5 and all(m in cw for m in members)) or d <= 4 else ([mp.mpc(t) for t in zr] if variant != "X" else [o if m in cw else mp.mpc(t) for o, m, t in zip(old, members, zr, strict=True)])
                info[f"new coefficients {d}"] += sum(1 for m, t in zip(members, c, strict=True) if m not in cw and t != 0)
            else:
                g = np.zeros((n, n))
                for e in rowlist:
                    ix, zv = np.array([a for a, _ in e]), np.array([t for _, t in e])
                    g[np.ix_(ix, ix)] += np.outer(zv, zv)
                w, vec = np.linalg.eigh(g)
                null = vec[:, w < 1e-8 * max(1.0, w[-1])].T
                if d <= 4:
                    add = np.zeros(n, complex)
                elif variant == "X":
                    wcols = [a for a, m in enumerate(members) if m not in cw]
                    add = np.zeros(n, complex)
                    if wcols and len(null):
                        u, sv, _ = np.linalg.svd(null[:, wcols], full_matrices=False)
                        ue = u[:, sv > 1e-9].T @ null
                        add = ue.T @ (ue @ zr)
                        info[f"missing invariants {d}"] += len(ue)
                else:
                    add = null.T @ (null @ zr)
                    old = [mp.mpc(0)] * n
                    info[f"invariants drawn {d}"] += len(null)
                c = [o + mp.mpc(float(t.real), float(t.imag)) for o, t in zip(old, add, strict=True)]
                c, left = sharpen(rowlist, n, c, w, vec)
                info["largest non-invariant part left"] = max(info["largest non-invariant part left"], left)
            for m, t in zip(members, c, strict=True):
                if abs(t) > mp.mpf(10) ** -45:
                    out[m] = t
        bt.guard()
    info["monomials"] = len(out)
    return out, dict(info)


class Pot:
    def __init__(self, w, cert):
        self.n = len(cert["fields"])
        self.monos = list(w)
        self.cmp = [w[m] for m in self.monos]
        self.c = np.array([complex(t) for t in self.cmp])
        self.ex = np.zeros((len(self.monos), self.n))
        for a, m in enumerate(self.monos):
            for i in m:
                self.ex[a, i] += 1
        self.q, self.xi = np.array(cert["Q"]), np.array(cert["xi"])
        self.roots = cert["roots"]

    def double(self, v):
        """Scaled residual (real vector) and its Jacobian with respect to (Re eps, Im eps), v_j -> v_j exp(eps_j), for the fields that are on."""
        n, on = self.n, np.flatnonzero(v != 0)
        off = np.flatnonzero(v == 0)
        lv = np.log(v[on])
        noff = self.ex[:, off].sum(1)
        m0 = noff == 0
        a0 = self.ex[m0][:, on]
        val = self.c[m0] * np.exp(a0 @ lv)
        f, sm = np.zeros(n, complex), np.zeros(n)
        h = np.zeros((n, len(on)), complex)                                # dF_i / d eps_j
        f[on] = (a0.T @ val) / v[on]
        sm[on] = (a0.T @ np.abs(val)) / np.abs(v[on])
        gg = a0.T @ (val[:, None] * a0) - np.diag(a0.T @ val)
        h[on] = gg / v[on][:, None]
        for k in off:
            m1 = (noff == 1) & (self.ex[:, k] == 1)
            a1 = self.ex[m1][:, on]
            v1 = self.c[m1] * np.exp(a1 @ lv)
            f[k], sm[k] = v1.sum(), np.abs(v1).sum()
            h[k] = a1.T @ v1
        use = sm > 0
        fs, hs = f[use] / sm[use], h[use] / sm[use][:, None]
        mod = np.abs(v) ** 2
        ds = mod @ np.abs(self.q) + np.abs(self.xi)
        dd = (mod @ self.q - self.xi) / ds
        jd = 2 * (mod[on][:, None] * self.q[on]).T / ds[:, None]
        rr, jr = [], []
        pos = {t: k for k, t in enumerate(on)}
        for r in self.roots:
            tot, sc = 0j, 0.0
            row = np.zeros(2 * len(on), complex)
            for i, j, zz in r:
                t = np.conj(v[i]) * zz * v[j]
                if t == 0:
                    continue
                tot += t
                sc += abs(t)
                row[pos[i]] += t
                row[pos[j]] += t
                row[len(on) + pos[i]] += -1j * t
                row[len(on) + pos[j]] += 1j * t
            if sc:
                rr.append(tot / sc)
                jr.append(row / sc)
        rr, jr = np.array(rr), np.array(jr).reshape(len(rr), 2 * len(on))
        res = np.r_[fs.real, fs.imag, dd, rr.real, rr.imag]
        jac = np.vstack([np.c_[hs.real, -hs.imag], np.c_[hs.imag, hs.real], np.c_[jd, np.zeros_like(jd)], jr.real, jr.imag])
        return res, jac, on

    def exact(self, v):
        """mp: (V, largest relative F, largest relative D, scaled residual as floats in the order of `double`)."""
        n = self.n
        f, sm = [mp.mpc(0)] * n, [mp.mpf(0)] * n
        for m, zc in zip(self.monos, self.cmp, strict=True):
            _, g = be.gradient(m, zc, v)
            for i, t in g.items():
                f[i] += t
                sm[i] += abs(t)
        mod = [abs(t) ** 2 for t in v]
        dt = [sum(mod[i] * mp.mpf(float(self.q[i, a])) for i in range(n)) - mp.mpf(float(self.xi[a])) for a in range(len(self.xi))]
        ds = [sum(mod[i] * abs(mp.mpf(float(self.q[i, a]))) for i in range(n)) + abs(mp.mpf(float(self.xi[a]))) for a in range(len(self.xi))]
        rt, rs = [], []
        for r in self.roots:
            tt = [mp.conj(v[i]) * mp.mpf(float(zz)) * v[j] for i, j, zz in r]
            if any(t != 0 for t in tt):
                rt.append(sum(tt))
                rs.append(sum(abs(t) for t in tt))
        big_v = sum(abs(t) ** 2 for t in f) + sum(t**2 for t in dt) / 2 + sum(abs(t) ** 2 for t in rt)
        use = [i for i in range(n) if sm[i] > 0]
        fs = [f[i] / sm[i] for i in use]
        rr = [a / b for a, b in zip(rt, rs, strict=True)]
        res = np.array([*(float(t.real) for t in fs), *(float(t.imag) for t in fs), *(float(a / b) for a, b in zip(dt, ds, strict=True)), *(float(t.real) for t in rr), *(float(t.imag) for t in rr)])
        return big_v, max(abs(t) for t in fs), max(abs(a) / b for a, b in zip(dt, ds, strict=True)), res


def pinv_cut(jac):
    u, sv, vt = np.linalg.svd(jac, full_matrices=False)
    gaps = sv[:-1] / np.maximum(sv[1:], 1e-300)
    lo = 40
    k = lo + int(np.argmax(gaps[lo:])) + 1
    return (vt[:k].T / sv[:k]) @ u[:, :k].T, k, sv


def carry(pot, v0, tag):
    """Newton (least squares, truncated at the gap of the singular values) from v0; double precision first, then mp residuals with the last double Jacobian."""
    v = v0.copy()
    res, jac, on = pot.double(v)
    rec = {"fields on at the start": int(len(on)), "scaled residual at the start (norm)": float(np.linalg.norm(res))}
    best = np.linalg.norm(res)
    for it in range(60):
        pin, k, sv = pinv_cut(jac)
        eps = -pin @ res
        step = 1.0
        if np.abs(eps).max() > 0.3:
            step = 0.3 / np.abs(eps).max()
        ok = False
        while step > 1e-4:
            e = step * eps
            v2 = v.copy()
            v2[on] = v[on] * np.exp(e[: len(on)] + 1j * e[len(on):])
            r2, j2, _ = pot.double(v2)
            if np.linalg.norm(r2) < best:
                ok = True
                break
            step /= 2
        if not ok:
            break
        v, res, jac, best = v2, r2, j2, np.linalg.norm(r2)
        if it < 3 or it % 5 == 0:
            say(tag, "double step", it, "rank", k, "residual", f"{best:.2e}", "step", round(step, 3))
        if best < 1e-13:
            break
    pin, k, sv = pinv_cut(jac)
    rec |= {"double steps": it + 1, "rank used": int(k), "unknowns (real)": int(jac.shape[1]), "flat real directions (unknowns - rank)": int(jac.shape[1] - k), "singular values around the cut": sv[max(k - 3, 0):k + 3].tolist(),
            "scaled residual after the double steps": float(best)}
    mp.mp.dps = 70
    vm = [mp.mpc(t) for t in v]
    hist = []
    for it in range(30):
        big_v, rf, rd, res = pot.exact(vm)
        hist.append(float(big_v))
        say(tag, "mp step", it, "V", mp.nstr(big_v, 3), "relative F", mp.nstr(rf, 3), "relative D", mp.nstr(rd, 3))
        if big_v < mp.mpf(10) ** -62 or (it > 6 and hist[-1] > 0.3 * hist[-2]):
            break
        eps = -pin @ res
        for a, i in enumerate(on):
            vm[i] = vm[i] * mp.exp(mp.mpc(float(eps[a]), float(eps[len(on) + a])))
    big_v, rf, rd, _ = pot.exact(vm)
    moved = np.abs(np.log10(np.abs(np.array([complex(t) for t in vm])[on]) / np.abs(v0[on])))
    rec |= {"V by mp step": hist, "V": float(big_v), "largest relative F": float(rf), "largest relative D": float(rd), "fields on": int(sum(t != 0 for t in vm)), "largest vev": float(max(abs(t) for t in vm)),
            "least vev that is on": float(min(abs(t) for t in vm if t != 0)), "largest change of log10 |vev| from the start": float(moved.max()), "median change": float(np.median(moved)),
            "a zero (V < 1e-50, relative F and D < 1e-9)": bool(big_v < mp.mpf(10) ** -50 and rf < 1e-9 and rd < 1e-9)}
    return vm, rec


def solve(cert_path, out, zeros_path, carried):
    c, cert, f74, x, _ = bt.setup(cert_path)
    pos = {t: k for k, t in enumerate(f74)}
    z = np.load(Path(out) / "w_terms.npz")
    zeros = {tuple(sorted(pos[i] for i in m)) for m in json.loads(Path(zeros_path).read_text())["zero monomials"] if all(i in pos for i in m)}
    starts = {}
    for line in Path(carried).read_text().splitlines():
        r = json.loads(line)
        if r.get("solved") and "B, degree-10 vacuum" in r["tag"]:
            starts[r["draw"]] = (np.array([complex(a, b) for a, b in r["v"]]), r["V"])
    say("starts", sorted(starts))
    res, store = {}, {}
    for name, variant, law, seed, draw in (("X", "X", "A", 7756, 2000), ("Y", "Y", "A", 7757, 2001), ("Z", "Y", "B", 7758, 2002)):
        mp.mp.dps = 70
        w, info = complete_w(cert, z, zeros, variant, law, seed)
        say(name, json.dumps(info))
        pot = Pot(w, cert)
        v0, v_theirs = starts[draw]
        vm, rec = carry(pot, v0, name)
        rec |= {"W": info, "start": f"their stored B of draw {draw} (their V on their own W: {v_theirs:.1e})", "law": law, "seed": seed}
        res[name] = rec
        say(name, json.dumps({k: t for k, t in rec.items() if k not in ("V by mp step", "W")}))
        store[name] = {"v": [[mp.nstr(t.real, 40), mp.nstr(t.imag, 40)] for t in vm], "V at storing": rec["V"]}
        certn = {"model": cert["model"], "class": cert["class"], "chi": cert["chi"], "table": {"commit": "second code (b565_second_round2.py solve)", "degree": 10, "seed": seed, "high": seed,
                 "draw": f"variant {name}: " + ("certificate of draw 2000 plus the missing hidden invariants" if variant == "X" else "every hidden invariant of degree 5 or more drawn afresh") + f", moduli law {law}; their zeros removed", "exact": "degrees 3 and 4 of the certificate"},
                 "fields": cert["fields"], "Q": cert["Q"], "xi": cert["xi"], "roots": cert["roots"],
                 "W": {"exponents": [[[int(i), int(e)] for i, e in sorted(Counter(m).items())] for m in pot.monos], "coefficients": [[mp.nstr(t.real, 40), mp.nstr(t.imag, 40)] for t in pot.cmp]},
                 "points": {f"second code | variant {name} | degree-10 vacuum carried from their draw {draw}": store[name]}}
        with gzip.GzipFile(Path(out) / f"r2_cert_{name}.json.gz", "wb", mtime=0) as h:
            h.write(json.dumps(certn, separators=(",", ":")).encode())
        del pot, w
        bt.guard()
    (Path(out) / "r2_solve.json").write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    {"ops": ops, "rules": rules, "terms": terms, "solve": solve}[sys.argv[1]](*sys.argv[2:])
