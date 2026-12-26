# ruff: noqa: E501
"""551D40AD725A, character 39: second code (task 551d-second). My b565_second_* code pointed at this content, plus what is specific to it.

Uses: the field list, the rules G, S, H, P, N (b565_second_terms), the stored points, stored coefficients of W, the stored hidden root operator, and the stored
gauge generators and exact cubic and quartic numbers of chosen_551d_quartic.json. Imports nothing of the first code.
  fields  CERT DIR             spectrum, parity, hidden multiplets (who can form a singlet alone), D terms, anomalies, electric charges
  w       CERT DIR             W monomials of the even neutral fields, degree 3 to 10 (b565_second_terms.w_terms)
  compare DIR CERT [CERT ...]  my monomials and true hidden invariants against the monomials of each certificate
  points  DIR CERT [CERT ...]  F, D, V at every stored point (mpmath, 50 digits), by degree
  tensors CERT DIR             mass and Yukawa terms to total degree 8
  masses  CERT DIR DRAWS       masses, mu, Yukawas, checks at the best point, shortcut against true invariance, exact cubic and quartic numbers
  eight   CERT DIR             the degree-7 point against my degree-8 terms
Memory: stops itself above 190 MB of private bytes (b565_second_terms.guard).
"""

import gzip
import itertools
import json
import sys
from collections import Counter, defaultdict
from math import factorial
from pathlib import Path

import b565_second_terms as bt

bt.FIELDS = "a2cubed_551D40AD725A_fields.json"
bt.PARITIES = lambda: None  # noqa: E731

import b565_second_eval as be  # noqa: E402
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

say = bt.say
DATA = bt.DATA
GST = 1.12
MS = 1.12 * 1.217e18
EXACT = "chosen_551d_quartic.json"


def hidden_ops(c):
    """Stored generators of the hidden roots on all states: {root index of c.hroots: (raise, lower)} as lists (to, from, z)."""
    gens = json.loads((DATA / EXACT).read_text())["generators"]
    out = {}
    for ch, links in gens:
        for ci, r in enumerate(c.hroots):
            for sgn in (1, -1):
                if list(ch) == (sgn * r).tolist():
                    assert all(abs(im) < 1e-12 for *_, im in links)
                    out.setdefault(ci, {})[sgn] = [(int(a), int(b), float(z)) for a, b, z, _ in links]
    return out, len(gens)


def factors(c):
    h = np.array(c.hroots)
    g = h @ c.g @ h.T
    lab = list(range(len(h)))
    for i in range(len(h)):
        for j in range(len(h)):
            if g[i, j] and lab[i] != lab[j]:
                a, b = lab[i], lab[j]
                lab = [a if t == b else t for t in lab]
    return [[i for i in range(len(h)) if lab[i] == t] for t in sorted(set(lab))]


def alone(states, hw, ops, kmax=6):
    """Dimension of the hidden invariants in Sym^k of one hidden multiplet (its states), k = 2 to kmax."""
    out = {}
    st = list(states)
    op_list = []
    for pair in ops.values():
        for links in pair.values():
            d = defaultdict(list)
            for a, b, z in links:
                if a in st and b in st:
                    d[st.index(a)].append((st.index(b), z))
            op_list.append(d)
    for k in range(2, kmax + 1):
        monos = [m for m in itertools.combinations_with_replacement(range(len(st)), k) if not hw[[st[i] for i in m]].sum(0).any()]
        if not monos:
            out[k] = 0
            continue
        dim, _, _, _ = be.invariants(set(monos), op_list, [0] * len(st))
        out[k] = int(dim)
    return out


def null(monos, ops):
    """Rows: a basis of the polynomials on `monos` annihilated by every operator."""
    n = len(monos)
    rows = defaultdict(list)
    for a, m in enumerate(monos):
        for o, op in enumerate(ops):
            for im, z in be.images(m, op).items():
                if z:
                    rows[(o, im)].append((a, z))
    if not rows:
        return np.eye(n)
    assert n <= 2300, n
    g = np.zeros((n, n))
    for e in rows.values():
        ix, zz = np.array([a for a, _ in e]), np.array([z for _, z in e])
        g[np.ix_(ix, ix)] += np.outer(zz, zz)
    del rows
    w, vec = np.linalg.eigh(g)
    return vec[:, w < 1e-8 * max(1.0, w[-1])].T.copy()


class Full:
    """Invariance under the whole hidden group (all stored hidden root generators, on all components of every hidden multiplet), restricted afterwards to the allowed states."""

    def __init__(self, c, allowed):
        self.c, self.allowed = c, set(allowed)
        ops, _ = hidden_ops(c)
        self.ops = []
        for pair in ops.values():
            for lk in pair.values():
                d = defaultdict(list)
                for a, b, z in lk:
                    d[a].append((b, z))
                self.ops.append(d)
        grp = defaultdict(list)
        for i, (m, _h) in enumerate(c.id):
            grp[(m, tuple(c.sm[i]))].append(i)
        self.grp = {i: tuple(v) for v in grp.values() for i in v}
        self.charged = {i for i in range(len(c.q)) if np.abs(c.hw[list(self.grp[i])]).any()}
        self.cache, self.big = {}, 0

    def split(self, states):
        return tuple(sorted(s for s in states if s in self.charged)), tuple(sorted(s for s in states if s not in self.charged))

    def block(self, ch):
        """For the hidden multiplets of the charged states `ch`: ({allowed monomial: column}, null basis on those columns, all zero-weight monomials, dimension of the invariants)."""
        key = tuple(sorted(self.grp[s] for s in ch))
        if key not in self.cache:
            parts = [list(itertools.combinations_with_replacement(g, e)) for g, e in Counter(key).items()]
            monos = []
            for comb in itertools.product(*parts):
                m = tuple(sorted(itertools.chain(*comb)))
                if not self.c.hw[list(m)].sum(0).any():
                    monos.append(m)
            nb = null(monos, self.ops)
            cols = [a for a, m in enumerate(monos) if all(t in self.allowed for t in m)]
            self.big = max(self.big, len(monos))
            self.cache[key] = ({monos[a]: k for k, a in enumerate(cols)}, nb[:, cols].copy(), len(monos), len(nb))
            bt.guard()
        return self.cache[key]

    def inside(self, states):
        """Is this monomial of states in the support of an invariant of the whole hidden group?"""
        ch, _ = self.split(states)
        cols, nb, _, _ = self.block(ch)
        return ch in cols and float((nb[:, cols[ch]] ** 2).sum()) > 1e-12


def fields(cert_path, out):
    c, cert, f62, x, info = bt.setup(cert_path)
    res = {"states": len(c.q), "multiplets (Standard Model)": len(c.top), "flip": bool(c.flip), "by type": {k: len(v) for k, v in sorted(c.by.items())}, "even neutral fields in the certificate": len(f62), **info,
           "type and parity, mine": dict(sorted(Counter(f"{c.name[k]}{x[k]}" for k in c.top if c.name[k] != "1").items())), "neutral multiplets even, odd": [sum(1 for k in c.by["1"] if x[k] == s) for s in (0, 1)]}
    res["net families"] = {t: len(c.by[b]) - len(c.by[a]) for t, (a, b) in {"Q": ("Qb", "Q"), "u": ("ub", "u"), "d": ("db", "d"), "e": ("eb", "e"), "L": ("H", "L")}.items()}
    # electric charge of the colourless states: T3 + Y = weak weight / 2 + 6Y / 6
    colourless = [i for i in range(len(c.q)) if not c.sm[i, :2].any()]
    res["colourless states with a non-integer electric charge"] = int(sum(1 for i in colourless if (3 * c.sm[i, 2] + c.sm[i, 3]) % 6))
    res["colourless states"] = len(colourless)
    # hidden group
    fac = factors(c)
    ops, ngen = hidden_ops(c)
    h = np.array(c.hroots)
    res["hidden"] = {"positive roots orthogonal to the Standard Model roots": len(c.hroots), "of them with hypercharge": int(sum(1 for r in c.hroots if (r @ c.g @ c.y36) != 0)), "factors (positive roots each)": [len(f) for f in fac],
                     "stored generators": ngen, "of them hidden roots (both signs)": int(sum(len(v) for v in ops.values())), "root lengths over the colour root length": [int(r @ c.g @ r) // int(c.smroots[0] @ c.g @ c.smroots[0]) for r in h]}
    hm = defaultdict(list)
    for (m, _hh), v in c.mult.items():
        hm[m] += v
    table, both, single = Counter(), [], []
    in62 = {c.id[i][0] for i in f62}
    for m, st in sorted(hm.items()):
        k0 = next(k for k in c.mult if k[0] == m)
        ch = tuple(int(np.abs(c.hw[st][:, f]).any()) for f in fac)
        nh = len({c.id[i][1] for i in st})
        table[f"{c.name[k0]} | hidden components {nh} | charged under factors {ch} | {'in the 62' if m in in62 else 'not in the 62'}"] += 1
        if sum(ch) >= 2:
            both.append(m)
        if any(ch) and c.name[k0] == "1":
            inv = alone(st, c.hw, ops)
            if any(inv.values()):
                single.append([m, inv])
    res["hidden"]["multiplets"] = dict(sorted(table.items()))
    res["hidden"]["multiplets charged under two factors"] = both
    res["hidden"]["of them among the 62 even neutral fields"] = sorted(set(both) & in62)
    res["hidden"]["neutral multiplets that alone form a hidden singlet in Sym^2..6 (multiplet, dimension by degree)"] = single
    res["hidden"]["hidden Dynkin labels of the 62 (pattern: count)"] = dict(Counter(str(tuple(int(t) for t in c.hw[i])) for i in f62))
    # D terms and anomalies
    chol = np.linalg.cholesky(c.g.astype(float))
    a = c.q / bt.U @ chol
    t_all = a.sum(0)
    cos = lambda u, v: float(u @ v / np.linalg.norm(u) / np.linalg.norm(v))  # noqa: E731
    index = {3: {"Q": 1.0, "Qb": 1.0, "u": 0.5, "ub": 0.5, "d": 0.5, "db": 0.5, "octet": 3.0}, 2: {"Q": 1.5, "Qb": 1.5, "L": 0.5, "H": 0.5, "W3": 2.0}}
    res["anomalies"] = {"|Tr q| / 24": float(np.linalg.norm(t_all)) / 24}
    for grp, tab in index.items():
        vec = sum(tab.get(c.name[k], 0) * a[v].mean(0) for k, v in c.mult.items())
        res["anomalies"][f"SU({grp})^2 U(1): cosine with Tr q, and its norm over |Tr q| / 24"] = [cos(vec, t_all), float(np.linalg.norm(vec) / np.linalg.norm(t_all) * 24)]
    res["anomalies"]["hidden roots (sum of weight^2 q / 4): cosine with Tr q, norm over |Tr q| / 24"] = [[cos(hh, t_all), float(np.linalg.norm(hh) / np.linalg.norm(t_all) * 24)] for ci in range(len(c.hroots))
                                                                                                         for hh in [((c.hw[:, ci].astype(float) ** 2)[:, None] * a).sum(0) / 4]]
    sv = np.linalg.svd(a[[c.top[k] for k in c.by["1"]]], full_matrices=False)
    w = sv[2][: int((sv[1] > 1e-8).sum())].T
    mine_q = a[f62] @ w
    theirs_q, theirs_xi = np.array(cert["Q"]), np.array(cert["xi"])
    rot = np.linalg.lstsq(mine_q, theirs_q, rcond=None)[0]
    res["D terms"] = {"directions": int(w.shape[1]), "theirs": int(theirs_q.shape[1]), "rank of the charges of the 62": int(np.linalg.matrix_rank(mine_q, 1e-9)), "largest |Q theirs - Q mine . R|": float(np.abs(mine_q @ rot - theirs_q).max()),
                      "R orthogonal to": float(np.abs(rot.T @ rot - np.eye(len(rot))).max()), "largest |xi theirs - xi mine . R|": float(np.abs(-(t_all @ w) / 48 / np.pi**2 @ rot - theirs_xi).max()),
                      "largest |xi theirs|": float(np.abs(theirs_xi).max()), "trace outside the directions": float(np.abs(t_all - (t_all @ w) @ w.T).max())}
    # the stored root operator against the root links and the stored generators
    pos = {s: k for k, s in enumerate(f62)}
    at = {(c.id[i][0], tuple(c.q[i])): i for i in range(len(c.q))}
    links = set()
    leaving = 0
    for r in [*c.hroots, *(-r for r in c.hroots)]:
        for s in f62:
            j = at.get((c.id[s][0], tuple(c.q[s] + r)))
            if j is not None:
                if j in pos:
                    links.add((pos[j], pos[s]))
                else:
                    leaving += 1
    cl = {(i, j) for r in cert["roots"] for i, j, _ in r} | {(j, i) for r in cert["roots"] for i, j, _ in r}
    gen_match = {}
    for ci, pair in ops.items():
        for sgn, lk in pair.items():
            sub = sorted((pos[a], pos[b], z) for a, b, z in lk if a in pos and b in pos)
            gen_match[f"root {ci} sign {sgn}: links inside the 62"] = len(sub)
            for r in cert["roots"]:
                if sub == sorted((i, j, float(z)) for i, j, z in r):
                    gen_match[f"root {ci} sign {sgn}"] = "equal to the stored root operator of the certificate"
    res["hidden roots on the 62"] = {"links by a hidden root": len(links), "links of the stored operator and transpose": len(cl), "stored links that are root links": len(cl & links), "root links outside the stored operator": len(links - cl),
                                    "links from one of the 62 to a state outside": leaving, "stored generators restricted to the 62": gen_match}
    Path(out).mkdir(parents=True, exist_ok=True)
    (Path(out) / "fields.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


def full_w(full, f, monos):
    """Even monomials (positions) grouped by (neutral part, hidden multiplets of the charged part): {key: [(monomial, charged states)]}."""
    groups = defaultdict(list)
    for m in monos:
        ch, ne = full.split(f[list(m)].tolist())
        groups[(ne, tuple(sorted(full.grp[t] for t in ch)))].append((m, ch))
    return groups


def compare(out, *cert_paths):
    z = np.load(Path(out) / "w_terms.npz")
    res = {}
    for path in cert_paths:
        c, cert, f62, _, _ = bt.setup(path)
        f = np.array(f62)
        pos = {t: k for k, t in enumerate(f62)}
        full = Full(c, f62)
        cw = be.cert_w(cert)
        cwc = {m: complex(float(a), float(b)) for m, (a, b) in cw.items()}
        ops, lab = be.ops_of(cert), be.blocks_of(cert)
        pts = {name: np.array([complex(float(a), float(b)) for a, b in pt["v"]]) for name, pt in cert["points"].items()}
        r = {}
        for d in sorted({len(m) for m in cw}):
            mine = [tuple(int(a) for a in row) for row in z[f"p{d}"]]
            flag = {m for m, fl in zip(mine, z[f"i{d}"], strict=True) if fl}
            mine = set(mine)
            theirs = {m for m in cw if len(m) == d}
            dim_k, sup_k, _, _ = be.invariants(mine, ops, lab)
            dim_th, sup_th, _, _ = be.invariants(theirs, ops, lab)
            sup_full, dim_full, dim_full_unflagged, outside_rules, removed, w2, r2 = set(), 0, 0, 0, {}, 0.0, 0.0
            for (ne, _key), mem in full_w(full, f, mine | theirs).items():
                cols, nb, _, _ = full.block(mem[0][1])
                ix = {m: cols[ch] for m, ch in mem}
                norm = (nb**2).sum(0)
                sup_full |= {m for m, k in ix.items() if norm[k] > 1e-12 and m in mine}
                mi = [k for m, k in ix.items() if m in mine]
                dim_full += int(np.linalg.matrix_rank(nb[:, mi], 1e-9)) if len(nb) and mi else 0
                un = [k for m, k in ix.items() if m in mine and m not in flag]
                dim_full_unflagged += int(np.linalg.matrix_rank(nb[:, un], 1e-9)) if len(nb) and un else 0
                outside_rules += int(sum(1 for k in range(nb.shape[1]) if norm[k] > 1e-12 and k not in set(ix.values())))
                w = np.zeros(nb.shape[1], complex)
                back = {}
                for ch, k in cols.items():
                    m = tuple(sorted([*(pos[t] for t in ne), *(pos[t] for t in ch)]))
                    back[k] = m
                    w[k] = cwc.get(m, 0)
                if np.abs(w).any():
                    proj = nb.T @ np.linalg.lstsq(nb.T, w, rcond=None)[0] if len(nb) else np.zeros_like(w)
                    w2 += float((np.abs(w) ** 2).sum())
                    r2 += float((np.abs(w - proj) ** 2).sum())
                    for k in range(len(w)):
                        if abs(w[k] - proj[k]) > 1e-12:
                            removed[back[k]] = w[k] - proj[k]
            miss = flag & sup_full
            r[d] = {"mine, rules G S H P N": len(mine), "flagged by the shortcut": len(flag), "mine without the flagged": len(mine - flag), "in the certificate": len(theirs), "certificate equals mine without the flagged": theirs == mine - flag,
                    "monomials inside an invariant of the whole hidden group": len(sup_full), "flagged but inside one (missing in their table)": len(miss), "in their table but outside every invariant of the whole group": len((mine - flag) - sup_full),
                    "even monomials inside an invariant that fail my rules G S H P N": outside_rules,
                    "free coefficients: invariants of the whole group restricted to the even fields, on my monomials": dim_full, "the same on the unflagged monomials only": dim_full_unflagged,
                    "free coefficients in their W: invariants of the stored root only, on their monomials": dim_th, "the same on my monomials": dim_k,
                    "their stored coefficients: norm of the part outside the invariants of the whole group, over the norm": float((r2 / w2) ** 0.5) if w2 else None, "largest block": full.big}
            if miss:
                r[d]["missing monomials (field names)"] = [[cert["fields"][i]["name"] for i in m] for m in sorted(miss)[:4]]
                r[d]["missing monomials at the stored points: largest |d/dx_i| of a single one, unit coefficient"] = {name: float(max(grad_norm({m: 1.0}, v)[1] for m in miss)) for name, v in pts.items()}
            if removed:
                r[d]["part of their W outside the invariants, at the stored points: norm of its gradient, largest component"] = {name: list(grad_norm(removed, v)) for name, v in pts.items()}
            say(Path(path).name, "degree", d, json.dumps(r[d]))
        mp.mp.dps = 50
        worst = mp.mpf(0)
        for op in ops:
            acc = defaultdict(lambda: mp.mpc(0))
            for m, (a, b) in cw.items():
                zc = mp.mpc(mp.mpf(a), mp.mpf(b))
                for im, k in be.images(m, op).items():
                    acc[im] += k * zc
            worst = max([worst, *(abs(v) for v in acc.values())])
        r["largest coefficient of (stored root operator) W"] = float(worst)
        ex = json.loads((DATA / EXACT).read_text())
        chk = {}
        for key, d, scale in (("C3", 3, 1.0), ("lambda", 4, GST)):
            stored = {tuple(sorted(pos[i] for i in st)): v for st, v in ex[key] if all(i in pos for i in st)}
            nz = {m: v for m, v in stored.items() if abs(v) > 1e-9}
            theirs = {m: v for m, v in cwc.items() if len(m) == d}
            mine = {tuple(int(a) for a in row) for row in z[f"p{d}"]}
            dev = [abs(theirs[m] - scale * nz[m] / np.prod([factorial(e) for e in Counter(m).values()])) for m in theirs if m in nz]
            chk[key] = {"stored entries on the 62": len(stored), "non-zero": len(nz), "monomials of the certificate": len(theirs), "of them in the stored list": len(dev), "largest |certificate - stored x factor|": float(max(dev, default=0)),
                        "stored non-zero entries not in the certificate": len(set(nz) - set(theirs)), "stored non-zero entries allowed by my rules": len(set(nz) & mine), "my monomials stored as zero or absent": len(mine - set(nz))}
        r["exact numbers"] = chk
        say(json.dumps(chk), "invariance under the stored root", float(worst))
        res[Path(path).name] = r
    (Path(out) / "compare.json").write_text(json.dumps(res, indent=1))


def grad_norm(poly, v):
    """(norm, largest component) of the gradient of sum coef * monomial at the complex point v (double precision)."""
    grad = np.zeros(len(v), complex)
    for m, zc in poly.items():
        cnt = Counter(m)
        for i, e in cnt.items():
            grad[i] += zc * e * v[i] ** (e - 1) * np.prod([v[j] ** k for j, k in cnt.items() if j != i])
    return float(np.linalg.norm(grad)), float(np.abs(grad).max())


def points(out, *cert_paths):
    mp.mp.dps = 50
    res = {}
    for path in cert_paths:
        cert = bt.load_cert(path)
        cw = {m: mp.mpc(mp.mpf(a), mp.mpf(b)) for m, (a, b) in be.cert_w(cert).items()}
        degs = sorted({len(m) for m in cw})
        n = len(cert["fields"])
        q, xi = np.array(cert["Q"]), np.array(cert["xi"])
        for name, v in be.load_points(cert).items():
            f = {d: [mp.mpc(0)] * n for d in degs}
            s = {d: [mp.mpf(0)] * n for d in degs}
            on = 0
            for m, zc in cw.items():
                val, g = be.gradient(m, zc, v)
                on += val != 0
                for i, t in g.items():
                    f[len(m)][i] += t
                    s[len(m)][i] += abs(t)
            mod = [abs(t) ** 2 for t in v]
            dt = [sum(mod[i] * mp.mpf(float(q[i, a])) for i in range(n)) - mp.mpf(float(xi[a])) for a in range(len(xi))]
            ds = [sum(mod[i] * abs(mp.mpf(float(q[i, a]))) for i in range(n)) + abs(mp.mpf(float(xi[a]))) for a in range(len(xi))]
            rt = [sum(mp.conj(v[i]) * mp.mpf(float(zz)) * v[j] for i, j, zz in r) for r in cert["roots"]]
            dpart = sum(t**2 for t in dt) / 2 + sum(abs(t) ** 2 for t in rt)
            tot, stot, cut, order = [mp.mpc(0)] * n, [mp.mpf(0)] * n, {}, {}
            for d in degs:
                tot, stot = [a + b for a, b in zip(tot, f[d], strict=True)], [a + b for a, b in zip(stot, s[d], strict=True)]
                cut[d] = float(sum(abs(t) ** 2 for t in tot) + dpart)
                order[d] = [float(mp.sqrt(sum(abs(t) ** 2 for t in f[d]))), float(mp.sqrt(sum(t**2 for t in s[d])))]
            rel = max(abs(tot[i]) / stot[i] for i in range(n) if stot[i] > 0)
            reld = max(abs(a) / b for a, b in zip(dt, ds, strict=True))
            av = sorted((float(abs(t)) for t in v), reverse=True)
            top = degs[-1]
            res[f"{Path(path).name} | {name}"] = {
                "degree": top, "fields on": int(sum(t != 0 for t in v)), "largest |x|": av[0], "least |x| on": min(a for a in av if a > 0), "number of |x| > 0.3": int(sum(a > 0.3 for a in av)), "V stored by them": cert["points"][name]["V at storing"],
                "V, mine": cut[top], "V with W cut at degree": cut, "largest relative F": float(rel), "largest relative D": float(reld), "D and root part of V": float(dpart), "monomials on": int(on),
                "a zero (V < 1e-50, relative F and D < 1e-9, V within a factor 10 of theirs)": bool(cut[top] < 1e-50 and rel < 1e-9 and reld < 1e-9 and 0.1 < cut[top] / float(cert["points"][name]["V at storing"]) < 10),
                "by degree: |F part|, norm of the sums of moduli of dW": order, "fields on whose moduli of the top degree exceed those two degrees lower": int(sum(1 for i in range(n) if v[i] != 0 and s[top][i] > s[top - 2][i]))}
            say(f"{Path(path).name} | {name}", json.dumps(res[f"{Path(path).name} | {name}"]))
    (Path(out) / "points.json").write_text(json.dumps(res, indent=1))


def tensors(cert_path, out):
    bt.tensors(cert_path, out, 10)


def exact_table():
    ex = json.loads((DATA / EXACT).read_text())
    tab = {}
    for key, scale in (("C3", 1.0), ("lambda", GST)):
        for st, v in ex[key]:
            tab[tuple(sorted(st))] = scale * v / np.prod([factorial(e) for e in Counter(st).values()])
    return tab


def blocks(par, name):
    """For a mass tensor (rows: conjugates, columns: matter): for each parity (rows, columns)."""
    return {p: (np.flatnonzero(par[name][0] == p), np.flatnonzero(par[name][1] == p)) for p in (0, 1)}


def numbers(ten, par, top_h, least):
    out, fl = {}, lambda z: [float(t) for t in z]  # noqa: E731
    light, fam = {}, {}
    for name, typ in (("MQ", "Q"), ("Md", "d"), ("Me", "e"), ("ML", "L")):
        bl = blocks(par, name)
        fp = [p for p, (r, cc) in bl.items() if len(cc) - len(r) == 3]
        assert len(fp) == 1, (name, {p: (len(r), len(cc)) for p, (r, cc) in bl.items()})
        fam[typ] = fp[0]
        r, cc = bl[fp[0]]
        if len(r):
            sv, vec = be.gram_eig(be.to_mp(ten[name][np.ix_(r, cc)]))
            light[typ] = (cc, vec[:, :3])
            m_f = fl(sv[3:])
        else:
            light[typ] = (cc, mp.eye(3))
            m_f = []
        r2, c2 = bl[1 - fp[0]]
        assert len(r2) == len(c2), (name, len(r2), len(c2))
        if name == "ML":
            hb = be.to_mp(ten[name][np.ix_(r2, c2)])
            sh, vh = be.gram_eig(hb)
            _, uh = be.gram_eig(hb.H)
            hd, hu = (c2, vh[:, 0]), (r2, uh[:, 0].apply(mp.conj))
            out["mu"] = float(sh[0])
            out["mu GeV"] = float(sh[0]) * MS
            out["top weight"] = float(abs(hu[1][list(r2).index(top_h)]) ** 2) if top_h in r2 else 0.0
            out["Higgs block moduli"] = [float(abs(t)) for t in ten[name][np.ix_(r2, c2)].ravel()]
            m_o = fl(sh[1:])
        elif len(r2):
            so, _ = be.gram_eig(be.to_mp(ten[name][np.ix_(r2, c2)]))
            m_o = fl(so)
        else:
            m_o = []
        out[typ] = sorted(m_f + m_o)
        out[f"{typ} other parity"] = m_o
    out["W3"] = [float(abs(2 * t)) for t in ten["MW3"].ravel()]
    out["octet"] = [float(abs(2 * t)) for t in ten["Moctet"].ravel()]
    ucol = np.flatnonzero(par["yu"][1] == Counter(par["yu"][1].tolist()).most_common(1)[0][0])
    (qc, lq), (dc, ld), (ec, le), (lc, ll) = light["Q"], light["d"], light["e"], light["L"]
    yu = mp.zeros(3, len(ucol))
    for i in range(3):
        for b in range(len(ucol)):
            yu[i, b] = sum(ten["yu"][qc[a], ucol[b], hu[0][k]] * lq[a, i] * hu[1][k] for a in range(len(qc)) for k in range(len(hu[0])))
    yd, ye = mp.zeros(3, 3), mp.zeros(3, 3)
    for i in range(3):
        for j in range(3):
            yd[i, j] = sum(ten["yd"][qc[a], dc[b], hd[0][k]] * lq[a, i] * ld[b, j] * hd[1][k] for a in range(len(qc)) for b in range(len(dc)) for k in range(len(hd[0])))
            ye[i, j] = sum(ten["ye"][lc[a], ec[b], hd[0][k]] * ll[a, i] * le[b, j] * hd[1][k] for a in range(len(lc)) for b in range(len(ec)) for k in range(len(hd[0])))
    for nm, y in (("yu", yu), ("yd", yd), ("ye", ye)):
        s, _ = be.gram_eig(y)
        out[nm] = fl(s[-3:])
    up, dn, lep = out["yu"], out["yd"], out["ye"]
    low = lambda *t: int(sum(z < least for k in t for z in out[k]))  # noqa: E731
    out["massless"] = {k: low(k) for k in ("Q", "d", "e", "L", "W3", "octet")}
    out["ranks (singular values above 1e-12 of the largest)"] = {nm: int(sum(t > 1e-12 * max(out[nm][2], 1e-300) for t in out[nm])) for nm in ("yu", "yd", "ye")}
    gev = lambda k: [t * MS for t in out[k]]  # noqa: E731
    bt_ = dn[2] / up[2] if up[2] > 0 else 0.0
    out["checks"] = {"3 mu <= 7.9e10 GeV (their median m_S)": out["mu GeV"] <= 10**10.9, "3 mu <= 1e12 GeV": out["mu GeV"] <= 1e12,
                     "8 pairs": low("Q", "d", "e", "L", "W3", "octet") == 0 and min(gev("Q") + gev("d") + gev("octet")) > 2500 and min(gev("e") + gev("L") + gev("W3")) > 1000,
                     "9 top": bool(up[2] * out["top weight"] ** 0.5 >= 0.4 and up[2] >= 0.4), "10 up": bool(up[2] > 0 and up[1] <= 0.03 * up[2] and 1e-7 * up[2] <= up[0] <= 1e-3 * up[2]),
                     "11 bottom/top": bool(1e-3 <= bt_ <= 0.96), "12 tau/bottom": bool(dn[2] > 0 and 0.1 <= lep[2] / dn[2] <= 10)}
    z = lambda a, b: a / b if b > 0 else float("nan")  # noqa: E731
    out["_vec"] = {"Q": (qc, lq), "d": (dc, ld), "e": (ec, le), "L": (lc, ll), "u": ucol, "hu": hu, "hd": hd, "even d": blocks(par, "Md")[1 - fam["d"]], "yu": yu, "yd": yd, "ye": ye}
    out["ratios"] = {"y_t": up[2], "charm/top": z(up[1], up[2]), "up/top": z(up[0], up[2]), "bottom/top": z(dn[2], up[2]), "strange/bottom": z(dn[1], dn[2]), "down/bottom": z(dn[0], dn[2]), "tau/bottom": z(lep[2], dn[2]),
                     "mu/tau": z(lep[1], lep[2]), "e/tau": z(lep[0], lep[2])}
    return out


def load_tensors(cert_path, out):
    c, cert, f62, x, _ = bt.setup(cert_path)
    with gzip.open(Path(out) / "tensor_terms.json.gz", "rt", encoding="utf8") as h:
        tt = json.load(h)
    legs, rows = tt["legs"], tt["rows"]
    shape = {t: tuple(len(lg) for lg in legs[t]) for t in legs}
    par = {t: [np.array([p for _, _, p in lg]) for lg in legs[t]] for t in legs}
    f = np.array(f62)
    st_of = [[legs[name][a][i][1] for a, i in enumerate(np.unravel_index(e, shape[name]))] for name, e, _k, _fl, _row in rows]
    # invariance of the full term (legs included) under the whole hidden group
    used = sorted({t for st in st_of for t in st})
    full = Full(c, [*f62, *used])
    keep = np.array([full.inside([*st_of[a], *f[rows[a][4]].tolist()]) for a in range(len(rows))])
    flagged = np.array([bool(r[3]) for r in rows])
    deg = np.array([len(shape[r[0]]) + r[2] for r in rows])
    tab = exact_table()
    exact = np.array([tab.get(tuple(sorted([*st_of[a], *f[rows[a][4]].tolist()])), np.nan) if deg[a] <= 4 else np.nan for a in range(len(rows))])
    return c, cert, f62, legs, rows, shape, par, st_of, keep, flagged, deg, exact


def masses(cert_path, out, draws=200, total=7, tag="masses"):
    mp.mp.dps = 40
    draws, total = int(draws), int(total)
    c, cert, f62, legs, rows, shape, par, st_of, keep, flagged, deg, exact = load_tensors(cert_path, out)
    by = lambda mask: {f"{t} {d}": int(((np.array([r[0] for r in rows]) == t) & (deg == d) & mask).sum()) for t in shape for d in range(2, 11) if ((np.array([r[0] for r in rows]) == t) & (deg == d) & mask).any()}  # noqa: E731
    counts = {"terms to total degree 10": len(rows), "flagged by the shortcut": int(flagged.sum()), "inside a true invariant": int(keep.sum()), "flagged but inside a true invariant (the shortcut drops them)": int((flagged & keep).sum()),
              "unflagged but outside every invariant": int((~flagged & ~keep).sum()), "by tensor and total degree: all": by(np.ones(len(rows), bool)), "by tensor and total degree: flagged but inside an invariant": by(flagged & keep),
              "by tensor and total degree: unflagged outside every invariant": by(~flagged & ~keep),
              "terms of total degree 3 and 4": int((deg <= 4).sum()), "of them with a stored exact number": int((~np.isnan(exact)).sum()), "of them stored non-zero": int((np.abs(np.nan_to_num(exact)) > 1e-9).sum()),
              "of them inside a true invariant but stored as zero or absent": int(((deg <= 4) & keep & ~(np.abs(np.nan_to_num(exact)) > 1e-9)).sum()),
              "stored non-zero but outside every invariant": int(((deg <= 4) & ~keep & (np.abs(np.nan_to_num(exact)) > 1e-9)).sum())}
    say(json.dumps(counts))
    # the H_u of the cubic top
    cub = defaultdict(list)
    for a, (name, e, k, _fl, _row) in enumerate(rows):
        if name == "yu" and k == 0 and abs(np.nan_to_num(exact[a])) > 1e-9:
            cub[int(np.unravel_index(e, shape["yu"])[2])].append([*(int(t) for t in np.unravel_index(e, shape["yu"])[:2]), float(exact[a])])
    info = {"cubic Q u H entries with a stored non-zero number, by H index: [Q, u, value]": {str(h): v for h, v in cub.items()}, "H keys": [k for k, _, _ in legs["yu"][2]], "Q keys": [k for k, _, _ in legs["yu"][0]],
            "u keys": [k for k, _, _ in legs["yu"][1]], "parities of the legs": {t: [p.tolist() for p in par[t]] for t in par}}
    say(json.dumps(info))
    res = {"counts": counts, "info": info, "total degree": total, "points": {}}
    for name, v in be.load_points(cert).items():
        vals = []
        for _n, _e, _k, _fl, row in rows:
            t = mp.mpc(1)
            for a in row:
                t *= v[a]
            vals.append(t)
        least = max(1e-12, 10 * float(cert["points"][name]["V at storing"]) ** 0.5)
        # which H_u is the top: the one whose cubic entry is on the light Q (decided by the numbers; candidates are those with a cubic entry)
        per = []
        for variant, sel in (("their selection (shortcut)", ~flagged), ("true hidden invariance", keep)):
            for law in ("log-uniform 1/3 to 3", "uniform 0.5 to 1.5"):
                nd = draws if law.startswith("log") else max(draws // 4, 6)
                for dr in range(nd):
                    rng = np.random.default_rng(7710 + dr)
                    u1, phase = rng.uniform(0, 1, len(rows)), rng.uniform(0, 2 * np.pi, len(rows))
                    mod = 3.0 ** (2 * u1 - 1) if law.startswith("log") else 0.5 + u1
                    ten = {t: np.full(shape[t], mp.mpc(0), dtype=object) for t in shape}
                    for a, (tn, e, _k, _fl, _row) in enumerate(rows):
                        if deg[a] > total or not sel[a]:
                            continue
                        if deg[a] <= 4:
                            if not abs(np.nan_to_num(exact[a])) > 1e-9:
                                continue
                            co = mp.mpf(float(exact[a]))
                        else:
                            co = mp.mpc(mod[a] * np.cos(phase[a]), mod[a] * np.sin(phase[a]))
                        ten[tn][np.unravel_index(e, shape[tn])] += co * vals[a]
                    best = None
                    for h in cub:
                        o = numbers(ten, par, h, least)
                        if best is None or o["top weight"] > best["top weight"]:
                            best = o
                    best.pop("_vec", None)
                    per.append({"variant": variant, "law": law, "draw": dr, **best})
                bt.guard()
                say(name, variant, law, "done")
        res["points"][name] = {"least mass counted": least, "summary": summary(per), "draws": per}
        say(name, json.dumps(res["points"][name]["summary"]))
    (Path(out) / f"{tag}.json").write_text(json.dumps(res))


def summary(per):
    out = {}
    for key in sorted({(p["variant"], p["law"]) for p in per}):
        sel = [p for p in per if (p["variant"], p["law"]) == key]
        qs = lambda zz: [float(f"{t:.3g}") for t in np.nanquantile(np.array(zz, float), [0, 0.05, 0.5, 0.95, 1])]  # noqa: E731
        s = {"draws": len(sel), "pass fraction": {k: float(np.mean([p["checks"][k] for p in sel])) for k in sel[0]["checks"]},
             "all computed checks together (3 with their median m_S, 8, 9, 10, 11, 12)": float(np.mean([all(v for k, v in p["checks"].items() if k != "3 mu <= 1e12 GeV") for p in sel])),
             "histogram of the number passed of those six": dict(sorted(Counter(sum(v for k, v in p["checks"].items() if k != "3 mu <= 1e12 GeV") for p in sel).items())),
             "massless (max over the draws)": {k: max(p["massless"][k] for p in sel) for k in sel[0]["massless"]}, "ranks (min over the draws)": {k: min(p["ranks (singular values above 1e-12 of the largest)"][k] for p in sel) for k in ("yu", "yd", "ye")},
             "min, 5 %, median, 95 %, max": {k: qs([p["ratios"][k] for p in sel]) for k in sel[0]["ratios"]} | {"mu GeV": qs([p["mu GeV"] for p in sel]), "top weight": qs([p["top weight"] for p in sel])}}
        for k in ("Q", "d", "e", "L", "W3", "octet"):
            s["min, 5 %, median, 95 %, max"][f"lightest {k} pair, GeV"] = qs([min(p[k]) * MS for p in sel])
        s["log10 pair masses GeV, first draw"] = {k: [round(float(np.log10(max(t * MS, 1e-300))), 2) for t in sel[0][k]] for k in ("Q", "d", "e", "L", "W3", "octet")}
        s["log10 masses GeV of the d pairs of the other parity, first draw"] = [round(float(np.log10(max(t * MS, 1e-300))), 2) for t in sel[0]["d other parity"]]
        s["Higgs block moduli, first draw"] = sel[0]["Higgs block moduli"]
        out[" | ".join(key)] = s
    return out


def eight(cert_path, out):
    """The degree-7 point against my own degree-8 monomials (true invariants): size of the new F part, equations with one term."""
    mp.mp.dps = 50
    c, cert, f62, _, _ = bt.setup(cert_path)
    f, full = np.array(f62), Full(c, f62)
    z = np.load(Path(out) / "w_terms.npz")
    cw = be.cert_w(cert)
    names = [f["name"] for f in cert["fields"]]
    n = len(names)
    res = {}
    for name, v in be.load_points(cert).items():
        on = [t != 0 for t in v]
        r = {"fields on": int(sum(on))}
        for d in (8, 9, 10):
            mine = {tuple(int(a) for a in row) for row in z[f"p{d}"]}
            flag = {tuple(int(a) for a in row) for row, f in zip(z[f"p{d}"], z[f"i{d}"], strict=True) if f}
            sup = {m for m in mine if full.inside(f[list(m)].tolist())}
            for label, mset in (("invariants of the whole hidden group", sup), ("their selection (shortcut)", mine - flag)):
                terms = defaultdict(list)                                     # F equation -> monomials of degree d whose derivative is on
                w_on = 0
                for m in mset:
                    cnt = Counter(m)
                    off = [i for i in cnt if not on[i]]
                    if not off:
                        w_on += 1
                        for i in cnt:
                            terms[i].append(m)
                    elif len(off) == 1 and cnt[off[0]] == 1:
                        terms[off[0]].append(m)
                lower = Counter()
                for m in cw:
                    cnt = Counter(m)
                    off = [i for i in cnt if not on[i]]
                    if not off:
                        for i in cnt:
                            lower[i] += 1
                    elif len(off) == 1 and cnt[off[0]] == 1:
                        lower[off[0]] += 1
                single = [i for i, t in terms.items() if len(t) == 1 and lower[i] == 0]
                mods = {i: [float(abs(be.gradient(m, mp.mpc(1), v)[1][i])) for m in t] for i, t in terms.items()}
                rng = np.random.default_rng(7710)
                fnorm = []
                for _ in range(20):
                    tot = 0.0
                    for _i, t in mods.items():
                        ph = rng.uniform(0, 2 * np.pi, len(t))
                        md = 3.0 ** rng.uniform(-1, 1, len(t))
                        tot += abs((np.array(t) * md * np.exp(1j * ph)).sum()) ** 2
                    fnorm.append(tot**0.5)
                r[f"degree {d}, {label}"] = {"monomials": len(mset), "monomials with every field on": w_on, "F equations with a term of this degree on": len(terms), "of them for a field that is off": int(sum(1 for i in terms if not on[i])),
                                              "equations with exactly one term of this degree and none of lower degree": len(single), "their fields": [names[i] for i in single][:20],
                                              "norm of the F part with random coefficients (median of 20 draws, per-monomial draws)": float(np.median(fnorm)), "norm of the sums of moduli": float(np.sqrt(sum(sum(t) ** 2 for t in mods.values()))),
                                              "largest single term": float(max((max(t) for t in mods.values()), default=0))}
        # size of the degree-7 part for scale
        s7 = [mp.mpf(0)] * n
        for m, (a, b) in cw.items():
            if len(m) == 7:
                _, g = be.gradient(m, mp.mpc(mp.mpf(a), mp.mpf(b)), v)
                for i, t in g.items():
                    s7[i] += abs(t)
        r["norm of the sums of moduli of the degree-7 part (their coefficients)"] = float(mp.sqrt(sum(t**2 for t in s7)))
        res[name] = r
        say(name, json.dumps(r))
    (Path(out) / "eight.json").write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    {"fields": fields, "w": bt.w_terms, "compare": compare, "points": points, "tensors": tensors, "masses": masses, "eight": eight}[sys.argv[1]](*sys.argv[2:])
