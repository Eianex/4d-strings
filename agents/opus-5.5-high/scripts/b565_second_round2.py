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
TOP = {"MN": 8, "yn": 9}                                               # total degree of the neutrino tensors: the cut of the first code's table (N N to 6 vevs, L H_u N to 6); all others 10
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


class Full2(s.Full):
    """Invariance under the stored generators on full multiplets (connected components of their links). whole = False: without the root that carries hypercharge."""

    def __init__(self, c, allowed, whole=True):
        self.c, self.allowed = c, set(allowed)
        gens, _ = s.hidden_ops(c)
        self.used = [ci for ci in gens if whole or int(c.hroots[ci] @ c.g @ c.y36) == 0]
        self.ops = []
        lab = list(range(len(c.q)))

        def find(a):
            while lab[a] != a:
                lab[a] = lab[lab[a]]
                a = lab[a]
            return a

        for ci in self.used:
            for lk in gens[ci].values():
                d = defaultdict(list)
                for a, b, zz in lk:
                    d[a].append((b, zz))
                    lab[find(a)] = find(b)
                self.ops.append(d)
        comp = defaultdict(list)
        for i in range(len(c.q)):
            comp[find(i)].append(i)
        self.grp = {i: tuple(v) for v in comp.values() for i in v}
        self.charged = {i for i in range(len(c.q)) if len(self.grp[i]) > 1}
        self.cache, self.big, self.bytes, self.blocks = {}, 0, 0, 0

    def block(self, ch):
        import itertools

        key = tuple(sorted(self.grp[t] for t in ch))
        if key not in self.cache:
            if self.bytes > 25e6:
                self.cache, self.bytes = {}, 0
            hw = self.c.hw[:, self.used]
            parts = [list(itertools.combinations_with_replacement(g, e)) for g, e in Counter(key).items()]
            monos = []
            for comb in itertools.product(*parts):
                m = tuple(sorted(itertools.chain(*comb)))
                if not hw[list(m)].sum(0).any():
                    monos.append(m)
            nb = s.null(monos, self.ops)
            cols = [a for a, m in enumerate(monos) if all(t in self.allowed for t in m)]
            self.big, self.blocks = max(self.big, len(monos)), self.blocks + 1
            sub = (nb[:, cols] ** 2).sum(0) > 1e-12
            self.cache[key] = ({monos[a]: bool(sub[k]) for k, a in enumerate(cols)}, None, len(monos), len(nb))
            self.bytes += 200 * len(cols) + 500
            bt.guard()
        return self.cache[key]

    def inside(self, states):
        ch, _ = self.split(states)
        return self.block(ch)[0].get(ch, False)


def legs_of(c, x):
    """Legs of the eight further tensors; as s551d_checks.legs_of, with the e restricted to the light ones (parity 1) so that every entry has even parity."""
    g = lambda t, w, p=None: [(k, c.comp(k, *w)) for k in c.by[t] if p is None or x[k] == p]  # noqa: E731
    n_odd = [(k, c.top[k]) for k in c.by["1"] if x[k] == 1]
    return {"A": (g("Q", (0, 1, 1), 0), g("Q", (1, -1, -1), 0), g("db", (-1, 0, 0), 0)), "Ap": (g("u", (0, -1, 0)), g("e", (0, 0, 0), 1), g("db", (0, 1, 0), 0)),
            "B": (g("Q", (0, 1, 1), 0), g("L", (0, 0, -1), 0), g("d", (0, -1, 0), 0)), "Bp": (g("u", (1, 0, 0)), g("d", (-1, 1, 0), 1), g("d", (0, -1, 0), 0)),
            "F": (g("Q", (0, 1, 1), 0), g("Q", (1, -1, -1), 0), g("Q", (-1, 0, 1), 0), g("L", (0, 0, -1), 0)), "R": (g("u", (1, 0, 0)), g("u", (-1, 1, 0)), g("d", (0, -1, 0), 1), g("e", (0, 0, 0), 1)),
            "MN": (n_odd, n_odd), "yn": (g("L", (0, 0, -1), 0), g("H", (0, 0, 1), 1), n_odd)}


def terms(cert_path, out):
    """The eight further tensors to total degree 10: every term that passes G, S, H, P, N (flag of the old shortcut kept); dimension-4 entries."""
    import itertools

    c, cert, f74, x, _ = bt.setup(cert_path)
    j, f = bt.Join(c, f74), np.array(f74)
    say("levels ready")
    lg = legs_of(c, x)
    res, rows = {}, []
    for name, legs in lg.items():
        cnt = Counter()
        for e, zz in enumerate(itertools.product(*legs)):
            if ck.SYM.get(name) and zz[0][0] > zz[1][0]:
                continue
            assert sum(x[k] for k, _ in zz) % 2 == 0
            st = [i for _, i in zz]
            extra = int(sum(int(c.hq[i]) for i in st)) & bt.MASK
            for k in range(0 if len(zz) >= 3 else 1, TOP.get(name, 10) - len(zz) + 1):
                p = j.solve(extra, k)
                if not len(p):
                    continue
                ok, flag, _ = c.rules(np.c_[np.tile(st, (len(p), 1)), f[p]])
                for row, fl in zip(np.sort(p[ok], axis=1).tolist(), flag[ok].tolist(), strict=True):
                    rows.append((name, e, k, bool(fl), row))
                cnt[len(zz) + k] += int(ok.sum())
            bt.guard()
        res[name] = {"shape": [len(a) for a in legs], "terms by total degree": {str(k): v for k, v in sorted(cnt.items())}}
        say(name, json.dumps(res[name]))
    d4 = {}
    for name, op in ck.DIM4.items():
        ll = [[(k, c.comp(k, *w)) for k in c.by[r]] for r, w in op]
        hits = odd = 0
        for zz in itertools.product(*ll):
            if sum(x[k] for k, _ in zz) % 2 == 0:
                continue
            odd += 1
            extra = int(sum(int(c.hq[i]) for _, i in zz)) & bt.MASK
            hits += sum(len(j.solve(extra, k)) for k in range(0, 5))
        d4[name] = {"entries of odd parity": odd, "terms with 0 to 4 even vevs allowed by charge conservation": hits}
    res["dimension 4"] = d4
    say(json.dumps(d4))
    with gzip.open(Path(out) / "check_terms.json.gz", "wt", encoding="utf8") as h:
        json.dump({"legs": {n: [[[list(k), int(i), int(x[k])] for k, i in a] for a in legs] for n, legs in lg.items()}, "rows": rows}, h, separators=(",", ":"))
    (Path(out) / "r2_term_counts.json").write_text(json.dumps(res, indent=1))


class Rows:
    """All tensor terms of both files, compact: name, entry, states of the legs, positions of the vevs, shortcut flag, total degree."""

    def __init__(self, out, f74):
        self.f = np.array(f74)
        cache = Path(out) / "r2_rows.npz"
        if not cache.exists():
            parts, legs = [], {}
            for file in ("tensor_terms.json.gz", "check_terms.json.gz"):
                with gzip.open(Path(out) / file, "rt", encoding="utf8") as h:
                    tt = json.load(h)
                legs |= tt["legs"]
                sh = {t: tuple(len(a) for a in tt["legs"][t]) for t in tt["legs"]}
                n = len(tt["rows"])
                name, ent, st = np.empty(n, "U6"), np.zeros((n, 4), np.int8), np.full((n, 4), -1, np.int16)
                pos, flag, deg = np.full((n, 8), -1, np.int8), np.zeros(n, bool), np.zeros(n, np.int8)
                for a, (nm, e, k, fl, row) in enumerate(tt["rows"]):
                    en = np.unravel_index(e, sh[nm])
                    name[a], flag[a], deg[a] = nm, fl, len(en) + k
                    for b, i in enumerate(en):
                        ent[a, b], st[a, b] = i, tt["legs"][nm][b][i][1]
                    pos[a, : len(row)] = row
                parts.append((name, ent, st, pos, flag, deg))
                del tt
                bt.guard()
            np.savez_compressed(cache, legs=json.dumps(legs), **{k: np.concatenate([p[i] for p in parts]) for i, k in enumerate(("name", "ent", "st", "pos", "flag", "deg"))})
            del parts
        d = np.load(cache)
        self.legs = json.loads(str(d["legs"]))
        self.name, self.st, self.pos, self.flag, self.deg = d["name"], d["st"], d["pos"], d["flag"], d["deg"].astype(int)
        nl = {t: len(v) for t, v in self.legs.items()}
        self.ent = [tuple(int(t) for t in r[: nl[n]]) for r, n in zip(d["ent"], self.name, strict=True)]

    def __len__(self):
        return len(self.ent)

    def leg(self, a):
        return [int(t) for t in self.st[a] if t >= 0]

    def vev(self, a):
        return [int(t) for t in self.pos[a] if t >= 0]

    def states(self, a):
        return [*self.leg(a), *self.f[self.vev(a)].tolist()]


def rules(cert_path, out):
    """My verdicts: inside an invariant of the hidden group on full multiplets, with and without the root that carries hypercharge."""
    c, cert, f74, x, _ = bt.setup(cert_path)
    f = np.array(f74)
    z = np.load(Path(out) / "w_terms.npz")
    rows = Rows(out, f74)
    legs = rows.legs
    lab, ops74 = be.blocks_of(cert), be.ops_of(cert)
    res, store = {"W": {}}, {}
    fulls = {"whole": Full2(c, range(len(c.q)), True), "neutral": Full2(c, range(len(c.q)), False)}
    res["hidden multiplets (size: number), whole group; without the hypercharged root"] = [dict(Counter(len(set(g)) for g in set(fu.grp.values()))) for fu in fulls.values()]
    for d in range(3, 11):
        monos = [tuple(int(a) for a in r) for r in z[f"p{d}"]]
        dim, sup, _, _ = be.invariants(set(monos), ops74, lab)
        v74 = np.array([m in sup for m in monos])
        vv = {k: np.array([fu.inside(f[list(m)].tolist()) for m in monos]) for k, fu in fulls.items()}
        store[f"W{d}_whole"], store[f"W{d}_neutral"], store[f"W{d}_cert"] = vv["whole"], vv["neutral"], v74
        res["W"][d] = {"pass G S H P N": len(monos), "inside, whole group": int(vv["whole"].sum()), "inside, without the hypercharged root": int(vv["neutral"].sum()), "inside, operators of the certificate on the 74": int(v74.sum()),
                       "whole differs from certificate operators on": int((vv["whole"] != v74).sum()), "neutral differs from certificate operators on": int((vv["neutral"] != v74).sum()), "dimension of the invariants (certificate operators)": int(dim)}
        say("W", d, json.dumps(res["W"][d]))
    names, flag, deg = rows.name, rows.flag, rows.deg
    vv = {k: np.array([fu.inside(rows.states(a)) for a in range(len(rows))]) for k, fu in fulls.items()}
    store["T_whole"], store["T_neutral"] = vv["whole"], vv["neutral"]
    hidden_leg = np.array([bool(np.abs(c.hw[rows.leg(a)][:, :5]).any()) for a in range(len(rows))])
    nine = np.isin(names, ["MQ", "Md", "Me", "ML", "MW3", "Moctet", "yu", "yd", "ye"])
    res["tensors"] = {"terms": len(rows), "nine first tensors": int(nine.sum()), "whole and neutral differ on": int((vv["whole"] != vv["neutral"]).sum()), "of them by tensor": dict(Counter(names[vv["whole"] != vv["neutral"]].tolist())),
                      "nine: flagged": int((flag & nine).sum()), "nine: inside (whole)": int((vv["whole"] & nine).sum()), "nine: flagged, inside, legs hidden singlets": int((flag & vv["whole"] & nine & ~hidden_leg).sum()),
                      "nine: flagged, inside, a leg with hidden charge": int((flag & vv["whole"] & nine & hidden_leg).sum()), "nine: not flagged, outside": int((~flag & ~vv["whole"] & nine).sum()), "nine: terms with a leg with hidden charge": int((hidden_leg & nine).sum()),
                      "by tensor: terms, flagged, inside (whole), flagged and inside, unflagged and outside": {t: [int((names == t).sum()), int((flag & (names == t)).sum()), int((vv["whole"] & (names == t)).sum()), int((flag & vv["whole"] & (names == t)).sum()), int((~flag & ~vv["whole"] & (names == t)).sum())] for t in legs},
                      "by tensor and total degree: inside (whole)": {t: {str(k): int((vv["whole"] & (names == t) & (deg == k)).sum()) for k in sorted(set(deg[names == t].tolist()))} for t in legs},
                      "largest block, blocks (whole)": [fulls["whole"].big, fulls["whole"].blocks],
                      "theirs, nine tensors (rule_i_audit_b565_nine_tensors.json)": json.loads((bt.DATA / "rule_i_audit_b565_nine_tensors.json").read_text())["totals"]}
    say(json.dumps(res["tensors"]))
    np.savez_compressed(Path(out) / "r2_verdicts.npz", **store)
    (Path(out) / "r2_rules_mine.json").write_text(json.dumps(res, indent=1))


def oracle(cert_path, out):
    """Afterwards: the first code (RULE_I = exact) on every one of my terms."""
    import a2cubed_51_check_rules as ru

    assert ru.RULE_I == "exact"
    c, cert, f74, x, _ = bt.setup(cert_path)
    f = np.array(f74)
    r = ru.Content(ru.DATA / bt.FIELDS)
    z, ver = np.load(Path(out) / "w_terms.npz"), np.load(Path(out) / "r2_verdicts.npz")
    rows = Rows(out, f74)
    legs = rows.legs
    res = {"W": {}}
    ex = {"whole": [], "neutral": []}
    for d in range(3, 11):
        monos = [tuple(int(a) for a in t) for t in z[f"p{d}"]]
        th = np.array([bool(r.allowed(f[list(m)].tolist())) for m in monos])
        res["W"][d] = {"theirs allowed": int(th.sum()), "differs from mine (whole group)": int((th != ver[f"W{d}_whole"]).sum()), "differs from mine (without the hypercharged root)": int((th != ver[f"W{d}_neutral"]).sum()),
                       "differs from the certificate operators": int((th != ver[f"W{d}_cert"]).sum())}
        for k in ex:
            ex[k] += [["W", d, f[list(monos[a])].tolist(), bool(ver[f"W{d}_{k}"][a]), bool(th[a])] for a in np.flatnonzero(th != ver[f"W{d}_{k}"])[:2]]
        say("W", d, json.dumps(res["W"][d]))
        bt.guard()
    th = np.zeros(len(rows), bool)
    for a in range(len(rows)):
        th[a] = bool(r.allowed(rows.states(a)))
        if a % 20000 == 0:
            bt.guard()
    names = rows.name
    res["tensors"] = {"terms": len(rows), "theirs allowed": int(th.sum())}
    for k in ex:
        dif = th != ver[f"T_{k}"]
        res["tensors"][f"differs from mine ({k})"] = int(dif.sum())
        res["tensors"][f"differences by tensor ({k}): mine inside and theirs not; theirs allowed and mine not"] = {t: [int((dif & (names == t) & ver[f"T_{k}"]).sum()), int((dif & (names == t) & th).sum())] for t in legs if (dif & (names == t)).any()}
        ex[k] += [[str(rows.name[a]), int(rows.deg[a]), rows.states(a), bool(ver[f"T_{k}"][a]), bool(th[a])] for a in sorted(np.flatnonzero(dif), key=lambda a: rows.deg[a])[:4]]
    res["tensors"]["theirs allowed by tensor"] = {t: int((th & (names == t)).sum()) for t in legs}
    res["smallest examples (tensor, total degree, states, mine, theirs)"] = ex
    res["their audit totals (all their tensors)"] = json.loads((bt.DATA / "rule_i_audit_b565_class18.json").read_text())["totals"]
    np.savez_compressed(Path(out) / "r2_oracle.npz", T=th)
    (Path(out) / "r2_oracle.json").write_text(json.dumps(res, indent=1))
    say(json.dumps(res["tensors"]))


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


# ---------------------------------------------------------------- the checks at my zeros
def count(out, draws=12):
    draws = int(draws)
    mp.mp.dps = 40
    cert_path = Path(out) / "r2_cert_X.json.gz"
    c, cert0, f74, x, _ = bt.setup(cert_path)
    del cert0
    f = np.array(f74)
    rows = Rows(out, f74)
    legs = rows.legs
    keep = np.load(Path(out) / "r2_verdicts.npz")["T_whole"]
    shape = {t: tuple(len(a) for a in legs[t]) for t in legs}
    par = {t: [np.array([p for _, _, p in lg]) for lg in legs[t]] for t in legs}
    names, deg = rows.name, rows.deg
    tab = s.exact_table()
    exact = np.array([tab.get(tuple(sorted(rows.states(a))), np.nan) if deg[a] <= 4 else np.nan for a in range(len(rows))])
    has = np.abs(np.nan_to_num(exact)) > 1e-9
    use = keep & ((deg >= 5) | has)
    nine = ["MQ", "Md", "Me", "ML", "MW3", "Moctet", "yu", "yd", "ye"]
    eight = ["A", "Ap", "B", "Bp", "F", "R", "MN", "yn"]
    info = {"terms": len(rows), "inside an invariant (whole group)": int(keep.sum()), "terms of total degree 3 and 4 inside an invariant": int((keep & (deg <= 4)).sum()), "of them with a stored non-zero exact number": int((keep & has).sum()),
            "used, by tensor": {t: int((use & (names == t)).sum()) for t in legs}, "dimension 4": json.loads((Path(out) / "r2_term_counts.json").read_text())["dimension 4"]}
    cub = defaultdict(list)
    for a in np.flatnonzero((names == "yu") & (deg == 3) & has):
        cub[rows.ent[a][2]].append([rows.ent[a][0], rows.ent[a][1], float(exact[a])])
    info["cubic Q u H with a stored number, by H index: [Q, u, value]"] = {str(k): v for k, v in cub.items()}
    info["keys of H, Q, u"] = [[k for k, _, _ in legs["yu"][a]] for a in (2, 0, 1)]
    say(json.dumps(info))
    top_h = next(iter(cub))
    gens, _ = s.hidden_ops(c)
    pos = {t: k for k, t in enumerate(f74)}
    e_at = {i: k for k, (_, i, _) in enumerate(legs["Me"][1])}
    eb_at = {i: k for k, (_, i, _) in enumerate(legs["Me"][0])}
    n_at = {i: k for k, (_, i, _) in enumerate(legs["MN"][0])}
    links = {"e": [], "eb": [], "N": []}
    for pair in gens.values():
        for lk in pair.values():
            for a, b, zz in lk:
                if b in pos:
                    for key, at in (("e", e_at), ("eb", eb_at), ("N", n_at)):
                        if a in at:
                            links[key].append((at[a], pos[b], zz))
    info["generator links from the 74 to e, to the conjugates, to the odd neutral fields"] = [len(links[k]) for k in ("e", "eb", "N")]
    f0 = ck.base_grid(2)
    sh = np.array([DELTA_K[2] * 10 / 3, DELTA_K[1] * 2, DELTA_K[0] * 2]) / 4 / pi
    idx9 = [a for a in np.flatnonzero(use) if names[a] in nine]
    idx8 = np.array([a for a in np.flatnonzero(use) if names[a] in eight])
    res = {"info": info, "zeros": {}}
    for zname in ("X", "Y", "Z"):
        cert = bt.load_cert(Path(out) / f"r2_cert_{zname}.json.gz")
        pname = next(iter(cert["points"]))
        v = be.load_points(cert)[pname]
        vd = np.array([complex(t) for t in v])
        least = max(1e-12, 10 * float(cert["points"][pname]["V at storing"]) ** 0.5)
        del cert
        import gc

        gc.collect()
        say(zname, "point loaded")
        vals = {}
        for a in idx9:
            t = mp.mpc(1)
            for i in rows.vev(a):
                t *= v[i]
            vals[a] = t
        val8 = np.r_[vd, 1.0][rows.pos[idx8].astype(int)].prod(1)
        g1, g2 = np.zeros(len(e_at), complex), np.zeros(len(eb_at), complex)
        for a, b, zz in links["e"]:
            g1[a] += zz * vd[b]
        for a, b, zz in links["eb"]:
            g2[a] += zz * vd[b]
        vec_mass = float(np.sqrt((np.linalg.norm(g1) ** 2 + np.linalg.norm(g2) ** 2) / 2))
        per = []
        for law in ("A", "B"):
            for dr in range(draws):
                rng = np.random.default_rng(7760 + dr)
                u1, phase = rng.uniform(0, 1, len(rows)), rng.uniform(0, 2 * np.pi, len(rows))
                co = (0.5 + u1 if law == "A" else 3.0 ** (2 * u1 - 1)) * np.exp(1j * phase)
                co = np.where(deg <= 4, np.nan_to_num(exact), co)
                ten = {t: np.full(shape[t], mp.mpc(0), dtype=object) for t in nine}
                for a in idx9:
                    ten[names[a]][rows.ent[a]] += mp.mpc(co[a].real, co[a].imag) * vals[a]
                o = s.numbers(ten, par, top_h, least)
                vec = o.pop("_vec")
                o.pop("Higgs block moduli", None)
                o.pop("checks", None)
                # e pairs: the pair eaten by the vector with the charges of e is taken out
                r0, c0 = s.blocks(par, "Me")[0]
                me = np.array([[complex(ten["Me"][i, j]) for j in c0] for i in r0])
                eaten = int(np.linalg.norm(g1[c0]) > 1e-9 and np.linalg.norm(g2[r0]) > 1e-9)
                if eaten:
                    p2 = np.linalg.svd(g1[c0][:, None])[0][:, 1:]
                    p1 = np.linalg.svd(g2[r0][:, None])[0][:, 1:]
                    me = p1.T @ me @ p2
                o["e"] = sorted(np.linalg.svd(me, compute_uv=False).tolist())
                o["eaten e pairs"], o["vector GeV"] = eaten, vec_mass * MS
                up, dn, lep = o["yu"], o["yd"], o["ye"]
                low = lambda *t, o=o, least=least: int(sum(zz < least for k in t for zz in o[k]))  # noqa: E731
                o["massless"] = {k: low(k) for k in ("Q", "d", "e", "L", "W3", "octet")}
                pairs = {t: np.array(o[t]) * MS for t in ("Q", "d", "e", "L", "W3", "octet")}
                fv = f0 - 2 * ck.shift("e", [log(max(vec_mass * MS, 1.0))]) if eaten else f0
                fr = {"no string thresholds": ck.best(ck.miss_grid(fv, pairs)), "with the thresholds of the content": ck.best(ck.miss_grid(fv - sh, pairs))}
                if dr < 4:
                    fr["no string thresholds, octet and W3 free"] = ck.chosen_two(fv, pairs)
                    fr["with the thresholds, octet and W3 free"] = ck.chosen_two(fv - sh, pairs)
                o["forces"] = fr
                # proton and neutrinos
                t2 = {t: np.zeros(shape[t], complex) for t in eight}
                for a, w8 in zip(idx8, co[idx8] * val8, strict=True):
                    t2[names[a]][rows.ent[a]] += w8
                ld, le_, ll = ck.mpm(vec["d"][1]), ck.mpm(vec["e"][1]), ck.mpm(vec["L"][1])
                hu = np.array([complex(t) for t in vec["hu"][1]])
                rr, cc = vec["even d"]
                ua, st, vbh = ck.svd_mp(ten["Md"][np.ix_(rr, cc)])
                order = np.argsort(st)
                ua, st, vbh = ua[:, order], st[order], vbh[order]
                rot = {}
                for nm in ("yu", "yd", "ye"):
                    a_, sv_, b_ = ck.svd_mp(vec[nm])
                    od = np.argsort(sv_)
                    rot[nm] = (a_[:, od].conj(), b_[od].conj().T)
                a_t = t2["A"] + t2["A"].transpose(1, 0, 2) * (1 - np.eye(3))[:, :, None]
                f_t = t2["F"] + t2["F"].transpose(1, 0, 2, 3) * (1 - np.eye(3))[:, :, None, None]
                zz = {"A": np.einsum("abd,ds->abs", a_t, ua.conj()), "Ap": np.einsum("ued,eb,ds->ubs", t2["Ap"], le_, ua.conj()), "B": np.einsum("qld,la,sd->qas", t2["B"], ll, vbh.conj()),
                      "Bp": np.einsum("ucd,ca,sd->uas", t2["Bp"], ld, vbh.conj()), "F": np.einsum("abcl,lm->abcm", f_t, ll), "R": np.einsum("uvde,da,eb->uvab", t2["R"], ld, le_), "S": np.maximum(st, 1e-15),
                      "qu": rot["yu"][0], "ur": rot["yu"][1], "dr": rot["yd"][1], "le": rot["ye"][0], "er": rot["ye"][1]}
                with np.errstate(all="ignore"):
                    p5, p6, each = ck.proton(zz)
                mn = t2["MN"] + t2["MN"].T
                yn = np.einsum("abc,ai,b->ic", t2["yn"], ll, hu)
                qn, sn, bnh = ck.svd_mp(mn) if dr == 0 else np.linalg.svd(mn)
                zero = sn < (1e-25 if dr == 0 else 1e-13)
                kn = yn @ bnh.conj().T
                ksv = np.linalg.svd(kn[:, zero], compute_uv=False) if zero.any() else np.zeros(1)
                see = kn[:, ~zero] @ np.diag(1 / sn[~zero]) @ (yn @ qn.conj())[:, ~zero].T
                nu = sorted((np.linalg.svd(see, compute_uv=False) * VH**2 / MS * 1e9).tolist())[-3:] if (~zero).any() else [0.0]
                o["proton"] = {"p5": p5, "p6": p6, "by triplet": each, "even triplets GeV": (st * MS).tolist(), "QQQL direct": float(np.abs(zz["F"]).max()), "uude direct": float(np.abs(zz["R"]).max())}
                o["neutrinos"] = {"N": int(len(sn)), "N without mass": int(zero.sum()), "lightest massive N GeV": float(sn[~zero].min(initial=1) * MS), "heaviest N GeV": float(sn.max() * MS), "Dirac eV": float(ksv[0] * VH * 1e9),
                                  "seesaw eV": nu, "largest |L H_u N| entry": float(np.abs(t2["yn"]).max()), "exact svd": dr == 0}
                need, nuv = 10 + p5 / 2, max(nu[-1], float(ksv[0] * VH * 1e9))
                rk = lambda y: y[0] > 1e-12  # noqa: E731
                o["need"] = need
                o["checks"] = {"2": o["mu GeV"] <= 1e10, "3": o["top weight"] >= 0.9, "4": low("Q", "d", "octet") == 0, "5": low("e") == 0, "6": low("L", "W3") == 0, "7": fr["no string thresholds"][0] <= 0.5,
                               "7 with thresholds": fr["with the thresholds of the content"][0] <= 0.5, "8": need <= 10, "9": p6 <= 0, "10": bool(rk(up) and up[1] <= 0.03 * up[2] and up[0] <= 1e-3 * up[2]),
                               "11": bool(rk(dn) and 1e-3 <= dn[2] / up[2] <= 0.1), "12": bool(rk(lep) and 0.1 <= lep[2] / max(dn[2], 1e-30) <= 10), "13": bool(0.03 <= nuv <= 0.5)}
                o["nu eV"], o["law"], o["draw"] = nuv, law, dr
                per.append(o)
                bt.guard()
            say(zname, "law", law, "done")
        res["zeros"][zname] = {"point": pname, "least mass counted": least, "summary": {law: summarise([p for p in per if p["law"] == law]) for law in ("A", "B")}, "draws": per}
        say(zname, json.dumps(res["zeros"][zname]["summary"]))
        (Path(out) / "r2_count.json").write_text(json.dumps(res, default=float))


def summarise(per):
    q3 = lambda zz: [float(f"{t:.3g}") for t in (np.nanmin(zz), np.nanmedian(zz), np.nanmax(zz))]  # noqa: E731
    lg = lambda zz: np.log10(np.maximum(np.array(zz, float), 1e-300))  # noqa: E731
    out = {"draws": len(per), "pass (of the draws)": {k: int(sum(p["checks"][k] for p in per)) for k in per[0]["checks"]}, "massless (max over the draws)": {k: max(p["massless"][k] for p in per) for k in per[0]["massless"]},
           "ranks (min)": {k: min(p["ranks (singular values above 1e-12 of the largest)"][k] for p in per) for k in ("yu", "yd", "ye")}, "eaten e pairs": per[0]["eaten e pairs"], "vector GeV": per[0]["vector GeV"],
           "min, median, max": {k: q3([p["ratios"][k] for p in per]) for k in per[0]["ratios"]} | {"mu GeV": q3([p["mu GeV"] for p in per]), "top weight": q3([p["top weight"] for p in per])}}
    for k in ("Q", "d", "e", "L", "W3", "octet"):
        out["min, median, max"][f"lightest {k} pair GeV"] = q3([min(p[k]) * MS for p in per])
        out["min, median, max"][f"heaviest {k} pair GeV"] = q3([max(p[k]) * MS for p in per])
    out["min, median, max"] |= {"forces, no string thresholds": q3([p["forces"]["no string thresholds"][0] for p in per]), "forces, with the thresholds": q3([p["forces"]["with the thresholds of the content"][0] for p in per]),
                                "forces: x and log10 m_S of the best fit with thresholds (median)": [float(np.median([p["forces"]["with the thresholds of the content"][1] for p in per])), float(np.median(lg([p["forces"]["with the thresholds of the content"][2] for p in per])))],
                                "forces, octet and W3 free, no thresholds (first draws)": q3([p["forces"]["no string thresholds, octet and W3 free"][0] for p in per if "no string thresholds, octet and W3 free" in p["forces"]]),
                                "forces, octet and W3 free, with thresholds (first draws)": q3([p["forces"]["with the thresholds, octet and W3 free"][0] for p in per if "with the thresholds, octet and W3 free" in p["forces"]]),
                                "log10 octet, W3 chosen with thresholds (first draw)": list(per[0]["forces"]["with the thresholds, octet and W3 free"][1:3]),
                                "dimension 5: log10 m_S needed": q3([p["need"] for p in per]), "dimension 6: log10 rate over limit": q3([p["proton"]["p6"] for p in per]), "lightest even triplet GeV": q3([min(p["proton"]["even triplets GeV"]) for p in per]),
                                "QQQL direct": q3([p["proton"]["QQQL direct"] for p in per]), "uude direct": q3([p["proton"]["uude direct"] for p in per]),
                                "neutrino eV (larger of seesaw and Dirac)": q3([p["nu eV"] for p in per]), "Dirac eV": q3([p["neutrinos"]["Dirac eV"] for p in per]), "seesaw eV": q3([p["neutrinos"]["seesaw eV"][-1] for p in per]),
                                "N without mass": q3([p["neutrinos"]["N without mass"] for p in per]), "lightest massive N GeV": q3([p["neutrinos"]["lightest massive N GeV"] for p in per]), "heaviest N GeV": q3([p["neutrinos"]["heaviest N GeV"] for p in per])}
    out["N without mass, exact draw"] = [p["neutrinos"]["N without mass"] for p in per if p["neutrinos"]["exact svd"]]
    return out


if __name__ == "__main__":
    {"ops": ops, "rules": rules, "oracle": oracle, "terms": terms, "solve": solve, "count": count}[sys.argv[1]](*sys.argv[2:])
