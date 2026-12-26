# ruff: noqa: E501
"""Cubic top couplings in the rigid Z6-II models of rank 22 (task t0-top).

A model is a plane of a Niemeier lattice and a central shift a/6 (notes/rigid-lattice-census.md); the spectra are the
stored census ones (pickles in $CENSUS_PKL, not committed; rebuilt by agents/opus-5.5-high/rigid/census).

free OUT      no hypercharge used: for every Weyl class of regular three-family embedding of the 1592 models, the number of
              multiplet triples (3,2)(3b,1)(1,2) with zero charge, and with the twist and H-momentum rules.
              Zero = no top (nor bottom) at cubic order for ANY hypercharge.
hyper K SECONDS OUT [T0|T1] [STRIDE]   with hypercharge.  Y is a point of the dominant chamber of H (the commutant of SU(3) x SU(2)); face K
              = Y breaks at most K simple roots of H.  Two exact searches per class and face (rigid_wl_three.hypercharges):
              all three-family Y for K = 0, and for K >= 1 only those that make one of the allowed triples a top coupling
              (Y(Q) = 1/6, Y(u^c) = -2/3 imposed first).  SECONDS = cap per class; what is cut is recorded.
block FILES OUT  the remaining exact rules (right-moving momentum of the three planes) on the top couplings found by hyper
higher H0 OUT  for the K = 0 hypercharges whose D = 0 leaves colour and weak SU(2) alone: number of Q u^c H N^n, n = 1, 2,
              with total charge zero, and what CensusModel.rules says of them (N = neutral singlets)
exact BLOCK OUT  the models of a block file again, in exact fractions with CensusModel and without the float path above
Run: CENSUS_PKL=DIR PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE free OUT.json
"""

import ast
import itertools
import json
import os
import pickle
import sys
import time
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

import strings4d.rigid_lattice_census as rc
import strings4d.rigid_wl_three as tw
from strings4d.rigid_wilson_lines import invariant_data

PKL = Path(os.environ.get("CENSUS_PKL", "/tmp/census_pkl"))


def models(anomalous=None):
    """(lattice, plane index from 1, shift, record) of the models with a regular three-family embedding."""
    names = {f.stem[7:]: f for f in PKL.glob("census_*.pkl")}
    for tag, f in sorted(names.items()):
        g = PKL / f"models_{tag}.pkl"
        if not g.exists():
            continue
        cen = pickle.loads(f.read_bytes())
        for (i, a), rec in sorted(pickle.loads(g.read_bytes()).items()):
            if 3 in rec["reg"] and (anomalous is None or bool(rec["anomalous"]) == anomalous):
                yield tag, i + 1, a, rec, cen["planes"][i], cen


def name_of(tag):
    return next(n for n in rc.GLUE if n.replace("^", "") == tag)


class Model:
    """Float arrays of one model: fields q (22 components), sector t, H-momentum r, multiplicity n."""

    cache: dict = {}

    def __init__(self, tag, pi, rec, plane):
        if (tag, pi) not in Model.cache:
            Model.cache.clear()
            nm = name_of(tag)
            u, w = np.array(plane["u"]), np.array(plane["w"])
            m = rc.background(nm, u, w)
            _, g1 = invariant_data(m)
            _, rq = rc.i_root_charges(nm, m, u, w)
            gi = np.linalg.inv(np.array(g1.tolist(), float))
            Model.cache[tag, pi] = gi, rq.astype(float), rc.factors_of(rq.astype(float), gi)
        self.gi, self.roots, self.factors = Model.cache[tag, pi]
        fs = list(rec["fields"].items())
        self.q = np.array([[float(x) for x in k[0]] for k, _ in fs])
        self.t = np.array([k[1] for k, _ in fs])
        self.r = np.array([[float(x) for x in k[2]] for k, _ in fs])
        self.n = np.array([n for _, n in fs])
        self.keys = [k for k, _ in fs]
        three = rec["three"]
        three = ast.literal_eval(three) if isinstance(three, str) else three
        self.emb = {}
        for e in three:
            if e[0] == "regular":
                v = np.array([[float(x) for x in e[2]], [float(x) for x in e[3]], [float(x) for x in e[4][0]]])
                self.emb.setdefault((self.factor(v[0]), self.factor(v[2])), v)
                self.all = [*getattr(self, "all", []), v]

    def factor(self, root):
        return next(i for i, f in enumerate(self.factors) if (np.abs(f - root).max(1) < 1e-9).any() or (np.abs(f + root).max(1) < 1e-9).any())

    def rank(self):
        return int(np.linalg.matrix_rank(self.roots))

    def labels(self, v):
        return np.round(self.q @ self.gi @ v.T).astype(int)

    def triples(self, v):
        """[(i, j, k)] charge-neutral field triples: Q (highest colour, weak +), q^c, doublet; and which pass the rules."""
        lab = self.labels(v)
        net = int((self.n * ((lab == (1, 0, 1)).all(1).astype(int) - (lab == (-1, 0, 1)).all(1).astype(int))).sum())
        s = 1 if net > 0 else -1
        qi = np.flatnonzero((lab == (s, 0, 1)).all(1))
        ui = np.flatnonzero((lab == (-s, 0, 0)).all(1))
        where = defaultdict(list)
        for k in np.flatnonzero((lab == (0, 0, -1)).all(1)):
            where[tuple(np.round(self.q[k] * 6).astype(int))].append(k)
        out = []
        for i in qi:
            for j, key in zip(ui, np.round(-(self.q[i] + self.q[ui]) * 6).astype(int).tolist(), strict=True):
                for k in where.get(tuple(key), ()):
                    ok = (self.t[i] + self.t[j] + self.t[k]) % 6 == 0
                    ok = ok and np.abs(self.r[i] + self.r[j] + self.r[k] - 1).max() < 1e-9
                    out.append((i, int(j), k, bool(ok)))
        return net, out


def free(out):
    res, tab = [], Counter()
    for tag, pi, a, rec, plane, _ in models():
        m = Model(tag, pi, rec, plane)
        assert np.abs(m.q * 6 - np.round(m.q * 6)).max() < 1e-6 or tag, tag
        cls = {}
        for c, v in m.emb.items():
            net, tr = m.triples(v)
            good = [x for x in tr if x[3]]
            cls[f"{c[0]},{c[1]}"] = [net, len(tr), len(good), dict(Counter("".join(sorted(str(m.t[z]) for z in x[:3])) for x in good))]
        row = {"lattice": tag, "plane": pi, "roots": rec["label"], "a": [int(x) for x in a], "T=0": not rec["anomalous"],
               "semisimple": m.rank() == 22, "classes (net Q, by charge, by rules, sectors)": cls}
        res.append(row)
        best = max(x[2] for x in cls.values())
        tab[row["T=0"], row["semisimple"], best > 0] += 1
        if row["T=0"]:
            print(tag, pi, rec["label"], "ss" if row["semisimple"] else "", {k: x[1:] for k, x in cls.items()}, flush=True)
    print(tab)
    Path(out).write_text(json.dumps({"table (T=0, semisimple, cubic allowed)": {str(k): v for k, v in tab.items()}, "models": res}))


def flat(cm, e, y):
    """What D = 0 leaves with every neutral field that can be on: sizes of the root systems around colour and weak SU(2)
    (6 and 2 = Standard Model), number of U(1)s, sizes of all factors; None if D = 0 is impossible."""
    can = sorted(set(tw.candidates(cm.M, e, y)))
    ok, alive, _ = tw.d_flat_support(cm.M, can, cm.L if cm.anom else None)
    return [len(can), len(alive), *tw.stabiliser(cm.M, e, alive)] if ok else None


def pairs(cm, e, y):
    """Multiplets of each kind (one member of a pair and the other counted apart)."""
    import strings4d.rigid_census_vacua as rv

    return {f"{r} {h}": n for (r, h), n in sorted(rv.multiplets(cm.M, e, y).items(), key=str)}


def hyper(kmax, seconds, out, which="T0", stride=1):
    """Three-family hypercharges and their top couplings, exact."""
    sys.path.insert(0, str(Path(__file__).parent.parent / "rigid/census/vacua"))
    from cv import Census

    kmax, seconds, res = int(kmax), float(seconds), json.loads(Path(out).read_text()) if Path(out).exists() else []  # resumes
    done = {(r["lattice"], r["plane"], tuple(r["a"])) for r in res}
    for tag, pi, a, rec, plane, _ in list(models(which != "T0"))[:: int(stride)]:
        if (tag, pi, tuple(int(x) for x in a)) in done:
            continue
        fm = Model(tag, pi, rec, plane)
        free_ok = {c: fm.triples(v)[1] for c, v in fm.emb.items()}
        cm = Census(name_of(tag), pi, a, rec)
        row = {"lattice": tag, "plane": pi, "roots": rec["label"], "a": [int(x) for x in a], "classes": []}
        for e in cm.embs:
            t0 = time.time()
            v = np.array([[float(x) for x in z] for z in e])
            c = (fm.factor(v[0]), fm.factor(v[2]))
            tr = fm.triples(v)[1]
            net = fm.triples(v)[0]
            tgt = tw.target(3, 1 if net > 0 else -1)
            fr = tw.Frame(cm.M, e)
            rows, cut = [], []
            kap = {}
            for q, k in zip(cm.M.fields, fr.kappa, strict=True):
                kap[tuple(np.round([float(x) * 6 for x in q]).astype(int).tolist())] = k
            for k in range(kmax + 1):
                for face in itertools.combinations(range(fr.ns), k):
                    if time.time() - t0 > seconds:
                        cut.append(list(face))
                        continue
                    coords, its, ineq = fr.items(face)
                    jobs = [None] if k == 0 else []
                    if any(x[3] for x in tr):
                        jobs += sorted({tuple(tuple(kap[tuple(np.round(fm.q[z] * 6).astype(int).tolist())][w] for w in coords) for z in x[:2]) for x in tr if x[3]})
                    for job in jobs:
                        forms = list(ineq)
                        try:
                            sols, _ = search(its, tgt, len(coords), forms, job, 5000 if k == 0 else 800)
                        except RuntimeError:
                            cut.append(list(face))
                            continue
                        for sp in tw.maximal(sols):
                            y = fr.y(coords, sp.point())
                            yy = np.array([float(x) for x in y])
                            h = fm.q @ fm.gi @ yy
                            s = 1
                            sd = flat(cm, e, y)
                            top = [x for x in tr if abs(h[x[0]] - s / 6) < 1e-9 and abs(h[x[1]] + 2 * s / 3) < 1e-9]
                            rows.append({"face": list(face), "dim": sp.dim, "imposed": job is not None, "kY": str(2 * cm.M.ip(y, y)), "D = 0 leaves": sd, "multiplets": pairs(cm, e, y) if not k and job is None else None, "Y": [str(x) for x in y],
                                         "top by charge": len(top), "top by rules": sum(x[3] for x in top),
                                         "sectors": dict(Counter("".join(str(fm.t[z]) for z in x[:3]) for x in top if x[3]))})
            row["classes"].append({"class": list(c), "net Q": net, "triples": len(tr), "H simple roots": fr.ns, "Y": rows, "cut faces": len(cut), "s": round(time.time() - t0, 1)})
        assert free_ok is not None
        res.append(row)
        print(tag, pi, rec["label"], [(x["class"], x["triples"], len(x["Y"]), [(y["face"], y["dim"], y["kY"], y["top by rules"], y["D = 0 leaves"]) for y in x["Y"] if y["top by rules"]], x["cut faces"], x["s"]) for x in row["classes"]], flush=True)
        Path(out).write_text(json.dumps(res))


def block(files, out):
    """Second set of exact rules (sphere test of the three right planes, rigid_census_vacua.CensusModel.rules with the
    lattice vertices) on every top coupling that hyper found: OUT = {model: [Y, top by charge, twist + H, all rules]}."""
    import strings4d.rigid_census_vacua as rv

    res = []
    for f in files.split(","):
        for row in json.loads(Path(f).read_text()):
            hits = [(c, y) for c in row["classes"] for y in c["Y"] if y["top by rules"]]
            if not hits:
                continue
            tag, pi, a = row["lattice"], row["plane"], tuple(row["a"])
            plane = pickle.loads((PKL / f"census_{tag}.pkl").read_bytes())["planes"][pi - 1]
            rec = pickle.loads((PKL / f"models_{tag}.pkl").read_bytes())[pi - 1, a]
            fm = Model(tag, pi, rec, plane)
            cm = rv.CensusModel(name_of(tag), plane["u"], plane["w"], a)
            exact = {tuple(np.round([float(x) * 6 for x in q]).astype(int).tolist()): q for q in cm.fset}
            for c, y in hits:
                h = fm.q @ fm.gi @ np.array([float(Fr(x)) for x in y["Y"]])
                v = fm.emb[tuple(c["class"])]
                tr = [x[:3] for x in fm.triples(v)[1] if abs(h[x[0]] - 1 / 6) < 1e-9 and abs(h[x[1]] + 2 / 3) < 1e-9 and x[3]]
                ver = Counter(cm.rules([exact[tuple(np.round(fm.q[z] * 6).astype(int).tolist())] for z in x]) for x in tr)
                res.append({"lattice": tag, "plane": pi, "roots": row["roots"], "a": row["a"], "class": c["class"], "kY": y["kY"], "dim": y["dim"], "Y": y["Y"], "verdicts": dict(ver)})
                print(tag, pi, row["roots"], c["class"], y["kY"], dict(ver), flush=True)
    Path(out).write_text(json.dumps(res))


def exact(blockfile, out):
    """T, the whole net content and the top couplings, exact (CensusModel); colour and weak roots read from the stored embedding."""
    import strings4d.rigid_census_vacua as rv

    res = []
    for b in json.loads(Path(blockfile).read_text()):
        tag, pi, a = b["lattice"], b["plane"], tuple(b["a"])
        plane = pickle.loads((PKL / f"census_{tag}.pkl").read_bytes())["planes"][pi - 1]
        rec = pickle.loads((PKL / f"models_{tag}.pkl").read_bytes())[pi - 1, a]
        cm = rv.CensusModel(name_of(tag), plane["u"], plane["w"], a)
        mo, fs, y = cm.M, cm.M.fields, tuple(Fr(x) for x in b["Y"])
        fm = Model(tag, pi, rec, plane)
        for v in fm.all:
            if (fm.factor(v[0]), fm.factor(v[2])) != tuple(b["class"]):
                continue
            e = [tuple(Fr(str(round(x * 6))) / 6 for x in z) for z in v]
            if any(mo.ip(z, y) for z in e):
                continue
            lab = [tuple(mo.ip(q, z) for z in (*e, y)) for q in fs]
            if abs(sum((x == (1, 0, 1, Fr(1, 6))) + (x == (0, 1, 1, Fr(1, 6))) - (x == (1, 0, 1, Fr(-1, 6))) - (x == (0, 1, 1, Fr(-1, 6))) for x in lab)) == 3:
                break
        else:
            raise ValueError("embedding not found")
        roots = [tuple(Fr(x) for x in r) for r in mo.roots]
        rl = Counter(tuple(mo.ip(r, z) for z in (*e, y)) for r in roots)
        net = Counter()
        for x in lab:
            if x[0] >= 0 and x[1] >= 0 and x[2] >= 0:  # highest weights
                net[tuple(map(str, x))] += 1
                net[tuple(map(str, (x[1], x[0], x[2], -x[3])))] -= 1
        key = {q: i for i, q in enumerate(fs)}
        c = int(net["0", "1", "1", "1/6"] > 0)  # 1: the quark doublets are 3b of this embedding
        sel = {n: [i for i, x in enumerate(lab) if x == z] for n, z in
               {"Q": (1 - c, c, 1, Fr(1, 6)), "u": (c - 1, -c, 0, Fr(-2, 3)), "H": (0, 0, -1, Fr(1, 2))}.items()}
        top = Counter()
        for i in sel["Q"]:
            for j in sel["u"]:
                k = key.get(tuple(-x - z for x, z in zip(fs[i], fs[j], strict=True)))
                if k in sel["H"]:
                    top[cm.rules([fs[i], fs[j], fs[k]])] += 1
        # every cubic coupling among multiplets with neutral or Standard Model labels, by kind (weights, all rules)
        kind = Counter()
        name = {}
        for i, x in enumerate(lab):
            name[i] = f"{'1' if x[:2] == (0, 0) else 't'}{'2' if x[2] else '1'}({x[3]})" if x[:2] == (0, 0) else f"{'3' if x[:2] in ((1, 0), (-1, 1), (0, -1)) else '3b'}{'2' if x[2] else '1'}({x[3]})"
        for i, j in itertools.combinations(range(len(fs)), 2):
            k = key.get(tuple(-x - z for x, z in zip(fs[i], fs[j], strict=True)))
            if k is not None and k > j and cm.rules([fs[i], fs[j], fs[k]]) == "pass":
                kind[" ".join(sorted((name[i], name[j], name[k])))] += 1
        r = {"lattice": tag, "plane": pi, "roots": b["roots"], "class": b["class"], "cubic terms by kind": dict(sorted(kind.items())), "multiplets": pairs(cm, e, y), "sectors of Q, u": [dict(Counter(cm.twist[fs[i]] for i in sel[n])) for n in ("Q", "u")], "fields": len(fs), "T = 0": all(sum(Fr(f[i]) for f in fs) == 0 for i in range(22)),
             "kY": str(2 * mo.ip(y, y)), "net": {" ".join(k): n for k, n in sorted(net.items()) if n > 0}, "X, Y bosons (roots with Y = 5/6)": sum(n for k, n in rl.items() if abs(k[3]) == Fr(5, 6)),
             "top": dict(top)}
        res.append(r)
        print(r, flush=True)
    Path(out).write_text(json.dumps(res))


def higher(h0, out):
    """Lowest order at which gauge charge and the twist rule allow a top coupling with neutral fields: necessary conditions only."""
    import strings4d.rigid_census_vacua as rv

    res, seen = [], set()
    for tag, pi, a, rec, plane, _ in models(False):
        for row in json.loads(Path(h0).read_text()):
            if (row["lattice"], row["plane"], tuple(row["a"])) != (tag, pi, tuple(int(x) for x in a)):
                continue
            fm = cm = None
            for c in row["classes"]:
                for y in c["Y"]:
                    d = y["D = 0 leaves"]
                    if y["imposed"] or y["dim"] or not d or d[2:4] != [6, 2]:
                        continue
                    tagk = (tag, pi, tuple(a), y["kY"], str(sorted(y["multiplets"].values())))
                    if tagk in seen:
                        continue
                    seen.add(tagk)
                    fm = fm or Model(tag, pi, rec, plane)
                    h = np.round(fm.q @ fm.gi @ np.array([float(Fr(x)) for x in y["Y"]]) * 6).astype(int)
                    # the stored Y belongs to one of the equivalent embeddings: the one with three net Q of Y = 1/6
                    sg = 1 if c["net Q"] > 0 else -1
                    for v in fm.all:
                        lab = fm.labels(v)
                        n3 = [int(((lab == (z * sg, 0, 1)).all(1) & (h == z)).sum()) for z in (1, -1)]
                        if (fm.factor(v[0]), fm.factor(v[2])) == tuple(c["class"]) and n3[0] - n3[1] == 3 and ((lab == 0).all(1) & (h == 0)).sum() == d[0]:
                            break
                    else:
                        raise ValueError("embedding not found")
                    s = 1 if c["net Q"] > 0 else -1
                    sel = {"Q": (lab == (s, 0, 1)).all(1) & (h == 1), "u": (lab == (-s, 0, 0)).all(1) & (h == -4), "H": (lab == (0, 0, -1)).all(1) & (h == 3)}
                    sel = {k: np.flatnonzero(v) for k, v in sel.items()}
                    ne = np.flatnonzero((lab == 0).all(1) & (h == 0))
                    qi = np.round(fm.q * 6).astype(np.int64)
                    one, two = defaultdict(list), defaultdict(list)
                    if cm is None:
                        cm = rv.CensusModel(name_of(tag), plane["u"], plane["w"], tuple(int(x) for x in a))
                        ex = {tuple(np.round([float(x) * 6 for x in q]).astype(int).tolist()): q for q in cm.fset}
                    for i in ne:
                        one[qi[i].tobytes()].append((i,))
                    for i, j in itertools.combinations_with_replacement(ne, 2):
                        two[(qi[i] + qi[j]).tobytes()].append((i, j))
                    cnt = Counter()
                    for i, j, k in itertools.product(sel["Q"], sel["u"], sel["H"]):
                        m, t = (-(qi[i] + qi[j] + qi[k])), int(fm.t[i] + fm.t[j] + fm.t[k])
                        for n, tab in ((1, one), (2, two)):
                            for z in tab.get(m.tobytes(), ()):
                                cnt[f"{n} by charge"] += 1
                                if (t + sum(int(fm.t[w]) for w in z)) % 6 == 0:
                                    cnt[f"{n} {cm.rules([ex[tuple(qi[w].tolist())] for w in (i, j, k, *z)])}"] += 1
                    r = {"lattice": tag, "plane": pi, "roots": row["roots"], "class": c["class"], "kY": y["kY"], "D = 0 leaves": d, "Q u H": [len(x) for x in sel.values()], "neutrals": len(ne), "Q u H N^n": dict(cnt)}
                    res.append(r)
                    print(r, flush=True)
    Path(out).write_text(json.dumps(res))


def search(its, tgt, d, ineq, job, limit):
    """rigid_wl_three.hypercharges, optionally with Y(Q) and Y(u^c) of one triple imposed (as two extra equalities)."""
    if job is None:
        return tw.hypercharges(its, tgt, d, limit=limit, ineq=ineq)
    # eliminate: p = p0 + sum t f on the affine subspace, then the items become affine; handled by a wrapped Space
    q, u = job
    orig = tw.Space.__init__

    def init(self, its_, d_, ineq_=()):
        orig(self, its_, d_, ineq_)
        self.dead = False
        for x, val in ((q, Fr(1, 6)), (u, Fr(-2, 3))):
            # express x in the current coordinates through the d coordinate forms
            cc = sum((a * self.c[self.n + i] for i, a in enumerate(x)), Fr(0))
            ww = [sum((a * self.w[self.n + i][j] for i, a in enumerate(x)), Fr(0)) for j in range(self.dim)]
            if not self.impose(cc, ww, val):
                raise Dead
    tw.Space.__init__ = init
    try:
        return tw.hypercharges(its, tgt, d, limit=limit, ineq=ineq)
    except Dead:
        return [], 0
    finally:
        tw.Space.__init__ = orig


class Dead(Exception):
    pass


if __name__ == "__main__":
    {"free": free, "hyper": hyper, "block": block, "exact": exact, "higher": higher}[sys.argv[1]](*sys.argv[2:])
