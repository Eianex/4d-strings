"""R200-: F-flat vacua to higher degree at the k_Y = 5/3 points (astra's line #130, line 10).

Usage:
  python scripts/astra_line10_vacua.py prep Y0 Y2 Y3 WEAK PREP.pkl [DMONO [DMASS]]
  python scripts/astra_line10_vacua.py search PREP.pkl OUT.json D0 SEED ITERS TMAX [key=value ...]
      keys: mode=frac|mssm   lazy=DEG (re-check sources up to DEG on the best set and cut them)
            require=i,j     exclude=i,j   (candidate indices)   light=FIELD (fs index of an H_u
            kept exactly light: every support of its mass entries becomes forbidden)
            start=OUT.json  (start from a stored vacuum)
            pool=A.json,B.json  (only the union of their vevs may take vevs; with D0 above the
            prep degree the F-sources up to D0 are enumerated exactly on that pool)
  e.g. python scripts/astra_line10_vacua.py prep 0000 002001 010011 s local/p2.pkl
       python scripts/astra_line10_vacua.py search local/p2.pkl local/v.json 7 3 6000 900 lazy=8

prep: the spectrum and hypercharge of the point (scripts/astra_line9_vacua.setup), the kept group
(SO(8) x weak SU(2) x SU(3): the minimal breaking of R119), the vev candidates C (Y = 0 singlets of
the kept group), every rule-passing invariant monomial among them up to DMONO (default 7), the
minimal supports of every mass entry up to DMASS (default 8), of every top-type coupling
Q u^c H_u prod phi up to degree 9, and the conflict pairs. About 15 min per point.

search: simulated annealing over allowed vev sets (strings4d.vacuum_search), then (lazy=DEG) the
exact sources up to DEG of the best set (exotic_masses.f_sources) are added as forbidden sets and
the search is repeated from a repaired best set until none is left or the time is used up.
mode=frac scores (fractional pairs with mass, all pairs with mass); mode=mssm scores
(fractional pairs, Q-Qbar pair, -|rank(L-H_u) - 4|, top-coupling penalty, d-type pairs, all
pairs): the light H_u (a column of the L-H_u matrix with no entry) must couple to the top at
degree 4 (one vev). Writes OUT.json; the stored vacua are re-checked exactly in
tests/test_astra_line10.py.
Author: opus-5.5-high (2026-12-16).
"""

import importlib.util
import json
import pickle
import random
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "tests")]

import strings4d.exotic_masses as E  # noqa: E402
import strings4d.vacuum_search as V  # noqa: E402


def line9():
    spec = importlib.util.spec_from_file_location("astra_line9_vacua",
                                                  ROOT / "scripts" / "astra_line9_vacua.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def prep(pt, weak, out, dmono=7, dmass=8):
    v = line9()
    t0 = time.time()
    m, sec, facs, colour, wk, other, hidden, y, an = v.setup(pt, weak)
    fa = E.fields_of(sec, m, facs, y)
    idx = v.index_test(fa, facs, colour, wk, other, hidden)
    minimal = [b for b in idx if idx[b] and not any(idx[c] and set(c) < set(b) for c in idx)]
    b = min(minimal, key=len)
    kept = [i for i in range(len(facs)) if i not in b]
    kf, brk = [facs[i] for i in kept], [facs[i] for i in b]
    c, w = kept.index(colour), kept.index(wk)
    fs = E.fields_of(sec, m, kf, y)
    C = [f for f in fs if f.nonabelian_singlet() and f.y == 0]
    fd = V.Finder(C)
    mono = V.invariant_monomials(fd, dmono)
    print("monomials", len(mono), round(time.time() - t0), flush=True)
    classes = E.mass_classes(fs, kf, c, w)
    edges = V.edge_supports(fs, classes, fd, dmass)
    print("edges", len(edges), round(time.time() - t0), flush=True)
    ids = {id(f): i for i, f in enumerate(fs)}
    top = {}
    for h in v.of_kind(fs, kf, c, w, "Hu"):
        for q in v.of_kind(fs, kf, c, w, "Q"):
            for u in v.of_kind(fs, kf, c, w, "u"):
                got = fd.find([q, u, h], 0, 6)
                top[ids[id(h)], ids[id(q)], ids[id(u)]] = {
                    k + 3: V.minimal(V.bitmask(r) for r in ms.tolist()) for k, ms in got.items()}
    rec = dict(point=pt, weak=weak, facs=facs, kept=kept, broken=list(b), c=c, w=w, an=an, y=y,
               fs=fs, C=[ids[id(f)] for f in C], mono=mono, dmono=dmono, dmass=dmass,
               classes=[(k, xs, xbs) for k, xs, xbs in classes],
               frac=[E.fractional(fs[xs[0]], kf, c, w) for _, xs, _ in classes],
               edges=edges, top=top, conflicts=V.conflict_pairs(C, brk))
    with open(out, "wb") as fh:
        pickle.dump(rec, fh)
    print("done", round(time.time() - t0), flush=True)


def class_index(rec, colour_labels, weak_label, y):
    kf, c, w = [rec["facs"][i] for i in rec["kept"]], rec["c"], rec["w"]
    for k, (_, xs, _) in enumerate(rec["classes"]):
        f = rec["fs"][xs[0]]
        if (kf[c].labels(f.hw), kf[w].labels(f.hw)[0], f.y) == (colour_labels, weak_label, y):
            return k
    raise KeyError((colour_labels, weak_label, y))


def mssm_score(rec):
    """Score for mode=mssm (see the module docstring)."""
    F = E.F
    kl = class_index(rec, (0, 0), 1, F(-1, 2))
    kq = class_index(rec, (0, 1), 1, F(1, 6))
    kd = class_index(rec, (0, 1), 0, F(-1, 3))
    top = rec["top"]

    def top_degree(pb, S):
        pr = pb._pr
        _, ls, hs = pb.classes[kl]
        _, qs, qbs = pb.classes[kq]
        lh = [j for j in hs if not any(pr[pb.pid[i, j]] for i in ls)]
        # one Qbar: the heavy doublet is the combination of the Q's that couple to it, so a
        # coupling of any Q reaches the light ones unless that Q is the only one coupling
        heavy = [i for i in qs if any(pr[pb.pid[i, j]] for j in qbs)]
        lq = [i for i in qs if not (len(qbs) == 1 and heavy == [i])]
        best = None
        for (h, q, _), byd in top.items():
            if h in lh and q in lq:
                for dg in sorted(byd):
                    if best is not None and dg >= best:
                        break
                    if any(V._covered(V._arr(m).reshape(1, -1), S)[0] for m in byd[dg]):
                        best = dg
                        break
        return best

    def score(pb, S, rk):
        fr = sum(r for r, _, f in rk if f)
        tot = sum(r for r, _, _ in rk)
        td = top_degree(pb, S)
        return (fr, rk[kq][0], -abs(rk[kl][0] - 4), -(10 if td is None else max(td - 4, 0)),
                rk[kd][0], tot)
    return score, top_degree


def pool_monomials(rec, pool, dmax):
    """Every rule-passing invariant monomial up to dmax that can make an F-term non-zero when
    only fields of `pool` (candidate indices) take vevs: pure monomials among the pool and
    psi * (pool monomial) for psi outside it (exact, Finder with halves of size 4)."""
    C = [rec["fs"][i] for i in rec["C"]]
    P = sorted(pool)
    fd = V.Finder([C[i] for i in P], half=(dmax + 1) // 2)
    mono = [tuple(sorted(P[x] for x in m)) for m in V.invariant_monomials(fd, dmax)]
    for psi in range(len(C)):
        if psi in pool:
            continue
        for ms in fd.find([C[psi]], 2, dmax - 1).values():
            mono += [tuple(sorted([psi] + [P[x] for x in r])) for r in ms.tolist()]
    return mono


def problem(rec, d0, light=None, pool=None):
    C = [rec["fs"][i] for i in rec["C"]]
    mono = rec["mono"]
    if pool is not None and d0 > rec["dmono"]:
        mono = pool_monomials(rec, pool, d0)
        print("pool monomials", len(mono), flush=True)
    forb = V.forbidden_family(mono, d0, len(C), rec["conflicts"])
    pb = V.VacuumProblem(C, rec["an"], forb, rec["classes"], rec["frac"], rec["edges"])
    if light is not None:
        kl = class_index(rec, (0, 0), 1, E.F(-1, 2))
        _, ls, _ = rec["classes"][kl]
        pb.add_forbidden([{b for b in range(len(C)) if m >> b & 1}
                          for i in ls for ms in rec["edges"][i, light].values() for m in ms])
    return pb


def field_id(f):
    return [f.t, [str(x) for x in f.rb], list(f.hw)]


def cuts(rec, S, deg):
    """Forbidden sets from the exact sources up to deg of the vev set S (candidate indices)."""
    C = [rec["fs"][i] for i in rec["C"]]
    pos = {id(f): k for k, f in enumerate(C)}
    out = []
    for _, psi, ms in E.f_sources(rec["fs"], [C[i] for i in S], deg):
        sup = {S[i] for i in ms}
        if psi is not None and id(rec["fs"][psi]) not in pos:
            raise AssertionError("source with a field outside the candidates")
        out.append(sup)
    return out


def search(argv):
    prepf, out, d0, seed, iters, tmax = argv[:6]
    opts = dict(a.split("=", 1) for a in argv[6:])
    with open(prepf, "rb") as fh:
        rec = pickle.load(fh)
    d0, iters, tmax = int(d0), int(iters), float(tmax)
    light = int(opts["light"]) if "light" in opts else None
    pool = None
    if "pool" in opts:
        pool = set()
        for f in opts["pool"].split(","):
            pool |= set(json.loads(Path(f).read_text())["indices"])
    pb = problem(rec, d0, light, pool)
    pb.required = [int(x) for x in opts.get("require", "").split(",") if x]
    pb.excluded = {int(x) for x in opts.get("exclude", "").split(",") if x}
    if pool is not None:
        pb.excluded |= set(range(pb.n)) - pool
    if opts.get("mode") == "mssm":
        pb.score_fn, _ = mssm_score(rec)
    rng = random.Random(int(seed))
    C = [rec["fs"][i] for i in rec["C"]]
    ids = [field_id(f) for f in C]
    start = None
    if "start" in opts:
        start = [ids.index(x) for x in json.loads(Path(opts["start"]).read_text())["vevs"]]
    lazy = int(opts.get("lazy", 0))
    t0 = time.time()
    rounds = 0
    left = [None]

    def save(best):
        sc, S = best
        Sf = [C[i] for i in S]
        rep = {"point": [list(x) for x in rec["point"]], "weak": rec["weak"], "d0": d0,
               "lazy": lazy, "mode": opts.get("mode", "frac"), "seed": int(seed),
               "score": list(sc), "vevs": [ids[i] for i in S], "indices": S,
               "weights": E.d_flat_weights(Sf, rec["an"]), "cut_rounds": rounds,
               "lazy_sources_left": left[0]}
        Path(out).write_text(json.dumps(rep, indent=1))

    while True:
        best = local_search_round(pb, rng, iters, tmax - (time.time() - t0), start, save)
        if not lazy:
            break
        new = cuts(rec, best[1], lazy)
        left[0] = len(new)
        print("round", rounds, best[0], "sources up to", lazy, ":", len(new), flush=True)
        save(best)
        if not new or time.time() - t0 > tmax:
            break
        pb.add_forbidden(new)
        rounds += 1
        start = V.repair(pb, best[1], rng)
    save(best)
    print("BEST", best, round(time.time() - t0), flush=True)


def local_search_round(pb, rng, iters, tmax, start, save):
    return V.local_search(pb, rng, iters, tmax=max(tmax, 60), start=start, save=save,
                          log=lambda *a: print(*a, flush=True))


def main():
    if sys.argv[1] == "prep":
        pt = tuple(tuple(int(ch) for ch in s) for s in sys.argv[2:5])
        prep(pt, sys.argv[5], sys.argv[6], *(int(x) for x in sys.argv[7:9]))
    elif sys.argv[1] == "search":
        search(sys.argv[2:])
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
