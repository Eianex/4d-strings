"""Hidden non-abelian factors of A6 (0, 0), A6 (1, 2) and A8 (2, 1): matter, D-flat sets that keep
them, masses of their doublets (task z3xz6-dilaton).

matter    from the field file alone: doublets by Standard Model charge, sum of T, b = 3N - sum T
          with all matter and with what no mass can remove while hidden factor x SM is unbroken;
          exact Green-Schwarz check sum T q = k Tr q / 24 on the charges.
flat      vevs neutral under one hidden factor only: largest D-flat set (mixed-integer program),
          exact |v|^2, or an exact Farkas vector of the U(1) part; what stays unbroken.
masses    lowest number of vevs of every doublet x doublet entry, with the rules of
          z3xz6_check_fields.py, with the nine roots per plane and with the three of `sharp`.
Run: SIB=<dir with the z3xz6_sib_*.py scripts and json of local-z3xz6-siblings>
     PYTHONPATH=src;agents/opus-5.5-high/scripts;SIB python FILE SIB [--save]
"""

import itertools
import json
import sys
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
import z3xz6_check_content as ct
import z3xz6_check_flat as fl
import z3xz6_check_orders as zo
import z3xz6_check_spectrum as z

DATA = Path(__file__).resolve().parents[1] / "data"
MODELS = {"A6": (0, 0), "A6_t1_l2": (1, 2), "A8_t2_l1": (2, 1)}


def patch(sib):
    """Let the programs of z3xz6-check read the two new models."""
    a = json.loads((sib / "z3xz6_sib_fields.json").read_text(encoding="utf8"))
    r = json.loads((sib / "z3xz6_siblings.json").read_text(encoding="utf8"))["rows"]
    r = next(x for x in r if x["model"] == ["A8", 2, 1])
    ref = z.stored("A6")["row"]
    a8 = {**a["A8_t2_l1"]["definition"], "216 delta": None, "Y": r["Y"],
          "a, b, w": (np.array(r["co"]) / 2).tolist()}
    z.stored = lambda name: {"row": a8 if name.startswith("A8") else ref}
    ct.CHOICE.update(MODELS)
    return a


def factors(m):
    pos, out = 0, []
    for g in m["group"]:
        n = len(g["simple roots (charge units)"])
        out.append((g, pos, n))
        pos += n
    return out


def matter(m):
    f, out = m["fields"], []
    q = np.array([x["charge"] for x in f], dtype=object)
    tr = q.sum(0)
    for g, p, n in factors(m):
        if g["Standard Model"]:
            continue
        assert n == 1
        lab = [x["Dynkin labels"][p] for x in f]
        sm = [tuple(x["SM weight (l1, l2, 2T3, 6Y)"]) for x in f]
        dyn = [tuple(x["Dynkin labels"][:p] + x["Dynkin labels"][p + 1:]) for x in f]
        # T of the whole field list = sum of T3^2 = sum (label/2)^2 over components
        total = sum(Fr(a * a, 4) for a in lab)
        # Green-Schwarz: sum T3^2 q = k Tr q / 24
        lhs = [sum(Fr(a * a, 4) * int(c) for a, c in zip(lab, q[:, j], strict=True))
               for j in range(q.shape[1])]
        gs = all(a == Fr(g["level"] * int(t), 24) for a, t in zip(lhs, tr, strict=True))
        # chiral part: weights of SM x factor; a pair needs opposite SM weights (SU(2) is real)
        chir = Fr(0)
        left = Counter()
        for spin in {abs(a) for a in lab} - {0}:
            c = Counter(w for w, a in zip(sm, lab, strict=True) if a == spin)
            for w, k in c.items():
                bar = c.get(tuple(-t for t in w), 0)
                extra = max(k - bar, 0)
                if w == tuple(-t for t in w):            # real: an odd doublet stays
                    extra = k % 2 if spin == 1 else 0
                if extra:
                    left[str(w), spin] += extra
                    chir += Fr(extra * spin * spin, 2)
        out.append({
            "level": g["level"], "components with label 1, 2": [lab.count(1), lab.count(2)],
            "sum T": str(total), "b all": str(6 - total), "sum T chiral": str(chir),
            "b best": str(6 - chir), "Green-Schwarz exact on all charges": gs,
            "content (l1, l2, 2T3, 6Y; label)": {f"{w} {a}": k for (w, a), k in sorted(
                Counter((w, a) for w, a in zip(sm, lab, strict=True) if a > 0).items())},
            "cannot be paired": {f"{w} {a}": k for (w, a), k in sorted(left.items())},
            "charged under other factors": sum(
                a > 0 and any(d) for a, d in zip(lab, dyn, strict=True)),
        })
    return out


def sharp(f):
    """Three roots per plane instead of nine (scripts/z3xz6_yukawas.py of branch z3xz6-yukawas)."""
    tri = [[s[list(t)] for t in itertools.combinations(range(9), 3) if not s[list(t)].sum(0).any()]
           for s in f.s]
    good = [t for t in itertools.product(*tri)
            if not any((a @ z.C @ b.T).any() for a, b in itertools.combinations(t, 2))]
    f.s = list(good[0])
    f.reach.cache_clear()


def flat(x, m, root):
    """Largest D-flat set of singlets neutral under the root."""
    import z3xz6_sib_deep as dp
    import z3xz6_sib_flat as sf

    lab = x.q @ np.kron(np.eye(4), z.C) @ root * 2 / (root @ np.kron(np.eye(4), z.C) @ root)
    x.s = [i for i in x.all_s if abs(lab[i]) < 1e-9]
    ids = set(x.s)
    x.clash = [c for c in x.all_clash if c[0] in ids and c[1] in ids]
    out = {"singlets neutral under the factor": len(x.s)}
    idx, msg = x.largest()
    if idx is None:
        q = [[int(a) for a in x.q[i]] for i in x.s]
        t = [int(a) for a in x.t]
        _, piv = sf.rref([[Fr(a) for a in r] for r in [*q, t]])
        ans, y = sf.simplex([[r[k] for k in piv] for r in q], [-t[k] for k in piv])
        return {**out, "flat": False, "message": msg, "Cartan part": ans,
                "Farkas": [str(a) for a in y] if ans == "no" else None}, None
    idx, y = dp.exact(x, idx)
    return {**out, "flat": True, "ids": [int(i) for i in idx], "|v|^2": [str(a) for a in y],
            "left (rank, roots)": [int(a) for a in x.unbroken(idx)]}, idx


def doublets(x, idx, root, kmax):
    lab = np.round(x.q @ np.kron(np.eye(4), z.C) @ root * 2 / (
        root @ np.kron(np.eye(4), z.C) @ root)).astype(int)
    up = [i for i in range(len(lab)) if lab[i] == 1]
    low = []
    for i in up:
        c = tuple(x.q[i] - root)
        f = x.f.f[i]
        j = [k for k, g in enumerate(x.f.f) if tuple(g.charge) == c and g.n[0] % 3 == f.n[0] % 3
             and g.n[1] == f.n[1] and tuple(g.r) == tuple(f.r) and tuple(g.pr) == tuple(f.pr)]
        assert len(j) == 1
        low += j
    s = zo.Search(x.f, idx, kmax)
    out = []
    for a, b in itertools.combinations(range(len(up)), 2):
        r, r2 = s.lowest((up[a], low[b])), s.lowest((up[b], low[a]))
        assert (r and r[0]) == (r2 and r2[0]), (r, r2)            # SU(2) invariance
        if r:
            out.append((a, b, int(r[0]), [int(i) for i in r[1][2:]]))
    lab4 = [x.f.f[i].lab for i in up]
    best = {}

    def go(left, used):
        """Perfect matchings: least total number of vevs."""
        if not left:
            return 0, []
        a, res = left[0], None
        for e in out:
            if e[0] == a and e[1] in left:
                r = go([t for t in left if t not in (a, e[1])], used)
                if r and (res is None or r[0] + e[2] < res[0]):
                    res = r[0] + e[2], [e, *r[1]]
        return res
    best = go(list(range(len(up))), ())
    # exact neutrality of prod m . exp(-8 pi^2 k S)
    neutral = None
    if best:
        tot = sum(x.q[up[i]] + x.q[low[i]] for i in range(len(up))) // 2
        vev = sum(x.q[i] for e in best[1] for i in e[3])
        neutral = bool(not (tot + vev).any() and not (12 * tot - x.t).any())
    return {"doublets (upper id, lower id, SM weight)": [
        [int(a), int(b), [int(t) for t in w]] for a, b, w in zip(up, low, lab4, strict=True)],
        "entries (a, b, k, vevs)": out,
        "cheapest full mass (total k, entries)": best,
        "vevs of prod m cancel the anomalous shift of exp(-8 pi^2 S), 14 charges": neutral}


def main(sib, save):
    sib = Path(sib)
    a, res = patch(sib), {}
    for name in MODELS:
        m = a[name]
        res[name] = {"factors": matter(m)}
        print(name, json.dumps(res[name], indent=1), flush=True)
        x = fl.Flat(name)
        assert [list(f.charge[:6]) + list(f.charge[12:]) for f in x.f.f] == [
            f["charge"] for f in m["fields"]]
        x.all_s, x.all_clash = x.s, x.clash
        hid = [t for t in factors(m) if not t[0]["Standard Model"]]
        for (g, _, _), out in zip(hid, res[name]["factors"], strict=True):
            r = np.array(g["simple roots (charge units)"][0])
            root = np.r_[r[:6], r[:6], r[6:]]
            out["published sets break it"] = {
                k: bool(np.any([x.q[i] @ np.kron(np.eye(4), z.C) @ root for i in v["ids"]]))
                for k, v in m["D-flat sets"].items()}
            out["flat set that keeps it"], idx = flat(x, m, root)
            if idx and g["level"] == 1:
                out["masses"] = doublets(x, idx, root, 4)
                s9 = x.f.s
                sharp(x.f)
                w = doublets(x, idx, root, 4)
                out["same orders with three roots per plane"] = [e[:3] for e in w[
                    "entries (a, b, k, vevs)"]] == [e[:3] for e in out["masses"][
                        "entries (a, b, k, vevs)"]]
                out["masses, three roots per plane"] = w
                x.f.s = s9
                x.f.reach.cache_clear()
            print(json.dumps({k: v for k, v in out.items() if "content" not in k})[:4500],
                  flush=True)
    if save:
        (DATA / "z3xz6_dilaton_hidden.json").write_text(
            json.dumps(res, separators=(",", ":")) + "\n", encoding="utf8", newline="\n")


if __name__ == "__main__":
    main(sys.argv[1], "--save" in sys.argv)
