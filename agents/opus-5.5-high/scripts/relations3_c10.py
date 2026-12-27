# ruff: noqa: E501
r"""Content 10 with its exact Z4^R: is there a set of vevs with F equations <= flat directions, D = 0 and a real mass term with at most KM vevs for every extra pair and three families? (task relations-3)

The complete tree of z4r_e16b_all.py with one change: an entry of a mass matrix counts only if a real monomial with at most KM vevs of the set feeds it (integer program, every rule), not "allowed at some order".
Supports that feed an entry and sets that do not are remembered, so each integer program is solved once for a family of sets.  Cuts of an earlier run with masses at any order stay valid and are read first.
F: every real term with at most 99 vevs.  Generic coefficients.
Run: python FILE PHASES.pkl GAMMAS.pkl KM ENUM OUT.pkl SECONDS [OLD.pkl]
"""

import os
import pickle
import subprocess
import sys
import time

import numpy as np
import plane_exchange_flat as pf
import plane_exchange_vacuum as pv
import z4r_e16b_count as zc
from relations2_z4r import lowest
from z4r_e16b_all import Hull, flat_cut, strong_all
from z4r_e16b_count import RNG, extend, minimal, reduced
from z4r_e16b_gamma import load
from z4r_e16b_sets import AllOrders

zc.CAP = 2500


class Real(zc.Mass):
    """Entries fed by a real term with at most KM vevs."""

    def __init__(self, st, y, tensor, km):
        super().__init__(st, y)
        self.tensor, self.km, self.good, self.bad, self.solved, self.now = tensor, km, {}, {}, 0, None

    def ok(self, idx, S, fs, g, cone):
        k = self.lab(*idx).tobytes()
        if any(z <= fs for z in self.good.setdefault(k, [])):
            return True
        if any(fs <= z for z in self.bad.setdefault(k, [])):
            return False
        if not self.charges(idx, fs, S):                                     # no term at any order: a covector or the group, valid for every set on its good side
            return False
        r = lowest(self.st, self.tensor, list(idx), S, float(self.km))
        self.solved += 1
        if r is None or r[0] == "undecided":
            self.bad[k] = [z for z in self.bad[k] if not z <= fs] + [fs]
            return False
        self.good[k].append(frozenset(r[1]))
        return True

    def charges(self, idx, fs, S):
        k = self.lab(*idx).tobytes()
        if self.now != fs:
            self.now, self.g, self.cone = fs, self.full.group(S), self.full.cone(S)
        if super().ok(idx, S, fs, self.g, self.cone):
            return True
        z = next(z for good, z in self.cache[k] if not good and fs <= z)
        self.bad[k] = [y for y in self.bad[k] if not y <= z] + [z]
        return False

    def fail(self, S):
        fs = frozenset(S)
        for name, ent, want in self.blocks:
            if pf.rank([[self.ok(e, S, fs, None, None) for e in r] for r in ent]) < want:
                return name
        for name, hs in self.yuk.items():
            if not any(pf.rank([[self.ok(e, S, fs, None, None) for e in r] for r in ent]) >= 3 for ent in hs):
                return name
        return None


def main(phases, gam, km, exe, out, seconds, old=""):
    d, fl, act = load(phases)
    st, t0 = pf.Study(act, pv.Labels(act)), time.time()
    g = [x for x in pickle.load(open(gam, "rb"))["gammas"] if x["class"] == "clean"][0]
    S, X, T = g["S"], g["X"], zc.Terms(d, fl)
    M, n = Real(st, g["y"], T.tensor, int(km)), len(S)
    q, _, k = reduced(d, S)
    Q, tr = d["q"][S], d["q"].sum(0)
    A, H = AllOrders(st, S, T.tensor, 99.0), Hull(st, S, 99.0)
    if old:
        o = pickle.load(open(old, "rb"))
        assert o["S"] == S and o["X"] == X
        sup, hits, imp = {x: list(v) for x, v in o["sup"].items()}, set(o["hits"]), set(o["imp"])
        if "good entries" in o and o["km"] == int(km):
            M.good, M.bad = o["good entries"], o["bad entries"]
    else:
        sup, hits, imp = {x: minimal(v) for x, v in T.equations(S, X, 7).items()}, set(), set()
    fail = lambda s: M.fail([S[i] for i in s])  # noqa: E731
    print("vevs", n, "equations", len(X), "masses to", km, "vevs; all on fails:", fail(range(n)), "| cuts read", len(hits), len(imp), flush=True)
    p = subprocess.Popen([exe], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, bufsize=1)
    w = np.zeros(n)
    for v in sup.values():
        for s in v:
            w[list(s)] += 1 / len(s) ** 2
    good, rounds, stat, res, nodes = [], 0, {"flat": 0, "rank": 0, "mass": 0, "term": 0, "strong": 0}, "time", 0

    def save():
        with open(out + ".new", "wb") as f:
            pickle.dump({"S": S, "X": X, "km": int(km), "sup": sup, "hits": hits, "imp": imp, "good": good, "result": res, "rounds": rounds, "stat": stat, "good entries": M.good, "bad entries": M.bad}, f)
        os.replace(out + ".new", out)

    while time.time() - t0 < float(seconds):
        rounds += 1
        z = w.copy()
        for h in hits:
            z[list(h)] += 1 / len(h) ** 2
        pos = np.argsort(np.argsort(-z, kind="stable"), kind="stable")
        back = np.argsort(pos)
        put = lambda s, pos=pos: sum(1 << int(pos[i]) for i in s)  # noqa: E731
        lines = [f"{n} {-k} 40 {len(X)}", *(" ".join(["0", *(str(put(s)) for s in sup[x])]) for x in X), " ".join(["0", *(str(put(s)) for s in hits)]), " ".join(["0", *(f"{put(i)} {put(h)}" for i, h in imp)])]
        p.stdin.write("\n".join(lines) + "\n")
        p.stdin.flush()
        sols = []
        while not (z := p.stdout.readline()).startswith("end"):
            assert z, "enumerator stopped"
            sols.append(sorted(int(back[j]) for j in range(n) if int(z) >> j & 1))
        nodes = int(z.split()[1])
        if not rounds % 5 or not sols:
            print(f"   round {rounds} solutions {len(sols)} nodes {nodes} cuts {stat} hits {len(hits)} imp {len(imp)} programs {M.solved} {time.time() - t0:.0f} s", flush=True)
            save()
        if not sols:
            res = "complete"
            break
        for j in RNG.permutation(len(sols)):
            on = sols[j]
            son = set(on)
            if any(not set(h) & son for h in hits) or any(set(i) <= son and not set(h) & son for i, h in imp):
                continue
            c = flat_cut(Q, tr, on)
            if c:
                stat["flat"] += 1
                if c[0] == "always":
                    hits.add(tuple(c[1]))
                else:
                    imp |= {((i,), tuple(c[1])) for i in c[0]}
                continue
            rk = lambda s: np.linalg.matrix_rank(q[s], 1e-8) < k  # noqa: E731
            if rk(on):
                stat["rank"] += 1
                m = extend(rk, on, range(n))
                hits.add(tuple(i for i in range(n) if i not in m))
                continue
            new = [(x, s) for x in X if not any(set(s) <= son for s in sup[x]) and (s := A.support(x, on))]
            for x, s in new:
                stat["term"] += 1
                sup[x] = [z for z in sup[x] if not set(s) <= set(z)] + [tuple(s)]
            ac = [x for x in X if any(set(s) <= son for s in sup[x])]
            if len(ac) - len(on) + k > 0:
                continue
            if fail(on):
                stat["mass"] += 1
                for _ in range(3):
                    m = extend(fail, on, RNG.permutation(n).tolist())
                    hits.add(tuple(i for i in range(n) if i not in m))
                continue
            J = strong_all(H, ac, on)
            if J:
                stat["strong"] += 1
                son2, need = set(on), set()
                for x in J:
                    need |= set(min((z for z in sup[x] if set(z) <= son), key=lambda z: len(set(z) - need)))
                for i in RNG.permutation(n).tolist():
                    if i not in son2 and H.dim(J, sorted(son2 | {i})) < len(J):
                        son2.add(i)
                imp.add((tuple(sorted(need)), tuple(i for i in range(n) if i not in son2)))
                continue
            good.append({"on": [S[i] for i in on], "active": ac, "excess": len(ac) - len(on) + k})
            print("   SURVIVES", good[-1], flush=True)
            res = "found"
        if res == "found":
            break
    p.stdin.close()
    save()
    print("RESULT", res, "survivors", len(good), "rounds", rounds, stat, "nodes of the last tree", nodes, f"{time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
