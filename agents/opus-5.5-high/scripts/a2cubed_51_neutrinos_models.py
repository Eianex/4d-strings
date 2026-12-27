# ruff: noqa: E501
"""The flat sets of local-a2cubed-proton with the second code: exact group, charges of the light families, the count mod 9.

Only models with the Standard Model as a factor (other contents: only what the stored data say).
Run: PYTHONPATH=<rank_fields>:agents/opus-5.5-high/scripts python FILE CHECK.jsonl VACUA.jsonl OUT.json
"""

import itertools
import json
import sys
from collections import Counter
from pathlib import Path

import a2cubed_51_check_symmetry as sy
import a2cubed_check_models as cm
import a2cubed_rank_fields as rf
import numpy as np
from a2cubed_51_check_rules import NAMES

DEFS = Path(__file__).resolve().parents[1] / "data" / "a2cubed_definitions.json"
W, U = sy.W, 432


class Model:
    """Components with labels only."""

    def __init__(self, row, order, torsion):
        _, _, mod, fr = next(cm.models(DEFS, row, (order,), (torsion,), (0,)))
        f = self.f = rf.Fields(mod, fr, str(row))
        g = np.round(f.lat.gram).astype(int).astype(object)
        self.q, self.lab, self.sm, self.id = [], [], [], []
        y36 = np.round(36 * f.y).astype(int).astype(object)
        for x in f.mult:
            for h, q in enumerate(x["high"]):
                for i, j, k in x["smw"]:
                    c = (q - i * f.sm[0] - j * f.sm[1] - k * f.sm[2]).astype(object)
                    pr = np.array([int(v) // 6 for v in x["PR"]], dtype=object)
                    self.lab.append([*c, *x["g"], *(-v for v in x["rB"]), *pr])
                    w = [2 * int(c @ g @ r.astype(object)) // int(r @ f.lat.gram @ r) for r in f.sm]
                    self.sm.append([*w, int(6 * (c @ g @ y36)) // (36 * U)])
                    self.id.append((x["id"], h))
        self.lab, self.sm = np.array(self.lab, dtype=object), np.array(self.sm, dtype=int)
        self.roots = f.roots


def trivial():
    """Relations of a picture change, as in content 51 (the same three planes in the whole class)."""
    rel = [[0] * 33, [0] * 33]
    rel[0][22], rel[1][23] = 6, 3
    for i, e in ((0, (-6, -6)), (0, (12, 12)), (1, (-6, -6)), (1, (12, 12)), (2, (12, 0)), (2, (0, 12)), (2, (-12, -12))):
        z = [0] * 33
        z[24 + i] = 6
        z[27 + 2 * i], z[28 + 2 * i] = -e[0], -e[1]
        rel.append(z)
    return rel


def left(a, b, n, w):
    """Unpaired charges after all mass terms a + b = w."""
    a, b = list(a), list(b)
    for x in list(a):
        if (w - x) % n in b:
            a.remove(x)
            b.remove((w - x) % n)
    return sorted(a), sorted(b)


def study(row, order, torsion, sets):
    m = Model(row, order, torsion)
    at = {}
    for i, k in enumerate(m.id):
        at.setdefault(k, []).append(i)
    out = []
    for s in sets:
        good = [k for k in s["set"] if tuple(k) in at and not m.sm[at[tuple(k)][0]].any()]
        vev = [at[tuple(k)][0] for k in good]                         # ties in the numbering: entries of 31, 32 can be missing
        g = sy.Quotient([*m.lab.tolist(), W], [*trivial(), *m.lab[vev].tolist()])
        t = [i for i, k in enumerate(g.div) if k]
        r = {"row": row, "grade": s.get("grade"), "vevs": len(s["set"]), "entries not found": len(s["set"]) - len(vev), "finite group": [g.div[i] for i in t], "continuous": g.div.count(0)}
        q = sy.Quotient(m.lab[:, :22].tolist(), m.lab[vev, :22].tolist())
        r["gauge part alone"] = [k for k in q.div if k]
        if len(t) == 1:
            n = g.div[t[0]]
            v = np.array([g.value(x)[t[0]] for x in m.lab.tolist()])
            w = g.value(W)[t[0]]
            r |= charges(m, at, v, n, w)
        out.append(r)
        print(json.dumps(r, default=str), flush=True)
    return out


def charges(m, at, v, n, w):
    """Shift the character by Cartan charges until it is constant on multiplets and 0 on Q (first Q if they differ)."""
    top = {}
    for k, idx in at.items():
        i = next(i for i in idx if min(m.sm[i][:3]) >= 0 and sum(m.sm[i][:3]) == max(sum(abs(m.sm[j][:3])) for j in idx if min(m.sm[j][:3]) >= 0))
        top[k] = i
    q3 = sum(tuple(m.sm[i]) == (0, 1, 1, 1) for i in top.values())
    sm = m.sm if q3 >= 3 else np.c_[m.sm[:, 1], m.sm[:, 0], m.sm[:, 2], -m.sm[:, 3]]
    name = {k: NAMES.get(tuple(int(x) for x in sm[i]), "?") for k, i in top.items()}
    if "Q" not in name.values():
        return {"note": "larger group"}
    for k in (1, 2, 3, 6):
        for a in itertools.product(range(n * k), repeat=4):
            z = (k * v + sm @ np.array(a)) % (n * k)
            if (z % k).any():
                continue
            z = z // k
            if any(len({int(z[i]) for i in idx}) > 1 for idx in at.values()):
                continue
            x = {c: int(z[i]) for c, i in top.items()}
            if next(x[c] for c in x if name[c] == "Q") == 0:
                break
        else:
            continue
        break
    else:
        return {"note": "no shift found"}
    by = {}
    for c, r in name.items():
        by.setdefault(r, []).append(x[c])
    _, d = left(by.get("db", []), by["d"], n, w)
    _, u = left(by.get("ub", []), by["u"], n, w)
    _, e = left(by.get("eb", []), by["e"], n, w)
    hh, ll = left(by["H"], by["L"], n, w)
    c = Counter()
    for idx in at.values():
        for i in idx:
            c[int(z[i])] += 1
    res = {"W": w, "Q": sorted(by["Q"]), "u": u, "d": d, "e": e, "unpaired H": hh, "unpaired L": ll, "X(H)": dict(Counter(by["H"])),
           "singlets": dict(sorted(Counter(by["1"]).items()))}
    if n == 3 and w == 0:
        res["net number over all fermions, mod 9"] = (c[1] - c[2]) % 9
        res["net singlets X = 1 minus X = 2"] = res["singlets"].get(1, 0) - res["singlets"].get(2, 0)
    return res


def main(check, vacua, out):
    known = {}
    for line in open(check, encoding="utf8"):
        r = json.loads(line)
        k = next(x for x in r["models"] if x["difference with the author's index, all charges"] == 0)
        known[r["row"]] = (k["order"], k["torsion"])
    todo = {}
    for line in open(vacua, encoding="utf8"):
        r = json.loads(line)
        if "larger group" not in r.get("source", "") and r.get("set"):
            todo.setdefault(r["row"], []).append(r)
    res = []
    for row, sets in sorted(todo.items()):
        res += study(row, *known[row], sets)
    Path(out).write_text("\n".join(json.dumps(r, default=str) for r in res) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
