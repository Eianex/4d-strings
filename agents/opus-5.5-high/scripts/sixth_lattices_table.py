# ruff: noqa: E501, E741
r"""Survivors of sixth-lattices in one file, ordered by the two cheap tests of m32-vacuum  (task sixth-lattices, step 3)

Test 1: largest m_S for which the three forces meet (miss < 0.5, sixth_lattices_forces.py).   Test 2: a matter parity with a cubic top, no gauge U(1) left, every extra pair massive and at least one light neutrino with a Majorana mass allowed.
Run: python FILE FOLDER OUT.json      (FOLDER has a2|d4|a5 _one, _force, _onep, _rank .json)
"""
import json
import sys

from sixth_lattices_forces import MS, largest

NAME = {"a2": "N(A2^12) - A2", "d4": "N(D4^6) - A2", "a5": "N(A5^4 D4) - A2(D4), hidden SU(5)"}


def k(o):
    return tuple(o["V"]), tuple(round(y, 5) for y in o["y"])


if __name__ == "__main__":
    out, cnt = [], {}
    for t in NAME:
        J = {x: json.load(open(f"{sys.argv[1]}/{t}_{x}.json")) for x in ("one", "force", "onep", "rank")}
        F, W = {k(o): o for o in J["force"]}, {k(o): o for o in J["one"]}
        R = {}
        for r in J["rank"]:
            R.setdefault(k(r), {})[tuple(r["cubic"])] = {x: r[x] for x in ("up", "down", "lepton", "uude", "QQQL", "ue~d", "QQ~d", "QLd", "udd", "mu", "confining b", "z", "neutrinos", "even doublets")}
        c = {"one heavy up, no loose charge": len(W), "D = 0, pairs massive": len(F)} | {f"forces at {s:.0e}": sum(o["misses"][i] < .5 for o in F.values()) for i, s in enumerate(MS)}
        c |= {"parity tried": len(J["onep"]), "test 2": 0, "tests 1 (1e9) and 2": 0}
        done = {k(o): o for o in J["onep"]}
        for q, f in F.items():
            by = {}
            for m in done.get(q, {"models": []})["models"]:
                if not m["never massive"] and not m["leftover"] and m["neutrinos"] and m["cubic"]["up"][0]:
                    by.setdefault(tuple(m["cubic"][x][0] for x in ("up", "down", "lepton")), []).append(m)
            t1, t2 = f["misses"][1] < .5, bool(by)
            c["test 2"] += t2
            c["tests 1 (1e9) and 2"] += t1 and t2
            if not (t1 or t2):
                continue
            g = largest(f["kY"], f["pairs"])
            out.append({"lattice": NAME[t], "tag": t, "V": f["V"], "colour": f["c"], "weak": f["w"], "k_Y": f["kY"], "y": f["y"], "hidden": f["hidden"], "confining": f["confining"], "extra Q u d e, L, Hu": [f[x] for x in ("Qb", "xu", "xd", "xe", "L", "Hu")], "pairs": f["pairs"], "rank at three fields": [f[x] for x in ("up", "down", "lep")],
                        "test 1": t1, "log10 largest m_S": g, "misses": dict(zip(map("{:.0e}".format, MS), f["misses"], strict=True)), "test 2": t2, "parities passing": sum(map(len, by.values())), "by rank at three fields": [{"ranks": list(a), "parities": len(b)} | R.get(q, {}).get(a, {}) for a, b in sorted(by.items(), reverse=True)]})
        cnt[t] = c
        print(t, c, flush=True)
    out.sort(key=lambda o: (-(o["test 1"] and o["test 2"]), -o["test 2"], -(o["log10 largest m_S"] or 0)))
    json.dump({"task": "sixth-lattices", "counts": cnt, "survivors": out}, open(sys.argv[2], "w"), separators=(",", ":"))
    for o in out:
        print(o["tag"], o["V"], round(o["k_Y"], 3), o["hidden"], o["extra Q u d e, L, Hu"], "m_S 10^", o["log10 largest m_S"], o["test 1"], o["test 2"], [(b["ranks"], b["parities"]) for b in o["by rank at three fields"]])
