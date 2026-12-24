"""Data of local-larger-groups: one line for each reading of the main set and of the extension that
reached the non-abelian test, and the D-flat sets of the models that pass the five tests.
Run: PYTHONPATH=CHECK_SCRIPTS python FILE TABLE,TABLE FLAT,FLAT FORCES OUT
"""

import json
import sys

import larger_groups_deep as ld
import z3xz6_check_flat as fl
import z3xz6_sib_deep as dp


def read(paths):
    return [json.loads(t) for p in paths.split(",") for t in open(p, encoding="utf8")]


def main(table, flat, forces, out):
    ld.adapt()
    done = {(r["row"], *r["model"][1:]): r for r in read(forces)}
    shut = {(r["row"], *r["model"][1:]): r for r in read(flat) if r["result"] != "yes"}
    rows, seen = [], set()
    for r in read(table):
        k = r["row"], *r["model"][1:]
        if k in seen or (k not in done and (k not in shut or "clean Y" in r)):
            continue
        seen.add(k)
        d = done.get(k) or {"fails": "2: " + shut[k]["result"], "farkas": shut[k].get("farkas")}
        keep = ("row", "model", "group", "levels", "kY", "charge unit", "hidden", "a, b, w", "Y")
        more = ("fails", "vacuum", "eaten", "pairs", "fractional", "extras", "singlets", "ranks")
        x = {c: r[c] for c in keep}
        x |= {c: d[c] for c in (*more, "top", "forces", "free masses", "farkas") if d.get(c)}
        x["fails"] = d["fails"]
        if d["fails"] is None:
            q = {**r, "co": [[2 * v / sum(t * t for t in a) for v in a] for a in r["a, b, w"]]}
            q |= {"frame": "table", "index": r["row"]}
            f = fl.Flat(dp.register(q)).f.f
            x["set: n1, n2, 3R (3), charge x 432 on blocks 0, 2, 3 (18), |v|^2"] = [
                [*map(int, f[i].n), *f[i].r.tolist(), *f[i].charge[:6], *f[i].charge[12:], v]
                for i, v in zip(d["set"], d["|v|^2"], strict=True)
            ]
        rows.append(x)
        print(x["row"], x["model"], x["fails"], flush=True)
    with open(out, "w", encoding="utf8", newline="\n") as h:
        h.write("[\n" + ",\n".join(json.dumps(r, separators=(",", ":")) for r in rows) + "\n]\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
