"""Contents of all models (own field list): pairs, extra vectors, least force miss with every copy
free.

Extra vectors with Standard Model charge get a mass from the breaking and eat one chiral pair of
their own type: those pairs are
taken off (if the pair is not there the model cannot be broken with D = 0 to the Standard Model
without another source).
Run: python FILE DEFINITIONS.json OUT.json ROW:TORSION[:ORDER] ...
"""

import json
import sys

import a2cubed_check_models as cm
import a2cubed_rank_fields as rf
import a2cubed_rank_tests as rt


def main(defs, out, *models):
    res = []
    for m in models:
        row, tor, *o = map(int, m.split(":"))
        f = rf.load(defs, row, o[0] if o else 0, tor)
        st = rt.Study(f)
        c = st.content()
        n = c.pop("singlets")
        eaten = st.eaten
        pairs = {t: c.get(rt.name(t), 0) for t in st.types()}
        for t, k in eaten.items():
            pairs[t] = pairs.get(t, 0) - k
        short = {rt.name(t): k for t, k in pairs.items() if k < 0}
        pairs = {t: k for t, k in pairs.items() if k > 0}
        r = {
            "model": f.name,
            "hidden": [[g.rank, g.level] for g in f.factors],
            "extra vectors": f.extra_vectors,
            "eaten": {rt.name(t): k for t, k in eaten.items()},
            "pairs before": c,
            "missing to be eaten": short,
            "pairs left": {rt.name(t): k for t, k in pairs.items()},
            "P": sum(pairs.values()),
            "singlets": n,
            "miss, every copy free": [round(rt.all_free(pairs, s)[0], 2) for s in (False, True)],
        }
        up = st.up()
        r["up"] = {k: up[k] for k in ("Q, u, H_u", "couplings", "H_u by rank", "one heavy family")}
        res.append(r)
        print(json.dumps(r, default=lambda v: v.item()), round(cm.memory()), flush=True)
    with open(out, "w", encoding="utf8", newline="\n") as fo:
        fo.write(
            "[\n" + ",\n".join(json.dumps(r, default=lambda v: v.item()) for r in res) + "\n]\n"
        )


if __name__ == "__main__":
    main(*sys.argv[1:])
