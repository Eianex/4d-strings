# ruff: noqa: E501
"""Tables of task other-torsions from the output of other_torsions.py run.

Equality of two models is that of count() of a2cubed_filters_all.py: fine label of the spectrum, cubic couplings Q u H_u, y_t / g and counts of characters.
Run, in the repository:  python FILE new NEW.json WIDE2_FILTERS.json OUT.json   new models against the 169 + 25 older ones, in the order fixed in the report
                         python FILE old OLD.json                               the 169 published rows again, with the corrected orientation of Q, against a2cubed_filters_all.json
"""

import json
import sys
from pathlib import Path

import a2cubed_filters_all as fa

DATA = Path(__file__).resolve().parents[1] / "data"


def load(p):
    return json.loads(Path(p).read_text(encoding="utf8"))


def counts(r):
    return sorted((n, z, x["characters"]) for n, s in r["symmetries"].items() for z, x in s.items())


def sign(r, fine=True):
    return json.dumps([r["signature"]["fine"] if fine else 0, r["yukawas"]["Q, u, H_u"], r["yukawas"]["couplings"], r["yukawas"]["y_t / g"], counts(r)])


def order(r):
    """Order of the report: no light vector first, then the fewest masses chosen for the forces, then pairs; only scenarios whose symmetry comes with the cubic top."""
    v = fa.verdict(r)
    f = [v[a] for a, s in (("forces a", "Z3 + top"), ("forces b", "parity + top")) if v[a] and v[s]]
    return min(([z[1], z[0], r["forces"]["P"]] for z in f), default=None)


def new(p, wide2, out):
    res, old = load(p), load(DATA / "a2cubed_filters_all.json") | load(wide2)
    seen, rows = {}, []
    for k, r in old.items():
        seen.setdefault(sign(r), k)
    fine = {r["signature"]["fine"]: k for k, r in old.items()}
    for k, r in res.items():
        s, v = sign(r), fa.verdict(r)
        rows.append({"key": k, "equal to": seen.get(s), "same spectrum label as": fine.get(r["signature"]["fine"]), "Standard Model a factor": r["Standard Model a factor"], "pairs": r["forces"]["P"], "singlets": r["singlets"], "cubic top": bool(v["top"]),
                     "top and D = 0 in one character": bool(v["Z3 + top"] or v["parity + top"]), "class": "a" if v["a"] else "b" if v["b"] else "", "forces a [chosen, light vector, m_S]": v["forces a"], "forces b": v["forces b"],
                     "Z3 + top": [z[:3] for z in v["Z3 + top"]], "parity + top": [z[2] for z in v["parity + top"]], "order [light vector, chosen, pairs]": order(r), "y_t / g": r["yukawas"]["y_t / g"]})
        seen.setdefault(s, k)
        fine.setdefault(r["signature"]["fine"], k)
    rows.sort(key=lambda z: (z["equal to"] is not None, z["order [light vector, chosen, pairs]"] is None, z["order [light vector, chosen, pairs]"] or [], z["key"]))
    d = [z for z in rows if z["equal to"] is None]
    print("models", len(rows), "new and distinct", len(d), {n: sum(bool(z[n]) for z in d) for n in ("cubic top", "top and D = 0 in one character", "Standard Model a factor", "same spectrum label as")}, {c: sum(z["class"] == c for z in d) for c in "ab"})
    for z in rows:
        print(*(z[n] for n in z), sep=" | ")
    Path(out).write_text("[\n" + ",\n".join(json.dumps(z) for z in rows) + "\n]\n", encoding="utf8")


def old(p):
    a, b = load(p), load(DATA / "a2cubed_filters_all.json")
    for k in a:
        va, vb = fa.verdict(a[k]), fa.verdict(b[k])
        dif = [n for n in ("forces", "yukawas", "signature") if a[k][n] != b[k][n]] + (["characters"] if counts(a[k]) != counts(b[k]) else []) + (["class"] if (va["a"], va["b"]) != (vb["a"], vb["b"]) else [])
        if dif:
            print(k, dif, "class before", "a" * vb["a"] + "b" * vb["b"] or "-", "now", "a" * va["a"] + "b" * va["b"] or "-")
    print(len(a), "rows of", len(b))
    for n, r in (("before", b), ("now", a)):
        d = {sign(x): k for k, x in reversed(r.items()) if k in a}
        v = {k: fa.verdict(x) for k, x in r.items() if k in a}
        print(n, "rows a", sum(z["a"] for z in v.values()), "b", sum(z["b"] for z in v.values()), "distinct", len(d), "a", sum(v[k]["a"] for k in d.values()), "b", sum(v[k]["b"] for k in d.values()))


if __name__ == "__main__":
    {"new": new, "old": old}[sys.argv[1]](*sys.argv[2:])
