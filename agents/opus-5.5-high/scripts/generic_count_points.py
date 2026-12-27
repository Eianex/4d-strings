# ruff: noqa: E501
"""The stored vacua of M1, M2, M4, M9, M10 in the field names of the LABELS files of this run (matched by their charges), for generic_count_rank.py (task generic-count).

Run: python FILE DIR OUT.json      DIR holds the LABELS files of allorders_labels.py: KEY.pkl, and KEYt.pkl for the other torsions
"""

import gzip
import json
import sys
from collections import defaultdict

import numpy as np
from e62f_set_rules import Content

DATA = "../data/"


def chart(c, names):
    """{stored name: name here} from {stored name: charges}; fields with equal charges are taken in order."""
    by, use, out = defaultdict(list), defaultdict(int), {}
    for j in range(len(c.comp)):
        by[tuple(c.q[j].tolist())].append(j)
    for n, q in names:
        q = tuple(q)
        out[n] = c.name[by[q][use[q]]]
        use[q] += 1
    return out


def dterm(c, pt):
    """Largest Cartan D over the sum of the moduli of its terms (Fayet-Iliopoulos fixed by least squares)."""
    u, x = float(c.d["U"]), np.array([abs(complex(float(a), float(b))) ** 2 for a, b in pt.values()])
    q = np.array([c.q[c.name.index(n)] for n in pt]) / u
    s, t = x @ q, -np.array(c.d["trace"], float) / u
    xi = s @ t / (t @ t)
    return float(np.abs(s - xi * t).max() / (x @ np.abs(q)).max()), float(xi)


def main(d, out):
    res = {}

    def add(k, c, pt):
        res[k] = pt
        print(k, "vevs", len(pt), "D over the sum of its terms, FI", dterm(c, pt), flush=True)

    c = Content(d + "/0D0A9B9832EE.pkl", 0)
    m = chart(c, [(z["name"], z["charges"]) for z in json.load(open(DATA + "real_w_second_labels.json"))["labels"]])
    for i, r in enumerate(map(json.loads, open(DATA + "real_w_0D0A9B9832EE_carry.jsonl"))):
        add(f"M2.{i}", c, {m[n]: v for n, v in r["zeros"][0]["x"].items()})
    for tag, key, fs in (("M1", "551D40AD725A", ["real_551d_cert_Z0_A0_degree7", "real_551d_cert_Z0_A0_degree8", "climb_551d_cert_degree10", "rsym_551d_points_cert"]),
                         ("M4", "C14C91A0588D", ["c14c_chosen_cert_degree7_exact", "c14c_chosen_cert_degree8", "c14c_chosen_cert_degree9", "c14c_chosen_cert_degree10_window_high1001"])):  # fmt: skip
        c = Content(f"{d}/{key}.pkl", 0)
        for f in fs:
            r = json.load(gzip.open(f"{DATA}{f}.json.gz", "rt"))
            m = chart(c, [(z["name"], z["charges"]) for z in r["fields"]])
            for i, p in enumerate(r["points"].values()):
                pt = {m[z["name"]]: v for z, v in zip(r["fields"], p["v"], strict=True) if abs(complex(float(v[0]), float(v[1]))) > 1e-25}
                add(f"{tag}.{f.split('cert_')[-1]}.{i}", c, pt)
    cs = {"M9": Content(d + "/A2875013B181t.pkl", 0), "M10": Content(d + "/ADE85C047396t.pkl", 0)}
    for i, r in enumerate(map(json.loads, gzip.open(DATA + "other_torsions_zeros.jsonl.gz", "rt"))):
        tag = {"A2875013B181-0-2": "M9", "ADE85C047396-0-1": "M10"}.get(r["key"])
        for k, z in enumerate(r["every zero in double precision"] if tag else []):
            add(f"{tag}.{r['char']}.{i}.{k}", cs[tag], z)
    json.dump(res, open(out, "w"))


if __name__ == "__main__":
    main(*sys.argv[1:])
