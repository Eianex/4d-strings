"""True group and content of the 29 rows of local-larger-groups with the author's hypercharge.

For each row of z3xz6.json whose Y acts on a root that is not a gluon or W, and each of its nine
(torsion, lift): vectors (charged and neutral, 18 sectors), simple factors, roots with Standard
Model charge outside it (labels l1, l2, 2T and Y), roots of the hidden group, net content.
Kept when the net content is three families. Fingerprints join equal spectra.
Run: PYTHONPATH=CHECK_SCRIPTS python FILE SPECTRA LEVELS_A LEVELS_B OUT
"""

import hashlib
import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr

import numpy as np
import z3xz6_check_content as ct
import z3xz6_check_spectrum as z
import z3xz6_sib_hyper as hy

CLEAN = {"A6", "A35", "B10", "B41"}


def rows(pa, pb):
    d = json.loads((z.HERE / "data/z3xz6.json").read_text(encoding="utf8"))["levels sample"]
    lev = {c: [json.loads(t) for t in open(p, encoding="utf8")] for c, p in (("A", pa), ("B", pb))}
    for r in d["rows"]:
        s = lev[r["case"]][r["row"]]
        assert s["216 h"] == r["216 h"] and s["216 s"] == r["216 s"]
        yield f"{r['case']}{r['row']}", r, np.array(s["a, b, w"])


def unit(vals):
    """Least multiple of 6 that makes every value integral."""
    for d in range(6, 6 * 121, 6):
        if np.abs(vals * d - np.round(vals * d)).max() < 2e-3 * d / 6:
            return d
    raise ValueError("no unit")


def describe(spec, frame, y):
    """(unit, labels of matter, multiplets, labels of roots), labels (l1, l2, 2T, unit Y); None if
    the frame is not in the group."""
    q, r, n = spec.q, spec.root, spec.n
    co = np.array([2 * x / (x @ x) for x in frame])
    if any(np.abs(r - x).max(1).min() > 1e-4 for x in frame):
        return None
    u = unit(np.r_[q @ y, r @ y])
    lab = np.round(np.column_stack([q @ co.T, u * (q @ y)])).astype(int)
    assert np.abs(q @ co.T - lab[:, :3]).max() < 1e-4
    rl = np.round(np.column_stack([r @ co.T, u * (r @ y)])).astype(int)
    return u, lab, ct.multiplets(lab.tolist(), n.tolist()), rl


def fingerprint(spec, frame, y):
    """Same in every run; the shift before rounding keeps halves away from the edge."""
    f = np.column_stack(
        [
            spec.n,
            (spec.q**2).sum(1),
            np.abs(spec.q @ (spec.n @ spec.q)),
            np.abs(spec.q @ y),
            np.abs(spec.q @ spec.root.T).sum(1),
            (spec.q @ frame.T) ** 2 @ np.ones(3),
        ]
    )
    f = np.floor(f * 200 + 0.31).astype(np.int64)
    return hashlib.sha1(np.array(sorted(f.tolist())).tobytes()).hexdigest()[:16]


def families(net, u):
    """1 or -1: three families with Y or with -Y; 0: no."""
    for o, sg in ((1, 1), (-1, 1), (1, -1), (-1, -1)):
        s = sg * u // 6
        want = {(1, 0, 1, s): 3, (0, 1, 0, -4 * s): 3, (0, 1, 0, 2 * s): 3}
        if o < 0:
            want = {(0, 1, 1, s): 3, (1, 0, 0, -4 * s): 3, (1, 0, 0, 2 * s): 3}
        want |= {(0, 0, 1, -3 * s): 3, (0, 0, 0, 6 * s): 3}
        if net == want:
            return sg
    return 0


def main(spectra, pa, pb, out):
    data = defaultdict(list)
    for line in open(spectra, encoding="utf8"):
        data[line[:20].split('"')[3]].append(line)
    first, prints, res = {}, {}, []
    for name, r, frame in rows(pa, pb):
        key = r["case"], tuple(r["216 h"]), tuple(r["216 s"])
        src = first.setdefault(key, name)
        if name in CLEAN:
            continue
        y = np.array(r["Y"])
        got = []
        for line in data[src]:
            d = json.loads(line)
            spec = hy.Spec(d)
            x = describe(spec, frame, y)
            if x is None:
                got.append("no frame")
                continue
            u, _, c, rl = x
            sg = families(ct.net(c), u)
            if not sg:
                continue
            if sg < 0:
                u, _, c, rl = describe(spec, frame, -y)
            sm = np.abs(rl).max(1) > 0
            gl = (rl[:, 3] == 0) & sm
            beyond = Counter((*map(int, t[:3]), str(Fr(int(t[3]), u))) for t in rl if t[3])
            hid = spec.root[~sm]
            row = {
                "row": name,
                "source": src,
                "model": [d["name"], d["torsion"], d["lift"]],
                "N": d["N"],
                "neutral vectors": d["neutral vectors"],
                "group": " ".join(f"{a}({k})" for a, k, _ in spec.factors),
                "rank of roots": spec.rank,
                "levels": r["levels"],
                "kY": r["kY"],
                "charge unit": u,
                "roots with Y": {str(k): v for k, v in beyond.items()},
                "roots with colour or weak charge and Y = 0": int(gl.sum()),
                "hidden": " ".join(f"{a}({k})" for a, k, _ in ct.factors(hid)) if len(hid) else "",
                "Tr q": round(float(np.linalg.norm(spec.trace)), 4),
                "Y on Tr q": round(float(spec.n @ spec.q @ y), 5),
                "singlets": sum(v for k, v in c.items() if not any(k)),
                "content": {str(k): v for k, v in sorted(c.items(), reverse=True)},
                "a, b, w": frame.tolist(),
                "Y": (sg * y).tolist(),
                "print": fingerprint(spec, frame, y),
            }
            same = prints.setdefault(row["print"], [name, d["torsion"], d["lift"]])
            row["same as"] = same
            got.append((d["torsion"], d["lift"], *same))
            res.append(row)
            if sum(isinstance(g, tuple) for g in got) == 1:
                print(
                    name,
                    src,
                    d["neutral vectors"],
                    row["group"],
                    "kY",
                    r["kY"],
                    u,
                    "| Y roots",
                    dict(Counter(str(abs(Fr(int(t[3]), u))) for t in rl if t[3])),
                    "| weak or coloured, Y = 0:",
                    int(gl.sum()),
                    "| hidden",
                    row["hidden"],
                    "| singlets",
                    row["singlets"],
                )
        print("    three families at (t, l), first equal:", got, flush=True)
    print("models", len(res), "distinct", len(prints))
    with open(out, "w", encoding="utf8", newline="\n") as f:
        for row in res:
            f.write(json.dumps(row) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
