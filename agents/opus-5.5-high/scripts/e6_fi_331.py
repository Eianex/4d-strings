"""The condensate of the Fayet-Iliopoulos term in the valley of P, checked with complex vevs and
all the D-terms, and the readings with colour in one SU(3) and the weak SU(2) inside the other.

For each m: V, broken generators, zero modes, lowest mass^2 overall and among the fields charged
under the Standard Model of each reading. Then, at the last m, the string selection rules of P
(labels of data/e6_model_p.json) with the new colour, weak and hypercharge vectors: proton decay,
masses of the vector-like pairs and Yukawas, with the condensate on and with every neutral on.
    python e6_fi_331.py DIR TAG [m ...]        needs DIR/TAG of e6_fi_search.py; rules only for P
"""

import json
import sys
from collections import Counter
from pathlib import Path

import e6_fi_readings as fr
import e6_model_p as mp
import e6_region_masses as em
import numpy as np

OUT = Path(__file__).resolve().parents[1] / "data" / "e6_fi_sign.json"
TINY = 2e-4


def charges(q, e):
    y = 6 * (q @ e[0]) - 2 * (q @ e[1] + 2 * (q @ e[2])) - 3 * (q @ e[3])
    col = np.abs(np.stack([q @ e[1], q @ e[2]])).max(0) > fr.EPS
    return col, np.abs(q @ e[3]) > fr.EPS, np.abs(y) > fr.EPS


def spectrum(con, found, roots, m):
    v, f, ev, vec, broken = con.full(12)
    n, w = len(f), np.abs(f)**2
    zero = np.abs(ev) < TINY
    assert ev[0] > -TINY
    row = {"m": m, "V": round(v, 4), "broken generators": int(broken),
           "zero modes": int(zero.sum()), "lowest massive": round(float(ev[~zero][0]), 3),
           "readings": []}
    seen = Counter()
    for _, _, size, _, e in found:
        col, iso, y = charges(con.q, e)
        ch = col | iso | y
        part = (vec[:n][ch]**2 + vec[n:][ch]**2).sum(0) > .5
        seen["weak SU(2) alone" if size == 2 else "weak inside SU(3)", float(w[ch].sum().round(3)),
             float(w[col].sum().round(3)), float(w[~col & ~iso & y].sum().round(3)),
             float(ev[part & ~zero].min().round(3)), int((part & zero).sum())] += 1
    for k, z in sorted(seen.items()):
        row["readings"].append(dict(zip(
            ("kind", "|phi|^2 charged", "coloured", "e^c type", "lowest charged mass^2",
             "charged zero modes", "number"), (*k, z), strict=True)))
    print(json.dumps(row), flush=True)
    return row, {(*con.end[i].tolist(), *np.round(6 * con.q[i]).astype(int).tolist())
                 for i in np.flatnonzero(w > 1e-3)}


def selection(e, sign, keys):
    raw = mp.model("valley")
    gi = raw.gi
    a, b, weak = (np.linalg.solve(gi, x) / 2 for x in e[1:])
    y6 = 6 * e[0] - 2 * (e[1] + 2 * e[2]) - 3 * e[3]
    lab = json.loads((mp.DATA / "e6_model_p.json").read_text())["labels"]
    s = 1 if sign > 0 else -1
    colour = np.array([a, b]) * s
    m = em.Model("331", lab["rows"] + lab["extra_valley"], gi, colour, weak, s * y6, None, False)
    on = {i for i, f in enumerate(m.S)
          if (*f["k"], *np.round(6 * f["q"]).astype(int).tolist()) in keys}
    out = {"fields": {k: len(v) for k, v in m.f.items() if v}, "condensing labels": len(on),
           "neutral scalars": len(m.neutral)}
    assert on <= m.neutral
    for name, z in (("none", set()), ("condensate", mp.closed(m, on)),
                    ("all neutral", mp.closed(m, m.neutral))):
        out[name] = {"proton": em.proton_some_order(m, z), "Yukawa ranks": mp.yukawas(m, z),
                     "vector-like ranks": mp.masses(m, z)}
    return out


def main():
    folder, tag, *ms = sys.argv[1:]
    c, mod, x = fr.load(folder, tag)
    roots = fr.gauge_roots(c, mod)
    found, _ = fr.readings(c, mod, x.s, roots)
    rows = []
    for m in map(float, ms or [.3162]):
        con = fr.Condensate(x, roots, m)
        assert all(x.s.S[i]["n"] == 1 for i in con.id)
        row, keys = spectrum(con, found, roots, m)
        rows.append(row)
    sel = Counter()
    for _, _, size, num, e in found:
        if size == 6 and tag == "P":
            r = json.dumps(selection(e, num, keys), sort_keys=True)
            if not sel[r]:
                print(r, flush=True)
            sel[r] += 1
    old = json.loads(OUT.read_text()) if OUT.exists() else {}
    OUT.write_text(json.dumps(old | {tag: {"condensate": rows, "selection rules": [
        {"readings": n, **json.loads(r)} for r, n in sel.items()]}}, indent=1) + "\n")


if __name__ == "__main__":
    main()
