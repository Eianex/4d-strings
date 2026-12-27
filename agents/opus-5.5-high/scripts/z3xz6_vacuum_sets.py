"""Best vacuum sets of the three-family A6 models and their checks -> data/z3xz6_yukawas.json
(task z3xz6-yukawas).

Positions count the neutral fields that are even under the parity; the file gives the field numbers
of z3xz6_check_fields.json (A6-0-0) and z3xz6_sib_fields.json (A6-1-2).
Run: PYTHONPATH=SCRIPTS python FILE        (about ten minutes, one process)
"""

import json

import z3xz6_inside as zi
import z3xz6_solve as sv
import z3xz6_vacua as vc
import z3xz6_yukawas as yk

# name: (model, parity, positions, highest degree of W with F = 0 solved)
SETS = {
    "V1": ("A6-1-2", 1, "1 3 4 5 6 7 8 9 10 11 13 16 17 18 19 20 22 23 25 26 28", 12),
    "V2": ("A6-1-2", 1, "0 1 3 4 5 6 7 8 9 10 13 16 17 18 21 22 23 25 26 28", 12),
    "V3": ("A6-1-2", 0, "1 2 4 7 8 9 10 11 12 13 14 15 16 21 24 27 29 30 31 32 34", 8),
    "V4": ("A6-1-2", 0, "2 4 5 6 7 8 9 10 11 12 13 15 16 21 22 24 26 27 28 29 30 31 32 34", 8),
    "V5": ("A6-0-0", 0, "0 2 3 5 6 7 8 9 10 12 15 16 18 19 20 21 23 24 27 28 29", 8),
}


def main():
    out = {"note": __doc__, "models": {}, "sets": {}}
    ids = {}
    for key in ("A6-0-0", "A6-1-2"):
        c, par = vc.parities(key)
        m = c.mo.m
        r = {
            "copies": m.sets(),
            "neutral fields": m.s,
            "parities": {},
            "all neutral fields": zi.summary(m, vc.Monomials(m, 2), 4),
        }
        for w, rec in enumerate(par):
            e = vc.Even(c, rec, 3, 1)
            ids[key, w] = e.ids
            r["parities"][w] = {
                "phases of all fields (Z_4)": e.phase,
                "even neutral fields": e.ids,
                "H_u": e.hu,
                "H_d": e.hd,
                "operators": zi.summary(m, vc.Monomials(m, 3, e.ids), 5),
            }
        out["models"][key] = r
    for name, (key, w, on, deg) in SETS.items():
        on, low, up = [int(i) for i in on.split()], {}, {}
        text = json.dumps(on)
        for kw in sorted({deg, deg + 1}):
            low[kw] = sv.exact(key, w, text, kw)
        up = sv.deep(key, w, text, 12)
        c, par = vc.parities(key)
        e = vc.Even(c, par[w], deg if deg < 9 else 9, 1)
        e.mo = vc.Monomials(e.m, 5, e.ids)
        num = sv.analyse(e, on, 8, 9, 3, 12)
        out["sets"][name] = {
            "model": key,
            "parity": w,
            "fields with vev": [ids[key, w][i] for i in on],
            "[largest residual, least |v|, largest |v|] with W up to degree": low,
            **up,
            "examples, random coefficients (Yukawas over g_st)": num,
        }
        print("==", name, "done", flush=True)
    p = yk.HERE / "z3xz6_yukawas.json"
    p.write_text(
        json.dumps(out, separators=(",", ":"), default=lambda x: x.tolist()) + "\n",
        encoding="utf8",
        newline="\n",
    )
    print(p.stat().st_size)


if __name__ == "__main__":
    main()
