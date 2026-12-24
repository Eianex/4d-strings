"""Exact cubic couplings and torus moduli of A8 (torsion 2, lift 1), task a8-vacua: the program of
z3xz6_couplings.py on another model. Output data/a8_couplings.json.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE
"""

import a8_model
import z3xz6_couplings as cp


class A8(cp.Couplings):
    def __init__(self, torsion=2, lift=1):
        super().__init__(torsion, lift, "A8")


def main():
    cp.Couplings, base = A8, cp.Couplings
    cp.NAMES |= {(0, 1, 0, 1): "f3bar", (1, 0, 1, 2): "q", (0, 1, 1, -2): "qbar"}
    r, _ = cp.table(2, 1)
    out = {"model": a8_model.KEY, "table": r, "controls": cp.controls(2, 1), "vevs": cp.vevs(2, 1)}
    cp.Couplings = base
    for x in r["couplings [role, multiplets, sectors, |C|]"]:
        if x[0] in cp.ROLE.values() or "W3" in x[0]:
            print(x)
    print(cp.dump({k: v for k, v in r.items() if "couplings [" not in k}, indent=1))
    print(cp.dump(out["controls"], indent=1), cp.dump(out["vevs"], indent=1))
    p = cp.z.HERE / "data/a8_couplings.json"
    p.write_text(cp.dump(out, separators=(",", ":")) + "\n", encoding="utf8")


if __name__ == "__main__":
    main()
