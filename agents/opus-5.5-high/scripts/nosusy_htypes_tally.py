# ruff: noqa: E501
r"""Tallies quoted in reports/nosusy-htypes.md that were first made with one-off scripts: strings left by each filter, the same by type of h, factors that can turn on, one-loop energy of
(3, 23, 23, 3, 3) and (23, 23, 23, 3, 18).  Written while integrating (integration 43); it only reads the outputs of the programs of section 11 and calls the engine again for the factors.

Run: python FILE stages LIST FLAT SCAN FILTER THREE VACUUM OUT.json     (seconds; the outputs of nosusy_e6_list, nosusy_htypes_flat, nosusy_confine_scan, _filter, nosusy_htypes_three, _vacuum)
     python FILE factors LIST FLAT SCAN FILTER THREE VACUUM OUT.json    (about 20 minutes: slopes of all the strings with the Standard Model group)
     python FILE energy OUT.json                                       (a minute or two)
"""
import json
import sys
from pathlib import Path

import numpy as np
from nosusy_e6_engine import Left, states

DATA = Path(__file__).parents[1] / "data"
GOOD = {tuple(x["V"]) for x in json.loads((DATA / "nosusy_e6_good.json").read_text())}      # the whole-charge strings that allow the masses (R9207)
AB = (3, 23, 23, 3, 3), (23, 23, 23, 3, 18)
ONLY = {"A1.A1.D5.D5.D5": "(D5, D5, D5; 1 1)", "A1.A1.D5.E6.E6": "(-, -, D5; 1 1)"}


def rising(x):
    return x is None or x >= 0


def sets(paths):
    r = [json.loads(Path(p).read_text()) for p in paths]
    sm = {tuple(v) for v in r[0]["sm"]}
    flat, scan, three, vac = ({tuple(o["V"]): o for o in x} for x in (r[1], r[2], r[4], r[5]))
    one = {v for v, o in flat.items() if o["sm"]}
    four = {v for v in one if rising(flat[v]["all"])}
    upto3 = {v for v in one if v in four or (v in three and rising(three[v]["three"]))}
    f = [x for x in r[3] if x["masses"]]
    return {"sm": sm, "classes": {"one class": one, "up to three classes": upto3, "four classes": four}, "scan": scan,
            "families": {v for v, o in scan.items() if any((e["fractional"] == 0 and not e["H"]) or (e["H"] and not e["chiral SMxH"]) for s in o["sm"] for e in s["sol"])},
            "index": {v for v, o in scan.items() if any(s["nQ"] == 3 for s in o["sm"])},
            "masses": {tuple(x["V"]) for x in f}, "complete": {tuple(x["V"]) for x in f if x["extra"] == 0 and x["gap"][0] < 99}, "forces": {tuple(x["V"]) for x in f if x["gap"][0] < .4},
            "unbroken": {v for v, o in vac.items() if any(s["SM unbroken"] for s in o["sols"])}}


def stages(S, names=("index", "families", "masses", "complete", "forces")):
    out = {"strings with the Standard Model group": len(S["sm"])}
    for n, s in S["classes"].items():
        out[n] = {"strings": len(s)} | {k: len(s & S[k]) for k in names} | {"whole charges, masses allowed": len(s & GOOD)}
    s = S["classes"]
    out["four classes"]["Standard Model unbroken"] = sorted(s["four classes"] & S["unbroken"])
    out["up to three classes"]["which pass the forces"] = sorted(s["up to three classes"] & S["forces"])
    return out


def factors(S):
    from nosusy_htypes_classes import Vectors, slopes
    L, act, types = Left("E6E6E6A2A2"), {}, {}
    for n, v in enumerate(sorted(S["sm"])):
        if n % 1000 == 0:
            print(n, len(act), flush=True)
        if states(L, v, ("tachyon",))["tachyon"]:
            continue
        X = Vectors(L, v)
        if (X.get(0, 1, 0.)[1] == 0).any():                              # h is (-1)^F alone: supersymmetry
            continue
        try:
            r, t = slopes(L, v, X=X)
        except ValueError:
            continue
        act[v] = [x[3] < 0 for x in r if x[2]]
        types[v] = t[0]
    out = {"strings without tachyon or supersymmetry": len(act)}
    for k, s in (("list", set(act)), ("whole charges, masses allowed", GOOD & set(act))):
        a = [act[v] for v in s]
        out[k] = {"strings": len(s), "active factors": round(float(np.mean([len(x) for x in a])), 2), "share negative": round(float(np.mean(np.concatenate([np.array(x, float) for x in a if x]))), 3)}
    for t, name in ONLY.items():
        b = {v for v in types if types[v][1] == t and types[v][3] == 0}
        s = S["classes"]
        out[name] = {"strings": len(b)} | {n: [len(b & x), len(b & x & S["families"])] for n, x in s.items()}
    out["what the pairs mean"] = "[strings, of them with families]"
    return out


def energy():
    import nosusy_z3_masses as nm
    from nosusy_e6_masses import M6
    from nosusy_htypes_fine import TOP, nodes
    L, out = Left("E6E6E6A2A2"), {}
    nd, _ = nodes(ny=8, nx=8, nl=6)
    o, w = np.zeros((1, 33)), np.zeros((1, 1, 13))
    for V in AB:
        M = M6(L, V)
        n = M.massless()["n"]
        z = np.array([(nm.lam(M, o, w, complex(x, y)) * nm.etas(complex(x, y)))[0].real for x, y, _ in nd])
        i = np.array([k[2] for k in nd]) @ z + n / 2 / TOP**2            # above TOP only the massless states
        out[str(V)] = {"N": n, "V / M_s^4": round(float(-i / 2 / (2 * np.pi)**4), 5)}
        print(V, out[str(V)], flush=True)
    return out


if __name__ == "__main__":
    what, dest = sys.argv[1], Path(sys.argv[-1])
    r = energy() if what == "energy" else {"stages": stages, "factors": factors}[what](sets(sys.argv[2:-1]))
    old = json.loads(dest.read_text()) if dest.exists() else {}
    dest.write_text(json.dumps(old | {what: r}, indent=1) + "\n")
    print(json.dumps(r, indent=1)[:4000])
