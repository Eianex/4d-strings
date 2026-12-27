# ruff: noqa: E501
r"""One line per content of the 19 that keep the light spectrum (task relations-4, part 3): forces, families and count of equations together.

Run: python FILE FORCES.json ORDER.json COUNT.json LIGHT.json JOINT_FORCES.jsonl JOINT_ALL.jsonl OUT.json
"""

import json
import sys

NAME = {"3D9BBDB6B447": "M15", "B5D572C08D8E": "M16", "E62FC0CF2572": "M5"}


def main(forces, order, count, light_, jf, ja, out):
    li = json.load(open(light_))
    jf, ja = ({z["key"]: z for z in map(json.loads, open(x))} for x in (jf, ja))
    f, o, c = (json.load(open(x)) for x in (forces, order, count))
    res = []
    for key, light in {(z["key"], json.dumps(z["light"], sort_keys=True)): 0 for z in o}:
        ff = next(z for z in f if z["key"] == key and json.dumps(z["light"], sort_keys=True) == light)["masses above m_S, 1/alpha above 4"]
        oo = min((z for z in o if z["key"] == key and json.dumps(z["light"], sort_keys=True) == light and z["choice"] == "class 0"), key=lambda z: z["least error"])
        cc = max((z for z in c if z["key"] == key and json.dumps(z["from K"], sort_keys=True) == light and z["set"] == "every class-0 field"), key=lambda z: z["unknowns - equations"])
        dd = next(z for z in li if z["key"] == key and json.dumps(z["from K"], sort_keys=True) == light)["heavy d pairs, those that couple to baryon and lepton number"]
        a, b = jf.get(key, {}), ja.get(key, {})
        res.append({"key": key, "label": NAME.get(key), "pair from K": json.loads(light), "forces, masses free": ff["least error"], "forces, one size eps per vev": oo["least error"], "eps": oo["eps"], "degree of the Yukawas": oo["degrees of the Yukawas"], "degree of the masses": oo["degrees of the masses"],
                    "heavy d pairs (all, dangerous): characters": dd, "forces with D = 0, best point": a.get("forces", [None])[0], "with families and F balanced too": b and {"forces": b["forces"][0], "goal": b["goal"], "-log Yukawas": b["-log Yukawas"], "F out of balance": b["F out of balance by more than DELTA"]},
                    "class-0 fields": cc["vevs"], "unknowns": cc["unknowns"], "equations at every degree": cc["equations"], "unknowns - equations": cc["unknowns - equations"], "last F starts at degree": max(cc["first degree of each F"].values())})
    res.sort(key=lambda z: (z["forces, masses free"] > 0.5, z["forces, one size eps per vev"]))
    json.dump(res, open(out, "w"), indent=0)
    for z in res:
        print(z["key"], z["label"], z["pair from K"], z["forces, masses free"], z["forces with D = 0, best point"], z["with families and F balanced too"], z["heavy d pairs (all, dangerous): characters"], z["degree of the Yukawas"], z["unknowns"], z["equations at every degree"], z["unknowns - equations"], z["last F starts at degree"])


if __name__ == "__main__":
    main(*sys.argv[1:])
