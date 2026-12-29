# ruff: noqa: E501
r"""Stores data/m1_joint.json from the outputs of m1_joint_classes.py and m1_joint_moduli.py, and tests it from the stored numbers alone (task m1-joint).
Run: python FILE store DIRECTORY        python FILE test (a few seconds, needs no other file)
"""

import json
import sys
from pathlib import Path

import a2cubed_28_joint as jt
import numpy as np

OUT = Path(__file__).resolve().parents[1] / "data" / "m1_joint.json"


def short(z):
    if isinstance(z, dict):
        return {k: short(v) for k, v in z.items()}
    if isinstance(z, list):
        return [short(v) for v in z]
    return float(f"{z:.12g}") if isinstance(z, float) else z


def store(folder):
    rd = lambda n: json.loads((Path(folder) / n).read_text())  # noqa: E731
    cl = [{k: v for k, v in z.items() if k != "names"} | {"names": " ".join(z["names"])} for z in rd("cl_parts.json")]
    d = {"model": "551D40AD725A (M1)", "80 parts, classes": cl, "sets of R8031, classes": rd("cl_old.json")[:2], "35-vev set, flat directions": rd("tan.json"), "35-vev set, descents": rd("down.json"), "35-vev set, common octet and triplet factor free": rd("oct.json"), "35-vev set, reserved checks at the ends": rd("res.json")}
    OUT.write_text(json.dumps(short(d)) + "\n")
    print(OUT.stat().st_size)


def test():
    d, fo = json.loads(OUT.read_text()), jt.Forces()
    cl = [z["higgs"][0] | {"row": z} for z in d["80 parts, classes"]]
    assert len(cl) == 80 and all(z["row"]["ranks by classes"] == z["ranks (u, d, e)"] for z in cl)
    good = [z for z in cl if z["seesaw rank"] >= 2 and not max(z["N without partner"])]
    mix = [z for z in cl if z["classes of the three light Q"] < 3]
    total = [sum(z["ranks (u, d, e)"]) + z["neutrino rank"] for z in cl]
    print("parts with two seesaw masses and no N left over:", len(good), "| with some quark mixing:", len(mix), "| both:", len([z for z in good if z in mix]), "| largest sum of the four ranks:", max(total))
    print("sets of R8031:", [(z["key"], z["higgs"][0]["ranks (u, d, e)"], z["higgs"][0]["seesaw rank"], z["higgs"][0]["N without partner"], z["higgs"][0]["classes of the three light Q"]) for z in d["sets of R8031, classes"]])
    worst = 0.0
    for r in d["35-vev set, descents"]:                                 # forces from the stored masses
        e = r["end"]
        f = fo.f0 - sum(fo.shift("T" if k == "W" else k, np.log(np.maximum(np.array(v) * jt.MS, 1e3))) for k, v in e["masses"].items())
        j = int(np.abs(jt.FMS / e["m_S"] - 1).argmin())
        worst = max(worst, abs(np.abs(f[:, j]).max(1).min() - e["miss"]))
        assert e["m_S"] >= min(6e11, e["m_S asked by the proton"])
    for r in d["35-vev set, flat directions"]:
        s = np.linalg.svd(np.array(r["d(ln J1, ln J2) along unit flat directions"]), compute_uv=False)
        assert r["real flat directions"] == 4 and s[1] > 0.02
    for t in ("forces alone", "all, largest coupling", "all, flavour factor"):
        m = [r["end"]["miss"] for r in d["35-vev set, descents"] if r["asked"] == t]
        print(t, len(m), "miss from", round(min(m), 2), "to", round(max(m), 2), "| at most 0.5:", sum(x <= 0.5 for x in m))
    for t in ("m_S free", "proton, flavour factor", "proton, largest coupling"):
        q = [r["end"] for r in d["35-vev set, common octet and triplet factor free"] if r["asked"] == t]
        o = [r["masses"]["8"][0] * jt.MS * np.exp(r["ln S"]) for r in q]
        print("octet free,", t, len(q), "miss from", round(min(r["miss"] for r in q), 2), "to", round(max(r["miss"] for r in q), 2), f"octet {min(o):.1e} to {max(o):.1e} GeV, m_S {min(r['m_S'] for r in q):.1e} to {max(r['m_S'] for r in q):.1e}")
    v = [[r[k] for k in ("V_us", "V_cb", "V_ub")] for r in d["35-vev set, reserved checks at the ends"]]
    print("forces recomputed within", worst, "| mixing", np.abs(np.array(v) - [1, 0, 0]).max(), "away from (1, 0, 0)")
    assert worst < 1e-6 and len(good) == 15


if __name__ == "__main__":
    {"store": store, "test": test}[sys.argv[1]](*sys.argv[2:])
