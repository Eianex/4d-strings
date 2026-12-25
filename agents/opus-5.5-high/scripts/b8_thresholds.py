# ruff: noqa: E501
"""One-loop string thresholds of B8CDD4279DA2 (task b8-hidden): closed formula of a2cubed-thresholds, and the direct integral.

Control: content 28 against the published numbers. Constants of the formula: section "closed formula" of data/a2cubed_thresholds.json,
recomputed here from a basis of modular forms (no model). Peak memory above CAP MB stops the programme.
Run: python FILE formula DEFS.json SPEC OUT.json [CAP] | python FILE integral DEFS.json SPEC OUT.json [CAP]     (SPEC as in a2cubed_thresholds.py)
"""

import json
import os
import sys
import threading
import time
from pathlib import Path

import a2cubed_check_models as cm
import a2cubed_thresholds as at
import a2cubed_thresholds_formula as tf
import numpy as np


def guard(cap):
    def look():
        while True:
            if cm.memory() > cap:
                print("STOP: over", cap, "MB", flush=True)
                os._exit(3)
            time.sleep(0.2)

    threading.Thread(target=look, daemon=True).start()


def formula(defs, spec):
    z, w, _ = tf.constants()
    tf.Y0 = float(w @ [-7 / 3, 0, 168, -2 / 3, 0, 0, 0, 20] / 2)
    _, mod, fr = at.load(defs, spec)
    sp = cm.Spectrum(mod)
    names, dirs, lev = at.directions(sp, fr)
    c, _ = tf.table(mod, dirs)
    pred, n, a = tf.report("", spec, c, None, lev / 2, lev, z, w)  # asserts: closed = linear formula, vacuum numbers, chirals against vectors
    b = at.spectrum_b(sp, dirs)
    return {
        "directions": names, "level": lev.round(6).tolist(), "b": b.round(6).tolist(),
        "b of the spectrum - b of the partition function, largest": float(np.abs(b - c[6, 0, 1:]).max()),
        "vectors, chirals": [sum(sp.gauge.values()), sum(sp.chiral.values())],
        "chirals - 3 vectors, partition function": float(c[6, 0, 0] + 6),
        "neutral polar numbers (2/3, 5/6, 1/2, 1/3)": n[[1, 4, 5, 6]].round(6).tolist(),
        "beta": a[:, 7].round(6).tolist(), "Delta/k": (pred / lev).round(8).tolist(),
    }  # fmt: skip


def integral(defs, spec):
    _, mod, fr = at.load(defs, spec)
    sp = cm.Spectrum(mod)
    names, dirs, lev = at.directions(sp, fr)
    n = 3 + names.count("hidden SU(2)")
    return at.analyse(spec, mod, sp, names[:n], dirs[:n], lev[:n], fine=False)


def main(what, defs, spec, out, cap="190"):
    guard(float(cap))
    at.BATCH = 4
    t = time.time()
    r = {"formula": formula, "integral": integral}[what](defs, spec)
    r["seconds, MB"] = [round(time.time() - t), round(cm.memory())]
    p = Path(out)
    old = json.loads(p.read_text(encoding="utf8")) if p.exists() else {}
    old[f"{what} {Path(defs).stem} {spec}"] = r
    p.write_text(json.dumps(old, indent=1) + "\n", encoding="utf8", newline="\n")
    for i, nm in enumerate(r["directions"][:8]):
        print(nm, r["level"][i], r["b"][i], r["Delta/k"][i])
    print({k: v for k, v in r.items() if k not in ("directions", "level", "b", "Delta/k", "beta")})


if __name__ == "__main__":
    main(*sys.argv[1:])
