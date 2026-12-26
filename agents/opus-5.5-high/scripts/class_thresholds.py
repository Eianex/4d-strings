# ruff: noqa: E501
"""One-loop string thresholds of ANY content of the class Z6-I x Z3 with right part A2^3 (task 551d-thresholds).

One function for the class. Input: a definitions file in the format of data/a2cubed_wide.json or data/a2cubed_definitions.json
(lattice cases, and per model "432 h", "432 s", "432 frame a, b, w, F", "engine (order of planes, torsion)") and the content, given
either by its key (551D40AD725A) or as ROW:ORDER:TORSION:LIFT. Output: for colour, weak, hypercharge and one root of every other simple
factor: level k, b, beta, Delta/k. Nothing is rederived here: the partition function is a2cubed_thresholds.Partition, the closed formula
a2cubed_thresholds_formula (R6671), the directions alist_thresholds.directions, the integral z3xz6_thresholds.integrate.

    from class_thresholds import thresholds
    r = thresholds("../data/a2cubed_wide.json", "551D40AD725A")              # closed formula, about 1 minute, 90 MB
    r = thresholds("../data/a2cubed_wide.json", "551D40AD725A", "integral")  # direct integral over the fundamental domain
    r["Delta/k"][:3]                                                         # colour, weak, hypercharge (k = 2, 2, 10/3)

Conventions: 1/alpha_a(mu) = k_a x + (b_a / 2 pi) ln(M_s / mu) + Delta_a / 4 pi, x = 1/alpha of the string, M_s = 5.27e17 GeV sqrt(4 pi / x);
Delta_a = int_F d^2 tau / tau_2 (B_a - b_a), B_a = -2 str r0^2 (Q_a^2 - k_a / (8 pi tau_2)); k = 2 t^2, hypercharge with Q = T_3 + Y (k = 10/3).
The point is the orbifold point without field vevs. Stops itself above CAP MB of private bytes.
Run: python FILE formula|integral DEFS.json KEY_OR_SPEC OUT.json [CAP]
"""

import ctypes
import json
import os
import sys
import tempfile
import threading
import time
from pathlib import Path

import a2cubed_thresholds as at
import alist_thresholds as al
import b8_thresholds as b8


class Mem(ctypes.Structure):
    _fields_ = [("cb", ctypes.c_ulong), ("faults", ctypes.c_ulong), *((k, ctypes.c_size_t) for k in ("peak", "ws", "a", "b", "c", "d", "pagefile", "peakpage", "private"))]


def private_mb():
    if os.name != "nt":
        import resource

        return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
    m = Mem()
    m.cb = ctypes.sizeof(m)
    k = ctypes.windll.kernel32
    k.GetCurrentProcess.restype = ctypes.c_void_p
    ctypes.windll.psapi.GetProcessMemoryInfo(ctypes.c_void_p(k.GetCurrentProcess()), ctypes.byref(m), m.cb)
    return m.private / 2**20


PEAK = [0.0]


def guard(cap):
    def look():
        while True:
            PEAK[0] = max(PEAK[0], private_mb())
            if PEAK[0] > cap:
                print("MEMORY STOP:", round(PEAK[0]), "MB private", flush=True)
                os._exit(3)
            time.sleep(0.2)

    threading.Thread(target=look, daemon=True).start()


def one_model(defs, key, cases=None):
    """(definitions file, ROW:ORDER:TORSION:LIFT) of a content given by its key, or by the spec itself.
    data/a2cubed_wide.json lists its lattice cases without the entry "432 chi" that the loader reads: then the same cases are taken
    from `cases` (default: a2cubed_definitions.json next to it; blocks, code, perm and sign are asserted equal) and a one-model file is written."""
    if ":" in key:
        return defs, key
    with open(defs, encoding="utf8") as fo:
        d = json.load(fo)
    rows = next(v for v in d.values() if isinstance(v, list) and len(v) > 20)
    hit = [(i, m) for i, m in enumerate(rows) if m.get("key") == key]
    assert len(hit) == 1, f"{key}: {len(hit)} rows"
    row, m = hit[0]
    o, t = m["engine (order of planes, torsion)"]
    case = d["cases"][str(m["case"])]
    if "432 chi" in case:
        return defs, f"{row}:{o}:{t}:0"
    with open(cases or Path(defs).with_name("a2cubed_definitions.json"), encoding="utf8") as fo:
        full = json.load(fo)["cases"]
    assert all(full[str(m["case"])][k] == case[k] for k in ("blocks", "code", "perm", "sign")), "the two files disagree on the lattice"
    tmp = Path(tempfile.gettempdir()) / f"class_thresholds_{key}.json"
    tmp.write_text(json.dumps({"cases": full, "models": [m] * 21}), encoding="utf8")
    return str(tmp), f"0:{o}:{t}:0"


def thresholds(defs, key, what="formula", cases=None):
    """Dictionary with directions, level, b, Delta/k (and the internal controls) of one content. what: formula or integral."""
    at.directions = al.directions
    at.BATCH = 4
    path, spec = one_model(defs, key, cases)
    r = {"formula": b8.formula, "integral": b8.integral}[what](path, spec)
    return {"content": key, "planes order : torsion": spec.split(":", 1)[1].rsplit(":", 1)[0] if ":" not in key else key, **r}


def main(what, defs, key, out, cap="190"):
    guard(float(cap))
    t = time.time()
    r = thresholds(defs, key, what)
    r["seconds, MB private"] = [round(time.time() - t), round(PEAK[0])]
    p = Path(out)
    old = json.loads(p.read_text(encoding="utf8")) if p.exists() else {}
    old[f"{what} {key}"] = r
    p.write_text(json.dumps(old, indent=1) + "\n", encoding="utf8", newline="\n")
    for i, nm in enumerate(r["directions"]):
        print(nm, r["level"][i], r["b"][i], r["Delta/k"][i])
    print({k: v for k, v in r.items() if k not in ("directions", "level", "b", "Delta/k", "beta", "b by family", "Delta/k by family")}, flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
