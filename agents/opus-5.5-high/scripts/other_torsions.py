# ruff: noqa: E501
"""The other discrete torsions of the a2cubed definitions through the filters of a2cubed-filters-91 (task other-torsions).

Definitions: the 78 contents of a2cubed_definitions.json, the 91 of a2cubed_wide.json that pass its filters, the models of wide2.json (local-wide-2).
A model is NAME:ORDER:TORSION (engine of a2cubed-check); the published one keeps its bare NAME. The process stops itself above 200 MB.
Run: python FILE defs WIDE2.json[,WIDE2.json] DEFS.json      one definition file for all, format of a2cubed_definitions.json
     python FILE orient DEFS.json OUT.jsonl                  published models whose Q changes orientation with the corrected Case
     python FILE spectra DEFS.json OUT.jsonl                 exact spectrum of every other torsion, tests of a2cubed_check_all.py
     python FILE run DEFS.json OUT.json NAME,..|@SPECTRA     the unchanged entry() of a2cubed_filters_all.py on these models
     python FILE hexality DEFS.json OUT.jsonl NAME,..|@SPECTRA  the unchanged content() of a2cubed_hexality_scan.py (order 6, parity x triality)
"""

import json
import os
import sys
import threading
import time
from collections import Counter
from pathlib import Path

import a2cubed_51_neutrinos_models as mo
import a2cubed_51_neutrinos_scan as sc
import a2cubed_check_all as ca
import a2cubed_check_models as cm
import a2cubed_filters_all as fa
import a2cubed_filters_second as se
import numpy as np

DATA = se.DATA


def free():
    """Free memory of the machine in GB (Windows; elsewhere no limit)."""
    import ctypes
    if not hasattr(ctypes, "windll"):
        return 99.0

    class Info(ctypes.Structure):
        _fields_ = [("n", ctypes.c_uint32), ("load", ctypes.c_uint32), *((x, ctypes.c_uint64) for x in "abcdefg")]
    i = Info()
    i.n = ctypes.sizeof(i)
    ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(i))
    return i.b / 2**30


def guard(top=200):
    def look():
        while True:
            if cm.memory() > top:
                print("stopped above", top, "MB", flush=True)
                os._exit(3)
            time.sleep(0.3)
    threading.Thread(target=look, daemon=True).start()


def wait(low=1.2):
    while free() < low:
        time.sleep(20)


def defs(wide2, out):
    a = json.loads((DATA / "a2cubed_definitions.json").read_text(encoding="utf8"))
    b = json.loads((DATA / "a2cubed_wide.json").read_text(encoding="utf8"))
    old = next(v for v in a.values() if isinstance(v, list) and len(v) > 20)
    pub = {r["row"]: next(m for m in r["models"] if m["difference with the author's index, all charges"] == 0) for r in map(json.loads, open(DATA / "a2cubed_check.jsonl", encoding="utf8"))}
    keep = ("case", "432 h", "432 s", "432 frame a, b, w, F")
    cases = {k: v | {"432 chi": [0] * 22} for k, v in b["cases"].items()}
    for k, v in a["cases"].items():
        assert k not in cases or all(v[x] == cases[k][x] for x in ("blocks", "code", "perm", "sign"))
        cases.setdefault(k, v)
    ms = [{"key": str(i), "list": "78", "order": pub[i]["order"], "torsion": pub[i]["torsion"]} | {k: m[k] for k in keep} for i, m in enumerate(old)]
    ms += [{"key": m["key"], "list": "91", "order": m["engine (order of planes, torsion)"][0], "torsion": m["engine (order of planes, torsion)"][1]} | {k: m[k] for k in keep}
           for m in b["models"] if all(m["passes [P<=18, F3, F4, F5]"])]
    for f in wide2.split(","):
        ms += [{"key": m["key"], "list": "wide2", "order": m["order"], "torsion": m["torsion"]} | {k: m[k] for k in keep} for m in json.loads(Path(f).read_text(encoding="utf8"))["models"] if m["key"] not in {x["key"] for x in ms}]
    Path(out).write_text(json.dumps({"cases": cases, "models": ms}), encoding="utf8")
    print(Counter(m["list"] for m in ms))


class Models:
    def __init__(self, path):
        self.path = path
        self.ms = json.loads(Path(path).read_text(encoding="utf8"))["models"]
        self.at = {m["key"]: i for i, m in enumerate(self.ms)}
        mo.DEFS = path

    def parse(self, name):
        k, *z = name.split(":")
        m = self.ms[self.at[k]]
        return self.at[k], *(map(int, z) if z else (m["order"], m["torsion"]))

    def case(self, name):
        return sc.Case(*self.parse(name)), None

    def others(self):
        """The other two torsions, order of planes as published; at the end the five of a2cubed-rank with the other order."""
        out = [f"{m['key']}:{m['order']}:{t}" for m in self.ms for t in range(3) if t != m["torsion"]]
        return [*out, "0:0:0", "0:0:2", "70:0:0", "71:1:1", "72:1:0"]


def lines(out):
    return [json.loads(x) for x in open(out, encoding="utf8")] if Path(out).exists() else []


def add(out, r):
    with open(out, "a", encoding="utf8", newline="\n") as h:
        h.write(json.dumps(r, separators=(",", ":"), default=lambda x: x.item()) + "\n")


def orient(d, out):
    done = {r["key"] for r in lines(out)}
    for m in d.ms:
        if m["key"] in done:
            continue
        wait()
        c = d.case(m["key"])[0]
        n = [sum(tuple(c.m.sm[i]) == t for i in c.top.values()) for t in ((0, 1, 1, 1), (1, 0, 1, -1))]
        r = {"key": m["key"], "Q, conjugate as stored": n, "changes": (n[0] >= 3) != (n[0] > n[1])}
        add(out, r)
        if r["changes"]:
            print(r, f"{cm.memory():.0f} MB", flush=True)


def spectra(d, out):
    done = {r["key"] for r in lines(out)}
    for name in d.others():
        if name in done:
            continue
        wait()
        i, o, t = d.parse(name)
        _, _, mod, fr = next(cm.models(d.path, i, (o,), (t,), (0,)))
        sp = cm.Spectrum(mod)
        net = cm.net(cm.content(sp, fr))
        r = {"key": name, "list": d.ms[i]["list"], "N": str(sp.susy), "net": {cm.FAM.get(k, str(k)): v for k, v in net.items()}, "three": {cm.FAM.get(k) for k in net} == set("QudLe") and set(net.values()) in ({3}, {-3})}
        if r["three"]:
            z = cm.report(sp, fr)
            ca.tests(z, cm.lattice_argument(mod.lat, mod.chi, mod.W[0][:22], mod.W[1][:22], fr[3]))
            r |= {"passes": z["passes"], "Standard Model a factor": z["Standard Model a factor of the group"], "tachyons": z["tachyons"], "content": z["content"], "report": z}
        add(out, r)
        if r["three"]:
            print(name, "passes", r["passes"], r["net"], f"{cm.memory():.0f} MB", flush=True)


def run(d, out, which):
    if which[0] == "@":
        which = ",".join(r["key"] for r in lines(which[1:]) if r["three"] and r["passes"])
    se.case = d.case
    fa.characters.__defaults__ = (1 << 13,)
    p = Path(out)
    res = json.loads(p.read_text()) if p.exists() else {}
    for k in which.split(","):
        if k in res:
            continue
        wait()
        r = res[k] = fa.entry(k)
        v = fa.verdict(r)
        print(k, r["seconds"], "s", f"{cm.memory():.0f} MB", r["forces"]["P"], {a: {b: z["characters"] for b, z in s.items()} for a, s in r["symmetries"].items()}, "a" * v["a"] + "b" * v["b"], flush=True)
        p.write_text("{" + ",\n".join(json.dumps(a) + ":" + json.dumps(b, default=lambda x: x.item(), separators=(",", ":")) for a, b in res.items()) + "}\n")


def hexality(d, out, which):
    import a2cubed_hexality_scan as hs
    if which[0] == "@":
        which = ",".join(r["key"] for r in lines(which[1:]) if r["three"] and r["passes"])
    fac = {r["key"]: r["Standard Model a factor"] for r in lines("spectra.jsonl")} if Path("spectra.jsonl").exists() else {}
    done = {r["key"] for r in lines(out)}
    for name in which.split(","):
        if name in done:
            continue
        wait()
        i, o, t = d.parse(name)
        try:
            r = {"key": name, **hs.content(i, {i: (o, t, fac.get(name))}, d.path)}
        except (AssertionError, StopIteration, KeyError, ValueError) as e:
            print(name, "ERROR", repr(e), flush=True)
            continue
        print(name, r["MB"], "MB", r["seconds"], "s", r["characters"], *(f"| {k}: {r[k]['order 3 alone']} products {r[k]['products']} good {r[k]['good charges']} D {r[k]['D']}" for k in ("hexality", "R")), flush=True)
        add(out, r)


if __name__ == "__main__":
    guard()
    if sys.argv[1] == "defs":
        defs(*sys.argv[2:])
    else:
        assert np.__version__
        {"orient": orient, "spectra": spectra, "run": run, "hexality": hexality}[sys.argv[1]](Models(sys.argv[2]), *sys.argv[3:])
