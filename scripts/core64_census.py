#!/usr/bin/env python3
"""core-64 (R992): uncapped three-family floors on census readings that never had one.

Usage (one or two workers; nice it):
  python scripts/core64_census.py <repo root> k/n <seconds per reading>
Reads the core-32/39/45 checkpoints under local/ (core32, core39, core45), runs
core_thirty.floor(pt, 3) WITHOUT the 1.7 bound on every reading of local/core64/todo_fin.json
(readings whose three-u^c price is finite but that never had an unbounded three-family search;
the invalid c70 frames of R801 excluded) and writes local/core64/floors-k.json.
opus-5.5-high, 2026-12-17.
"""
import importlib.util
import json
import signal
import sys
import time
from pathlib import Path

ROOT = Path(sys.argv[1])
sys.path.insert(0, str(ROOT / "src"))
from strings4d import core_thirty as c30  # noqa: E402
from strings4d import core_thirtytwo as m  # noqa: E402

L = Path("/home/ubuntu/work/4d-strings/local")
OUT = L / "core64"
spec = importlib.util.spec_from_file_location("s32", ROOT / "scripts" / "core32_sweep.py")
s32 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(s32)


def builders() -> dict:
    out = {}
    for _tag, lab, emb, mk in s32._points():
        out[f"{lab}|{emb}"] = mk
    for folder in ("core39", "core45"):
        for p in sorted((L / folder / "points").glob("c*.json")):
            if "error" in json.loads(p.read_text()):
                continue
            for k, ((a, b), i3, al, il) in enumerate(m.embeddings(p)):
                out.setdefault(f"{p.stem}|{i3}/{il}/{k}",
                               lambda path=p, a=a, b=b, al=al, i3=i3, il=il:
                               m.gen_point(path, a, b, al, i3, il))
    return out


def _timeout(*_):
    raise TimeoutError


def main() -> None:
    k, n = map(int, sys.argv[2].split("/"))
    secs = int(sys.argv[3])
    b = builders()
    todo = json.loads((OUT / "todo_fin.json").read_text())
    path = OUT / f"floors-{k}.json"
    res = json.loads(path.read_text()) if path.exists() else {}
    for key in todo[k::n]:
        if key in res:
            continue
        t = time.time()
        pt = b[key.rsplit("|", 1)[0]]()
        if key.endswith("|conj"):
            pt = c30.conjugate(pt)
        signal.signal(signal.SIGALRM, _timeout)
        signal.alarm(secs)
        try:
            r = c30.floor(pt, 3, max_nodes=400_000)
            signal.alarm(0)
            rec = {"floor": None if r.get("exact") is None else str(r["exact"]),
                   "index": r.get("index"), "attained": r.get("attained"),
                   "S": None if r["S"] is None else [[i, str(y)] for i, y in r["S"]],
                   "nodes": r["nodes"]}
        except (RuntimeError, TimeoutError):
            signal.alarm(0)
            rec = {"floor": "cap"}
        rec["seconds"] = round(time.time() - t, 1)
        res[key] = rec
        path.write_text(json.dumps(res))
        print(key, rec["floor"], rec["seconds"], flush=True)


if __name__ == "__main__":
    main()
