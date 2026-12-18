"""The complete Z6-I census of front-b-25 (R1453) through the exact modular engine (front-b-29).

Author: opus-5.5-high (2026-12-18). Note: notes/front-b-29.md. Issue #606.

Every consistent Z6-I model of the Weyl census of front-b-22 (N(E6^4) and N(D10E7^2), every D_1;
deduplicated by (host, classes); consistent = Gamma even unimodular and preserved, H1, spin
quantisation in sectors 1, 2, 3) is fed to front_a3.Orbifold through front_b25.orbifold, for its
chiral shift cosets, and the family profile per CPT sector pair (0), (1, 5), (2, 4), (3) is
recorded. Cheap first: stage `first` runs the first chiral coset of every model with a per-model
time limit; stage `retry` reruns the models that timed out with a larger limit; stage `all` runs
every chiral coset of every model. Checkpoints in local/front_b29/ (one JSON per model and coset),
summary in tests/data/front_b29_z6i.json. One CPU worker. Several hours in all.

    python scripts/front_b29_z6i_census.py list|first|retry|all|summary [limit_seconds]
"""
from __future__ import annotations

import json
import signal
import sys
import time
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

OUT = Path("/home/ubuntu/work/4d-strings/local/front_b29")
if not OUT.parent.exists():
    OUT = ROOT / "local" / "front_b29"
OUT.mkdir(parents=True, exist_ok=True)
SUMMARY = ROOT / "tests" / "data" / "front_b29_z6i.json"


class Timeout(Exception):
    pass


def _alarm(signum, frame):
    raise Timeout


def models():
    """[(index, lattice, host, classes, d_l, i, d1)] of the consistent Z6-I census models."""
    path = OUT / "models.json"
    if path.exists():
        return json.loads(path.read_text())
    from strings4d import front_b22 as f22
    out = []
    for name in ("E6^4", "D10E7^2"):
        seen = set()
        for h in f22.census(name):
            key = (h.host, h.classes)
            if key in seen:
                continue
            seen.add(key)
            m = f22.hit_model(h)
            if not (m.is_even_unimodular() and m.preserved() and m.g_cubed_even()
                    and all(m.spin_quantised(k) for k in (1, 2, 3))):
                continue
            out.append([len(out), name, h.host, list(h.classes), h.d_l, h.i, h.d1])
            print(len(out), name, h.d1, flush=True)
    path.write_text(json.dumps(out))
    return out


def _hit(entry):
    from strings4d import front_b22 as f22
    _, name, host, classes, *_ = entry
    for h in f22.census(name):
        if h.host == host and list(h.classes) == classes:
            return h
    raise KeyError(entry)


def run_model(entry, which: str, limit: int) -> None:
    from strings4d import front_a3 as fa
    from strings4d import front_b22 as f22
    from strings4d import front_b25 as f
    idx = entry[0]
    m = f22.hit_model(_hit(entry))
    shifts = f.chiral_shifts(m)
    keys = sorted(shifts)
    todo = keys[:1] if which == "first" else keys
    for ci, key in enumerate(todo):
        path = OUT / f"m{idx:03d}_c{keys.index(key):02d}.json"
        if path.exists():
            continue
        t = time.time()
        signal.signal(signal.SIGALRM, _alarm)
        signal.alarm(limit)
        try:
            orb = f.orbifold(m, shifts[key], "Z6-I")
            spec = fa.spectrum(orb)
            prof = f.family_profile(spec)
            gs = f.green_schwarz(orb, spec)
        except Timeout:
            print(idx, ci, "timeout", flush=True)
            (OUT / f"m{idx:03d}_timeout").write_text(str(limit))
            return
        finally:
            signal.alarm(0)
        rec = {"model": idx, "coset": keys.index(key), "n_chiral": len(keys),
               "profile": [[list(k), v] for k, v in sorted(prof.items())],
               "anomaly": [gs[0], None if gs[1] is None else str(gs[1])],
               "seconds": round(time.time() - t, 1)}
        path.write_text(json.dumps(rec))
        print(idx, entry[1], entry[6], keys.index(key), dict(prof), rec["seconds"], flush=True)
    (OUT / f"m{idx:03d}_timeout").unlink(missing_ok=True)


def summary() -> dict:
    ms = models()
    rows = {}
    for p in sorted(OUT.glob("m*_c*.json")):
        r = json.loads(p.read_text())
        rows.setdefault(r["model"], []).append(r)
    out = {"n_models": len(ms), "models": []}
    tally = Counter()
    for e in ms:
        rs = rows.get(e[0], [])
        profs = Counter()
        for r in rs:
            for k, v in r["profile"]:
                profs[tuple(k)] += v
        out["models"].append({"index": e[0], "lattice": e[1], "host": e[2], "classes": e[3],
                              "d_l": e[4], "i": e[5], "d1": e[6],
                              "cosets_done": len(rs), "n_chiral": rs[0]["n_chiral"] if rs else None,
                              "profiles": sorted([list(k), v] for k, v in profs.items()),
                              "anomaly_free": all(r["anomaly"][1] is None for r in rs)})
        for k in {tuple(k) for k in profs}:
            tally[(e[6], k)] += 1
    out["tally"] = sorted([[d1, list(k), n] for (d1, k), n in tally.items()])
    SUMMARY.parent.mkdir(parents=True, exist_ok=True)
    SUMMARY.write_text(json.dumps(out, indent=1))
    return out


def main() -> None:
    stage = sys.argv[1]
    limit = int(sys.argv[2]) if len(sys.argv) > 2 else 600
    ms = models()
    if stage == "list":
        print(len(ms), Counter((e[1], e[6]) for e in ms))
        return
    if stage in ("first", "retry", "all"):
        for e in ms:
            if stage == "retry" and not (OUT / f"m{e[0]:03d}_timeout").exists():
                continue
            if stage == "first" and (OUT / f"m{e[0]:03d}_timeout").exists():
                continue
            run_model(e, "first" if stage != "all" else "all", limit)
    s = summary()
    print(s["tally"])


if __name__ == "__main__":
    main()
