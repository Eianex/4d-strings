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

    python scripts/front_b29_z6i_census.py list|first|retry|all|cheap|summary [limit_seconds]

Stage `cheap` runs every chiral coset of every model with the fast theta^2 counter
(front_b29.z6i_coset_nets); the summary cross-checks it against the engine on the engine's coset.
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


def _first_chiral(m) -> dict:
    from strings4d import z6ii_chirality as zc
    for key, a in zc.shift_cosets(m).items():
        ch = zc.g_sector_charges(m, a)
        st = set(ch)
        if any(tuple(-t for t in c) not in st for c in ch):
            return {key: a}
    return {}


def run_model(entry, which: str, limit: int) -> None:
    from strings4d import front_a3 as fa
    from strings4d import front_b22 as f22
    from strings4d import front_b25 as f
    idx = entry[0]
    if which == "first" and (list(OUT.glob(f"m{idx:03d}_c*.json"))
                             or (OUT / f"m{idx:03d}_first.json").exists()):
        return
    signal.signal(signal.SIGALRM, _alarm)
    signal.alarm(limit)
    try:
        m = f22.hit_model(_hit(entry))
        if which == "first":              # the first chiral coset in shift_cosets order
            shifts = _first_chiral(m)
        else:
            shifts = f.chiral_shifts(m)
    except Timeout:
        print(idx, "timeout (cosets)", flush=True)
        (OUT / f"m{idx:03d}_timeout").write_text(str(limit))
        return
    finally:
        signal.alarm(0)
    keys = sorted(shifts)
    todo = keys[:1] if which == "first" else keys
    if not keys:
        (OUT / f"m{idx:03d}_first.json").write_text(json.dumps(
            {"model": idx, "coset": None, "n_chiral": 0, "profile": [], "anomaly": [True, None],
             "seconds": 0}))
    for ci, key in enumerate(todo):
        path = OUT / (f"m{idx:03d}_first.json" if which == "first"
                      else f"m{idx:03d}_c{keys.index(key):02d}.json")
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
        rec = {"model": idx, "coset": keys.index(key),
               "n_chiral": len(keys) if which != "first" else None,
               "profile": [[list(k), v] for k, v in sorted(prof.items())],
               "anomaly": [gs[0], None if gs[1] is None else str(gs[1])],
               "seconds": round(time.time() - t, 1)}
        path.write_text(json.dumps(rec))
        print(idx, entry[1], entry[6], keys.index(key), dict(prof), rec["seconds"], flush=True)
    (OUT / f"m{idx:03d}_timeout").unlink(missing_ok=True)


def run_cheap(entry) -> None:
    """Every chiral coset by the fast theta^2 counter (front_b29.z6i_coset_nets)."""
    from strings4d import front_b22 as f22
    from strings4d import front_b29 as f29
    idx = entry[0]
    path = OUT / f"m{idx:03d}_cheap.json"
    if path.exists():
        return
    t = time.time()
    m = f22.hit_model(_hit(entry))
    rows = f29.z6i_coset_nets(m)
    keys = [k for k, _ in rows]
    srt = sorted(keys)
    rec = {"model": idx, "n_chiral": len(rows),
           "first_iter": 0 if rows else None,
           "first_sorted": keys.index(srt[0]) if rows else None,
           "nets": [[[str(x) for x in k], {str(a): b for a, b in c.items()}] for k, c in rows],
           "seconds": round(time.time() - t, 1)}
    path.write_text(json.dumps(rec))
    tally = Counter(tuple(sorted(c.items())) for _, c in rows)
    print(idx, entry[1], entry[6], len(rows), dict(tally), rec["seconds"], flush=True)


def summary() -> dict:
    """Per model: the engine profile on one coset, the fast counter on every chiral coset, and
    their agreement on the engine's coset. Tallies by D_1."""
    ms = models()
    eng: dict = {}
    for p in sorted(OUT.glob("m*_c00.json")):            # first stage, sorted-first coset
        r = json.loads(p.read_text())
        eng[r["model"]] = ("sorted", r)
    for p in sorted(OUT.glob("m*_first.json")):          # first stage, iteration-first coset
        r = json.loads(p.read_text())
        eng.setdefault(r["model"], ("iter", r))
    out = {"n_models": len(ms), "models": []}
    tally, agree, disagree = Counter(), 0, []
    for e in ms:
        idx = e[0]
        row = {"index": idx, "lattice": e[1], "host": e[2], "classes": e[3], "d_l": e[4],
               "i": e[5], "d1": e[6]}
        if idx in eng:
            kind, r = eng[idx]
            row["engine_profile"] = r["profile"]
            row["engine_anomaly"] = r["anomaly"]
        cp = OUT / f"m{idx:03d}_cheap.json"
        if cp.exists():
            c = json.loads(cp.read_text())
            row["n_chiral"] = c["n_chiral"]
            nets = Counter()
            for _, cc in c["nets"]:
                for v in cc:
                    nets[int(v)] += 1
            row["coset_nets"] = sorted(nets.items())            # net value: number of cosets
            for v in nets:
                tally[(e[6], v)] += nets[v]
            if idx in eng and c["nets"]:
                kind, r = eng[idx]
                ci = c["first_iter"] if kind == "iter" else c["first_sorted"]
                cheap = {int(a): b for a, b in c["nets"][ci][1].items()}
                engine = {}
                for k, v in r["profile"]:
                    engine[k[-1]] = engine.get(k[-1], 0) + v
                if cheap == engine:
                    agree += 1
                else:
                    disagree.append(idx)
        out["models"].append(row)
    out["tally_cosets"] = sorted([d1, v, n] for (d1, v), n in tally.items())
    out["engine_vs_counter"] = {"agree": agree, "disagree": disagree}
    eprof = Counter()
    for row in out["models"]:
        for k, _v in row.get("engine_profile", []):
            eprof[(row["d1"], tuple(k))] += 1
    out["tally_engine_profiles"] = sorted([d1, list(k), n] for (d1, k), n in eprof.items())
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
    if stage in ("cheap", "first", "retry", "all"):
        import multiprocessing as mp

        from strings4d import front_b22 as f22
        for name in ("E6^4", "D10E7^2"):
            f22.census(name)                  # warm the per-component caches before forking
        ctx = mp.get_context("fork")
        order = ms
        if stage == "cheap":                  # cheap first: the D_1 = 36 models (2160 cosets) last
            order = sorted(ms, key=lambda e: (e[6] == 36, e[0]))
        for e in order:
            if stage == "retry" and not (OUT / f"m{e[0]:03d}_timeout").exists():
                continue
            if stage == "first" and (OUT / f"m{e[0]:03d}_timeout").exists():
                continue
            if stage == "cheap" and (OUT / f"m{e[0]:03d}_cheap_timeout").exists():
                continue
            if stage == "cheap":
                proc = ctx.Process(target=run_cheap, args=(e,))
            else:
                proc = ctx.Process(target=run_model,
                                   args=(e, "first" if stage != "all" else "all", limit))
            proc.start()                      # one child at a time: a single CPU worker
            proc.join(limit + 60 if stage != "all" else None)
            if proc.is_alive():               # stuck in C-level integer arithmetic
                proc.kill()
                proc.join()
                tag = "_cheap_timeout" if stage == "cheap" else "_timeout"
                (OUT / f"m{e[0]:03d}{tag}").write_text(str(limit))
                print(e[0], "killed after", limit + 60, "s", flush=True)
    s = summary()
    print(s["tally_cosets"], s["engine_vs_counter"], s["tally_engine_profiles"])


if __name__ == "__main__":
    main()
