"""core-62 (R970-): the slow parts.

    python scripts/core62_run.py v16bound local/core62/v16bound.json     # weak bound, slow
    python scripts/core62_run.py v16milp local/core62/v16milp.json 2400  # R975, full MILP bound
    python scripts/core62_run.py enum local/core62/enum13.json 13        # enumeration (optional)
    python scripts/core62_run.py cancel local/core62/cancel_a.json 15 0  # R973, ~30 min
"""

import json
import sys
import time

import scipy.optimize as so

from strings4d import core_fiftyeight as c58
from strings4d import core_fiftyfive as c55
from strings4d import core_fiftynine as c59
from strings4d import core_sixtytwo as m


def _setup():
    cx = c55.ctx("P47")
    with c59.rules_ctx("lit"):
        cat = c58.catalogue("P47", 6, 3, "lit")
        ms = {}
        for comp in ("D", "Q"):
            ms.update(c55.mass_sets(cx, comp, dmax=4, omax=6))
    return cat, ms


def v16bound(out):
    t0 = time.time()
    cat, ms = _setup()
    res = m.pair_relaxation(cat, ms)
    res["seconds"] = round(time.time() - t0, 1)
    json.dump(res, open(out, "w"), indent=1, default=str)
    print({k: v for k, v in res.items() if k != "pairs"})


def v16milp(out, tl):
    cat, ms = _setup()
    cap = {}
    orig = so.milp

    def spy(*a, **k):
        r = orig(*a, **k)
        cap["res"] = r
        return r
    so.milp = spy
    t0 = time.time()
    r = c55.mass_milp(cat, ms, seed=0, time_limit=float(tl))
    so.milp = orig
    res = cap["res"]
    data = {"n_matched": len(r.get("matched", [])), "fields": r.get("fields"),
            "status": int(res.status), "message": res.message,
            "objective": float(res.fun) if res.fun is not None else None,
            "dual_bound": float(getattr(res, "mip_dual_bound", float("nan"))),
            "gap": float(getattr(res, "mip_gap", float("nan"))),
            "seconds": round(time.time() - t0, 1)}
    json.dump(data, open(out, "w"), indent=1)
    print(data)


def enum(out, d):
    t0 = time.time()
    r = m.enumerate_breaking(int(d), cap=100000, time_limit=120)
    r["seconds"] = round(time.time() - t0, 1)
    json.dump(r, open(out, "w"), indent=1, default=str)
    print(r["n"], r["complete"], r["seconds"])


def cancel(out, n, seed0="0", cap="150"):
    """One support per seed, each capped at `cap` seconds (a few supports have catalogues too
    large for the degree-15 enumeration; they are recorded as 'timeout')."""
    import signal

    def alarm(*_):
        raise TimeoutError
    signal.signal(signal.SIGALRM, alarm)
    t0 = time.time()
    res = []
    for s in range(int(seed0), int(seed0) + int(n)):
        signal.alarm(int(cap))
        try:
            rs = m.cancellation_search(n=1, seed0=s)
        except TimeoutError:
            rs = [{"seed": s, "stage": "timeout"}]
        signal.alarm(0)
        for r in rs:
            res.append(r)
            print({k: v for k, v in r.items() if k != "support_fields"}, flush=True)
    json.dump({"runs": res, "seconds": round(time.time() - t0, 1)}, open(out, "w"), indent=1,
              default=str)


if __name__ == "__main__":
    cmds = {"v16bound": v16bound, "v16milp": v16milp, "enum": enum, "cancel": cancel}
    cmds[sys.argv[1]](*sys.argv[2:])
