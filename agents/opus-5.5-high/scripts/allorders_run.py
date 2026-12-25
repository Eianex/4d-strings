# ruff: noqa: E501
"""The all-orders test of e62f_set_tree.py (letters MYmDZO) for every class of exact proton symmetries of one content (task allorders-scan).

Steps, one process at a time, each under its own memory stop (e62f_set_rules.guard, private bytes):
  labels   allorders_labels.py: spectrum, characters, classes                      halfturn  e62f_set_halfturn.py: lattice test of W -> -W and its maps
  amp      e62f_set_halfphase.py export / rule: exact phases of the half turn      check     the cubic terms of the own rules against the exact cubic coefficients of the engine
  per class (most invariant fields first): term lists to total degree 10 (masses and mu to 8 vevs, Yukawas to 7; e62f_set_rules.build), then the tree.
Characters are grouped by symmetry, number of invariant fields, light phases and number of fields of each type at each phase; one character of each group is computed. The cubic top with the light phases is looked for in every character, and is part of the group.
A group is not run if the Cartan part of D = 0 has no solution, if it has more than 62 invariant fields (64-bit masks) or if no cubic top has the light phases.
Run, in agents/opus-5.5-high: python scripts/FILE KEY DIR SECONDS OUT.jsonl
"""

import json
import os
import pickle
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
WHAT, DEG, KM, KY, SEARCH = "MYmDZO", 8, 8, 7, int(os.environ.get("ALLORDERS_SEARCH", "240"))  # ALLORDERS_TREE: most seconds for one tree


def call(log, *args, limit=None):
    """Run a step; (return code, seconds)."""
    t = time.time()
    with open(log, "a", encoding="utf8") as h:
        h.write("\n$ " + " ".join(map(str, args)) + "\n")
        h.flush()
        try:
            r = subprocess.run([sys.executable, *map(str, args)], stdout=h, stderr=subprocess.STDOUT, timeout=limit).returncode
        except subprocess.TimeoutExpired:
            r = "time"
    return r, round(time.time() - t)


def cubic(labels, terms, char, rule):
    """Own cubic terms of W among the invariant neutral fields against the engine: (own, engine not zero, engine allowed, own not in the engine, engine not zero and not own)."""
    from e62f_set_rules import Content

    c = Content(labels, char)
    h = json.load(open(rule, encoding="utf8"))
    with open(terms, "rb") as f:
        w = pickle.load(f)["W"][1]
    st = {n: set(h["states"][n]) for n in (c.name[j] for j in c.v)}
    inv = set().union(*st.values())
    eng = {tuple(x[:3]): x[3] for x in h["cubic"] if all(i in inv for i in x[:3])}
    hit = lambda t, s: any(tuple(sorted(z)) in s for z in __import__("itertools").product(*(st[c.name[c.v[i]]] for i in t)))  # noqa: E731
    mine = [tuple(int(i) for i in t) for t in w]
    own = {tuple(sorted(z)) for t in mine for z in __import__("itertools").product(*(st[c.name[c.v[i]]] for i in t))}
    return {"own": len(mine), "engine, coefficient not zero": sum(v > 1e-9 for v in eng.values()), "engine, allowed": len(eng), "own that the engine does not allow": sum(not hit(t, eng) for t in mine),
            "engine not zero that the own rules forbid": sum(v > 1e-9 and k not in own for k, v in eng.items())}  # fmt: skip


def top(labels, char):
    """(number of cubic couplings Q u H_u with the light phases, number of different H_u in them)."""
    import itertools

    from e62f_set_rules import Content

    c = Content(labels, char)
    ph = c.char["phases"]
    s = lambda t, k: [j for j, x in enumerate(c.type) if x == t and c.phase[j] == ph[k]]  # noqa: E731
    f = [f for f in itertools.product(s("Q", "Q"), s("u", "u"), s("H", "Hu")) if len(c.terms(f, 0))]
    return len(f), len({x[2] for x in f})


def acting(labels, char):
    """(pairs of hidden roots that act inside the invariant fields, size of the largest multiplet they make). Sizes 1 and 2 only: a torus times SU(2) factors with singlets and
    doublets of one factor, the case in which a tree of sets with every monomial off contains every vacuum (theorem C of the report rotation-conjecture)."""
    from e62f_set_rules import Content

    c = Content(labels, char)
    d = c.d
    sm, g = np.array(d["sm"]), np.rint(d["gram"]).astype(np.int64)
    at = {(c.comp[j][0], tuple(c.q[j].tolist())): k for k, j in enumerate(c.v)}
    lab, n = list(range(len(c.v))), 0
    for r in np.array(d["roots"]):
        if (r @ g @ sm.T).any():
            continue
        z = [(k, at[key]) for k, j in enumerate(c.v) if (key := (c.comp[j][0], tuple((c.q[j] + r).tolist()))) in at]
        n += bool(z)
        for a, b in z:
            la, lb = lab[a], lab[b]
            lab = [la if x == lb else x for x in lab]
    return n // 2, max(Counter(lab).values(), default=0)


def main(key, folder, seconds, out):
    t0, d, seconds = time.time(), Path(folder), float(seconds)
    lab, log, half, amp, rule = d / f"{key}.pkl", d / f"{key}.log", d / f"{key}.halfturn.pkl", d / f"{key}.amp.pkl", d / f"{key}.rule.json"
    res = {"key": key, "letters": WHAT, "masses and mu to vevs": KM, "Yukawas to vevs": KY, "steps": {}}

    def write():
        res["seconds"] = round(time.time() - t0)
        with open(out, "a", encoding="utf8", newline="\n") as h:
            h.write(json.dumps(res, default=int) + "\n")

    if not lab.exists():
        res["steps"]["labels"] = call(log, HERE / "allorders_labels.py", key, lab)
    if not lab.exists():
        res["verdict"] = "not run: no labels"
        return write()
    with open(lab, "rb") as h:
        data = pickle.load(h)
    # groups: characters with the same symmetry, number of invariant fields, light phases and number of fields of each type at each phase; one character of each is computed
    ty = [tuple(t) for m in data["mult"] for t in m["types"]]
    groups = {}
    for i, c in enumerate(data["chars"]):
        tops = top(str(lab), i) if data["classes"][c["class"]]["flat"] and c["invariant"] <= 62 else None
        act = acting(str(lab), i)
        sig = c["symmetry"], c["invariant"], json.dumps(c["phases"]), tuple(sorted(Counter((t, p) for t, p in zip(ty, c["field"], strict=True) if any(t)).items())), tops, act
        g = groups.setdefault(sig, {"symmetry": c["symmetry"], "order": c["order"], "invariant": c["invariant"], "phases": c["phases"], "first": i, "characters": 0, "flat": 0, "cubic tops, their H_u": tops,
                                    "hidden SU(2) pairs acting, largest multiplet": act, "supported (theorem C)": act[1] <= 2})  # fmt: skip
        g["characters"] += 1
        g["flat"] += data["classes"][c["class"]]["flat"]
        if data["classes"][c["class"]]["flat"] and not data["classes"][data["chars"][g["first"]]["class"]]["flat"]:
            g["first"] = i
    cl = list(groups.values())
    res["characters"], res["symmetries"] = len(data["chars"]), sorted({z["symmetry"] for z in cl})
    if not cl:
        res["verdict"] = "not applicable: no exact proton symmetry"
        return write()
    if not half.exists():
        res["steps"]["halfturn"] = call(log, HERE / "e62f_set_halfturn.py", lab, half)
    n_half = len(pickle.load(open(half, "rb"))) if half.exists() else None
    if not rule.exists():
        res["steps"]["amp"] = call(log, HERE / "e62f_set_halfphase.py", "export", amp, key)
        if half.exists():
            res["steps"]["rule"] = call(log, HERE / "e62f_set_halfphase.py", "rule", amp, half, lab, rule)
    lifted = len(json.load(open(rule, encoding="utf8"))["actions"]) if rule.exists() else None
    res["W -> -W"] = {"maps of the lattice test": n_half, "lifted with exact phases": lifted}
    extra = [amp, rule] if lifted else []
    order = sorted(range(len(cl)), key=lambda i: -cl[i]["invariant"])
    todo = [i for i in order if cl[i]["flat"] and cl[i]["invariant"] <= 62 and cl[i]["cubic tops, their H_u"][0]]
    res["classes"] = [{"class": i, **cl[i], "result": "not run: D = 0 (Cartan) impossible" if not cl[i]["flat"] else "not run: more than 62 invariant fields" if cl[i]["invariant"] > 62 else None if cl[i]["cubic tops, their H_u"][0] else "closed: no cubic top with the light phases"} for i in order]
    by = {z["class"]: z for z in res["classes"]}
    for n, i in enumerate(todo):
        left = seconds - (time.time() - t0)
        z, ch = by[i], cl[i]["first"]
        if left < 60:
            z["result"] = "not run: time"
            continue
        share = left / (len(todo) - n)
        terms, tree = d / f"{key}.t{ch}.pkl", d / f"{key}.tree.jsonl"
        if not terms.exists():
            z["terms"] = call(log, HERE / "e62f_set_rules.py", lab, ch, terms, KM, KY, DEG, *extra, limit=max(share, 900))
        if not terms.exists():
            z["result"] = f"undecided: term lists not built ({z['terms'][0]})"
            continue
        with open(terms, "rb") as h:
            t = pickle.load(h)
        z["W terms by degree"] = [len(x) for x in t["W"]]
        if t.get("no cubic top"):
            z["result"] = "closed: no cubic top with the light phases"
            continue
        if rule.exists() and "cubic check" not in res:
            res["cubic check"] = cubic(str(lab), str(terms), ch, str(rule))
        r = call(log, HERE / "e62f_set_tree.py", lab, terms, ch, DEG, WHAT, min(int(os.environ.get("ALLORDERS_TREE", "100000")), max(60, round(share - (z.get("terms") or (0, 0))[1]))), tree, *extra)
        last = None
        if tree.exists():
            for line in open(tree, encoding="utf8"):
                x = json.loads(line)
                if x["char"] == ch:
                    last = x
        if last is None:
            z["result"] = f"undecided: the tree stopped ({r[0]})"
            continue
        z["tree"] = {k: last[k] for k in ("result", "nodes", "deepest", "part of the tree closed (weight 2^-depth)", "seconds with earlier runs", "closed by", "undecided leaves", "set") if k in last}
        und = len(last.get("undecided leaves") or [])
        z["result"] = {"impossible": "closed" if not und else "undecided: leaves without answer", "found": "SURVIVOR of the tree", "time": "undecided: time"}[last["result"]]
        # ranking: the set with the fewest matter conditions missing (pair masses or mu to be chosen by hand) among those with D = 0 and the F conditions to degree 8; a search
        best = d / f"{key}.best.jsonl"
        call(log, HERE / "e62f_set_search.py", lab, terms, ch, DEG, SEARCH, 1, best)
        if best.exists():
            x = [json.loads(line) for line in open(best, encoding="utf8")]
            x = [y for y in x if y["char"] == ch]
            if x:
                z["ranking"] = {"wanted": x[-1]["total wanted"], "best": x[-1]["fewest missing with F and D in order"]}
        write()
    rs = [z["result"] for z in res["classes"]]
    res["verdict"] = "SURVIVOR" if any("SURVIVOR" in r for r in rs) else "undecided" if any(r.startswith("undecided") or r == "not run: time" or "62" in r for r in rs) else "closed"
    res["final"] = True
    write()
    print(key, res["verdict"], np.unique(rs, return_counts=True), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
