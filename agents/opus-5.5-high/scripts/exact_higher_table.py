# ruff: noqa: E501
r"""The class-18 table of B565D9970A05 without the hidden-spin shortcut (rule I of a2cubed_51_check_rules.py), which removes true hidden invariants
(found by the second code, branch local-b565-second, report local-b565-second.md).

raw     CLASSES.json CLASS OUT.pkl FLAGGED.pkl      b565_walk.table with rule I switched off; the terms that rule I would have removed are recorded
finish  RAW.pkl FLAGGED.pkl FIELDS.pkl ZEROS.json OUT.pkl REPORT.json [SECONDS]
        exact cubic and quartic values (b565_top_rule_walk.exact); then, for every flagged row: W rows stay (the potential projects on the true hidden invariants);
        a tensor row stays if its charged legs are hidden singlets and its vev monomial lies in the support of a true hidden invariant of the vev monomials of the same entry
        and degree, otherwise it goes (legs with hidden charge: rule I kept as it was). Then the zeros of b565-descent (ZEROS.json) and the picture rule on the new rows up to degree 8.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE raw|finish ...   (from agents/opus-5.5-high/scripts)
"""

import json
import pickle
import signal
import sys
import time
from collections import Counter, defaultdict

import numpy as np


def raw(source, cls, out, flagged_out):
    import a2cubed_51_check_rules as ru
    import b565_walk as bk

    flagged, orig = set(), ru.Content.allowed

    def allowed(self, idx, why=False):
        r = orig(self, idx, True)
        if r == "I":
            flagged.add(tuple(sorted(int(i) for i in idx)))
            r = ""
        return r if why else not r

    ru.Content.allowed = allowed
    bk.table(source, cls, out, 10, 8, 7, 6, 6)
    with open(flagged_out, "wb") as h:
        pickle.dump(flagged, h)
    print("terms that rule I would have removed", len(flagged), flush=True)


class Late(Exception):
    pass


def _late(*_):
    raise Late


def finish(path, flagged_path, fields, zeros, out, report, seconds=300):
    import a2cubed_alist_walk as aw
    import b565_descent_zeros as bz
    import b565_top_rule_walk as tw
    import b565_walk as bk
    import e16b_couplings_zeros as ez

    t0 = time.time()
    with open(flagged_path, "rb") as h:
        flagged = pickle.load(h)
    with open(path, "rb") as h:
        d = pickle.load(h)
    v = bk.ce.pr.Vac(d["key"])
    val, _ = bk.al.even(v.c, np.array(d["chi"]), 2)
    c = v.ru
    d["parity"] = {k: int(val[i]) for k, i in v.c.top.items()}
    n, ids = d["n"], d["ids"]
    res = {"note": "Class-18 table of B565D9970A05 rebuilt without rule I (hidden-spin shortcut); true hidden invariance instead where the charged legs are hidden singlets.", "rows of the raw table": len(d["ten"]), "terms flagged by rule I": len(flagged)}

    def full(name, lg, k):
        q = [int(ids[a]) for a in d["pos"][k] if a < n]
        e = np.unravel_index(d["ent"][k], d["shape"][name]) if lg else ()
        return tuple(sorted([*q, *(int(z[i]) for z, i in zip(lg, e, strict=True))]))

    # 1. flagged rows with at most four fields cannot be valued by b565_top_rule_walk.exact: taken out and counted
    keep, low = np.ones(len(d["ten"]), bool), Counter()
    legs = {name: tw.legs_of(d, c, name) for name in d["names"]}
    isflag = np.zeros(len(d["ten"]), bool)
    for t, name in enumerate(d["names"]):
        for k in np.flatnonzero(d["ten"] == t):
            q = full(name, legs[name], k)
            isflag[k] = q in flagged
            if isflag[k] and len(q) <= 4:
                keep[k] = False
                low[name, len(q)] += 1
    res["flagged rows with at most four fields (taken out, not valued)"] = [[*k, x] for k, x in sorted(low.items())]
    for key in ("ten", "ent", "pos", "size"):
        d[key] = d[key][keep]
    isflag = isflag[keep]
    tmp = out + ".tmp"
    with open(tmp, "wb") as h:
        pickle.dump(d, h)
    before = len(d["ten"])
    tw.exact(tmp, tmp)
    with open(tmp, "rb") as h:
        d = pickle.load(h)
    assert len(d["ten"]) <= before
    # rows removed by exact are exact zeros of degree <= 4: realign the flags by recomputing them
    ops = [m for m, s in d["ops"] if s]
    singlet = lambda i: not c.hw[[j for j, x in enumerate(c.id) if x[0] == c.id[i][0]]].any()  # noqa: E731  (every state of the multiplet has zero hidden weights)
    keep, stat = np.ones(len(d["ten"]), bool), Counter()
    newrow = np.zeros(len(d["ten"]), bool)
    for t, name in enumerate(d["names"]):
        lg = legs[name]
        groups = defaultdict(list)
        for k in np.flatnonzero(d["ten"] == t):
            groups[int(d["ent"][k]), int((d["pos"][k] < n).sum())].append(int(k))
        for (e, deg), ks in groups.items():
            fl = [full(name, lg, k) in flagged for k in ks]
            if not any(fl):
                continue
            charged = [int(z[i]) for z, i in zip(lg, np.unravel_index(e, d["shape"][name]), strict=True)] if lg else []
            kind = "W" if name == "W" else "tensors"
            if name != "W" and not all(singlet(i) for i in charged):
                for j, k in enumerate(ks):
                    if fl[j]:
                        keep[k] = False
                        stat[kind, len(charged) + deg, "flagged, legs with hidden charge: rule I kept, out"] += 1
                continue
            rows = [tuple(int(a) for a in d["pos"][k][:deg]) for k in ks]
            sup = set()
            for kk, s in aw.invariant(rows, ops):
                sup |= {kk[j] for j in np.flatnonzero(np.abs(s).max(0) > 1e-9)}
            for j, k in enumerate(ks):
                if fl[j]:
                    inside = j in sup
                    stat[kind, len(charged) + deg, "flagged, in a true hidden invariant: in" if inside else "flagged, in no hidden invariant: out"] += 1
                    keep[k] = inside or name == "W"                    # W rows stay; the potential projects them
                    newrow[k] = keep[k]
                elif j not in sup:
                    stat[kind, len(charged) + deg, "not flagged but in no hidden invariant (left as the first code has it)"] += 1
    res["flagged rows (W or tensors, total degree, what happens)"] = [[*k, x] for k, x in sorted(stat.items())]
    # 2. zeros: the list of b565-descent by monomial, and the picture rule on the new rows up to total degree 8
    old = {tuple(q) for q in json.loads(open(zeros, encoding="utf8").read())["zero monomials"]}
    amp, at, osc = bz.amplitude(fields)
    cl, zstat, known = ez.Closure(amp), Counter(), {}
    signal.signal(signal.SIGALRM, _late)
    order = sorted(np.flatnonzero(keep), key=lambda k: int((d["pos"][k] < n).sum()))
    for k in order:
        name = d["names"][d["ten"][k]]
        q = full(name, legs[name], k)
        if q in old:
            keep[k] = False
            zstat["zero of b565-descent", len(q)] += 1
        elif newrow[k] and 5 <= len(q) <= 8 and not osc & set(q):
            if q not in known:
                tws = sum(amp.al.tw[at[i]] for i in q)
                if tws > 2 or time.time() - t0 > float(seconds):
                    known[q] = None
                else:
                    signal.alarm(30)
                    try:
                        known[q] = bool(cl.zero(tuple(sorted(at[i] for i in q))))
                    except (Late, AssertionError):
                        known[q] = None
                    signal.alarm(0)
            zstat["new row: " + {True: "zero by the picture rule", False: "not zero by the rule", None: "not tried"}[known[q]], len(q)] += 1
            if known[q]:
                keep[k] = False
    res["zeros (kind, total degree): rows"] = [[*k, x] for k, x in sorted(zstat.items())]
    for key in ("ten", "ent", "pos", "size", "value"):
        d[key] = d[key][keep]
    d["new rows"] = newrow[keep]
    d["zeros taken out"] = int((~keep).sum())
    w = d["ten"] == 0
    res["W rows by degree"] = sorted(Counter((d["pos"][w] < n).sum(1).tolist()).items())
    res["new W rows by degree"] = sorted(Counter((d["pos"][w & d["new rows"]] < n).sum(1).tolist()).items())
    res["new tensor rows by tensor"] = sorted(Counter(d["names"][t] for t in d["ten"][~w & d["new rows"]]).items())
    res["rows"] = len(d["ten"])
    res["seconds"] = round(time.time() - t0)
    with open(out, "wb") as h:
        pickle.dump(d, h)
    json.dump(res, open(report, "w"), indent=1, default=int)
    print(json.dumps(res, indent=1, default=int), flush=True)


if __name__ == "__main__":
    {"raw": raw, "finish": finish}[sys.argv[1]](*sys.argv[2:])
