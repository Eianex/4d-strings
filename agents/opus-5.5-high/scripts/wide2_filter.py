# ruff: noqa: E501
"""Exact spectrum and filters F2 to F6 on the hits of wide2_index.cs (task wide-2).

The tests are those of a2cubed_wide_filters.py (exact engine of a2cubed-check, D = 0 with exact fractions, cubic top, hidden groups).
New here: m (wide2_force.py) on the exact content; in models where the Standard Model sits in a larger group the pairs eaten by the
extra vectors are taken off first; the marks S (separate factor), G (larger group), V (a vector with the charges of e, u or (3, 2, 5/6)).
The order of the hits is (m of the index, P of the index, key); at most PER models are tested for one (content, gauge group, extra vectors).
Run: python FILE CASE HITS.jsonl OUT.jsonl MEMO.json SECONDS PER [any]      any: also hits without an index content with m <= 1 (P <= 18 or V)
"""

import json
import sys
import time
from collections import Counter
from pathlib import Path

import a2cubed_check_models as cm
import a2cubed_lattices as al
import a2cubed_wide_filters as wf
import numpy as np
import wide2_force as fo
from a2cubed_check_left import Left

LIGHT = {(0, 0, 0, 6), (0, 0, 0, -6), (1, 0, 0, -4), (0, 1, 0, 4), (1, 0, 1, -5), (0, 1, 1, 5), (1, 0, 1, 5), (0, 1, 1, -5)}


def study(lat, row, R):
    k = row["kappa"]
    for tor in [k, *(t for t in range(3) if t != k)]:
        st = wf.Study(lat, row, 0, tor, R)
        if st.three() and same(st, row):
            return st, 0, tor
    return wf.find(lat, row, R)


def same(st, row):
    want = Counter()
    for x in row["left"].split(";"):
        k, n = x.split(":")
        want[wf.unpack(int(k))] += int(n)
    want = Counter({k: n for k, n in want.items() if any(k)})
    conj = Counter({tuple(-t for t in k): n for k, n in want.items()})
    t = wf.index_like(st.sp)
    q = np.array(list(t), float) / wf.ce.U
    lab = [2 * st.lat.ip(q, x) for x in st.fr[:3]]
    y = 6 * st.lat.ip(q, st.fr[3]) - 4 * lab[0] - 2 * lab[1] - 3 * lab[2]
    c = Counter()
    for k, n in zip(np.round(np.stack([*lab, y], 1)).astype(int).tolist(), t.values(), strict=True):
        if any(k):
            c[tuple(k)] += n
    return c in (want, conj) or any(wf.surplus(st, c, w) for w in (want, conj))


def vectors(st):
    """{type: number} of the unbroken roots with Standard Model charge outside it, highest weights."""
    r = st.roots
    a, b, w, _ = st.fr
    lab = np.stack([*(2 * st.lat.ip(r, v) for v in (a, b, w)), 6 * st.lat.ip(r, st.y)], 1)
    c = Counter(tuple(x) for x in np.round(lab).astype(int).tolist() if min(x[:3]) >= 0 and any(x))
    for own in ((1, 1, 0, 0), (0, 0, 2, 0)):
        c[own] -= 1
        assert c[own] >= 0
    return {k: n for k, n in c.items() if n}


def after_breaking(kinds, vec):
    """Pairs left when every extra vector eats a pair of its own type; None if one finds no pair."""
    out = dict(kinds)
    for k, n in vec.items():
        c = wf.bar(k)
        if c != k and c < k and c in vec:
            continue
        t = k if k in out else c
        if t == (0, 0, 1, -3) and out.get(t, 0) < n:
            return None
        if out.get(t, 0) < n:
            return None
        out[t] -= n
    return {k: n for k, n in out.items() if n}


def text(kinds):
    return " ".join(f"{','.join(map(str, k))}:{n}" for k, n in sorted(kinds.items()))


def helper(kinds):
    return any(k not in {(0, 0, 1, -3), (1, 0, 0, 2), (1, 0, 0, -4), (0, 0, 0, 6)} for k in kinds)


def main(case, hits, out, memo, seconds, per, mode=""):
    base = list(al.cases().values())[int(case)]
    lat = Left(base.kinds, base.code.tolist(), base.perm, base.sign)
    R, force = cm.glue_vectors(lat), fo.Memo(memo)
    done, used = set(), Counter()
    if Path(out).exists():
        for x in open(out, encoding="utf8"):
            r = json.loads(x)
            done.add(r["key"])
            used[r["label"]] += 1
    rows = []
    for at, x in enumerate(open(hits, encoding="utf8")):
        head = json.loads("{" + x[1:].split(', "h":')[0] + "}")
        m = force.d.get(head["content"], 9)
        m = 9 if m is None else m
        light = any(tuple(int(v) for v in k.split(":")[0].split(",")) in LIGHT for k in head["extra"].split())
        if (m <= 1 and head["P"] <= 25) or (mode and (head["P"] <= 18 or light)):
            rows.append((m, head["P"], head["key"], at, f"{head['content']}|{head['group']}|{head['extra']}"))
    rows.sort()
    print(case, "to test", len(rows), "labels", len({r[4] for r in rows}), f"{al.memory():.0f} MB", flush=True)
    t0, stat, todo = time.time(), Counter(), []
    for r in rows:
        if r[2] not in done and used[r[4]] < int(per):
            used[r[4]] += 1
            todo.append(r)
    where = {r[3]: i for i, r in enumerate(todo)}
    text_of = {}
    for at, x in enumerate(open(hits, encoding="utf8")):
        if at in where:
            text_of[where[at]] = x
    print("models", len(todo), flush=True)
    for i, r in enumerate(todo):
        if time.time() - t0 > float(seconds):
            stat["left out: time"] = len(todo) - i
            break
        row = json.loads(text_of.pop(i))
        st, order, tor = study(lat, row, R)
        rec = {"key": row["key"], "case": int(case), "label": r[4], "reproduced": st is not None}
        if st is not None:
            t = wf.test(st)
            _, kinds = wf.pairs(st.cont)
            vec = vectors(st)
            left = after_breaking(kinds, vec)
            rec |= {"order": order, "torsion": tor, "N": str(st.sp.susy), **t, "extra vectors": text(vec), "separate": not vec, "V": any(k in LIGHT for k in vec)}
            rec["pairs left"] = None if left is None else text(left)
            if left is not None:
                rec["P left"], rec["helper"], rec["m"] = sum(left.values()), helper(left), force(text(left)) if left else None
            ok = [left is not None and rec["P left"] <= 25, rec["F3 passes"], rec["F4 passes"], left is not None and rec["m"] in (0, 1)]
            rec["passes"] = ok
            stat["".join("01"[bool(v)] for v in ok)] += 1
        else:
            stat["not reproduced"] += 1
        rec["definition"] = {k: row[k] for k in ("kappa", "group", "h", "s", "frame", "class", "content", "extra")}
        with open(out, "a", encoding="utf8", newline="\n") as fw:
            fw.write(json.dumps(rec, default=lambda v: v.item()) + "\n")
        if i % 25 == 24:
            force.save()
            print(i + 1, dict(stat), f"{time.time() - t0:.0f} s {al.memory():.0f} MB", flush=True)
            if al.memory() > 190:
                raise MemoryError
    force.save()
    print("END", case, dict(stat), f"{time.time() - t0:.0f} s {al.memory():.0f} MB", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
