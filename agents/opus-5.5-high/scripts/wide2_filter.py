# ruff: noqa: E501
"""Exact spectrum and filters F2 to F6 on the hits of wide2_index.cs (task wide-2).

The tests are those of a2cubed_wide_filters.py (exact engine of a2cubed-check, D = 0 with exact fractions, cubic top, hidden groups).
New here: m (wide2_force.py) on the exact content; in models where the Standard Model sits in a larger group the pairs eaten by the
extra vectors are taken off first; the marks S (separate factor), G (larger group), V (a vector with the charges of e, u or (3, 2, 5/6)).
The order of the hits is (P after breaking, m, key), both of the index; at most PER models are tested for one (content, gauge group, extra vectors).
Run: python FILE CASE HITS.jsonl OUT.jsonl MEMO.json SECONDS PER [any | G,S]      G,S: only P after breaking <= G (<= S if the Standard Model is a separate factor); any: also hits without an index content with m <= 1 (P <= 18 or V)
"""

import json
import sys
import time
from collections import Counter
from pathlib import Path

import a2cubed_check_models as cm
import a2cubed_lattices as al
import a2cubed_rank_fields as rf
import a2cubed_wide_filters as wf
import numpy as np
import wide2_engine as we
import wide2_force as fo
from a2cubed_check_left import Left

wf.ce.Model = we.Fast  # same constants, faster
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
    r = cm.factors(st.sp)[1]
    a, b, w, f = st.fr
    lab = np.stack([*(2 * st.lat.ip(r, v) for v in (a, b, w)), 6 * st.lat.ip(r, f - (4 * a + 2 * b) / 3 - w)], 1)
    c = Counter(tuple(x) for x in np.round(lab).astype(int).tolist() if min(x[:3]) >= 0 and any(x))
    for own in ((1, 1, 0, 0), (0, 0, 2, 0)):
        c[own] -= 1
        assert c[own] >= 0
    return {k: n for k, n in c.items() if n}


def top(st):
    """Cubic Q u H_u by state of H_u, as Study.top, with right-momentum conservation: no picture change in a cubic term, so P_R adds up to
    zero (rule used by wide_check.cubic; its nu-even part always; the nu-odd parts of (P_L; P_R), up to one sign per field, if no field is in an odd theta-sector)."""
    a, b, w, _ = st.fr
    sg = -1 if st.flip() else 1  # components whose weights cancel: Q (colour x, weak up), u (colour -x), H_u (weak down)
    want = {(0, sg, sg, sg): "Q", (0, -sg, 0, -4 * sg): "u", (0, 0, -sg, 3 * sg): "H"}
    got = {"Q": [], "u": [], "H": []}
    for g, (some, _) in st.sp.spectrum.items():
        if not some:
            continue
        for r, pr, q, odd, n in rf.states(st.sp.m, g):
            v = np.array(q, float) / wf.ce.U
            k = tuple(int(round(z)) for z in (*(2 * st.lat.ip(v, z) for z in (a, b, w)), 6 * st.lat.ip(v, st.y)))
            if k in want:
                got[want[k]] += [(g, np.array(r[1:]), np.array(q), np.array(pr), np.array(odd))] * n

    def allowed(*f):
        g, r, c, pr, odd = ([x[i] for x in f] for i in range(5))
        if sum(x[0] for x in g) % 6 or sum(x[1] for x in g) % 3 or np.any(sum(r) != 3) or np.any(sum(c)) or np.any(sum(pr)):
            return False
        return any(x[0] % 2 for x in g) or any(not np.any(odd[0] + s * odd[1] + t * odd[2]) for s in (1, -1) for t in (1, -1))

    res, heavy = Counter(), []
    for h in got["H"]:
        pat = np.array([[allowed(h, x, y) for y in got["u"]] for x in got["Q"]])
        k = wf.matching(pat)
        res[k] += 1
        if k:
            heavy.append([list(h[0]), k, int(pat.sum())])
    return {"Q, u, H_u": [len(got[k]) for k in "QuH"], "H_u by rank": {str(k): v for k, v in sorted(res.items())}, "coupled H_u (sector, rank, entries)": heavy}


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
        cut = fo.after_breaking(fo.parse(head["content"]), fo.parse(head["extra"]))
        p = 99 if cut is None else sum(cut.values())
        m = 9 if cut is None else force.d.get(fo.text(cut), 9)
        m = 9 if m is None else m
        light = any(tuple(int(v) for v in k.split(":")[0].split(",")) in LIGHT for k in head["extra"].split())
        if mode[:1].isdigit():  # largest P left in a larger group, and as a separate factor
            if m > 1 or p > int(mode.split(",")[bool(not head["extra"])]):
                continue
        if (m <= 1 and p <= 25) or (mode == "any" and (p <= 18 or (light and p <= 25))):
            rows.append((m, p, head["key"], at, f"{head['content']}|{head['group']}|{head['extra']}"))
    rows.sort(key=lambda r: (r[1], r[0], r[2]))
    print(case, "to test", len(rows), "labels", len({r[4] for r in rows}), f"{al.memory():.0f} MB", flush=True)
    t0, stat, todo = time.time(), Counter(), []
    for r in rows:
        if r[2] not in done and used[r[4]] < int(per):
            used[r[4]] += 1
            done.add(r[2])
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
            _, kinds = wf.pairs(st.cont)
            vec = vectors(st)
            left = fo.after_breaking(kinds, vec)
            rec |= {"order": order, "torsion": tor, "N": str(st.sp.susy), "extra vectors": fo.text(vec), "separate": not vec, "V": any(k in LIGHT for k in vec)}
            rec["pairs left"] = None if left is None else fo.text(left)
            if left is not None:
                rec["P left"], rec["helper"], rec["m"] = sum(left.values()), fo.helper(left), force(fo.text(left)) if left else None
            ok = [left is not None and rec["P left"] <= 25, None, None, left is not None and rec["m"] in (0, 1)]
            if ok[0]:
                st.prepare()
                rec["F4"] = st.top()
                if rec["F4"]["coupled H_u (sector, rank, entries)"]:
                    rec["F4 without right momentum"], rec["F4"] = rec["F4"], top(st)
                    assert rec["F4"]["Q, u, H_u"] == rec["F4 without right momentum"]["Q, u, H_u"]
                ok[2] = "1" in rec["F4"]["H_u by rank"]
                if ok[2]:  # the dear tests only if the cubic top is there
                    rec |= {k: v for k, v in wf.test(st).items() if k[:2] != "F4"}
                    ok[1] = rec["F3 passes"]
            rec["passes"] = ok  # P, D-flat, top, force; null: not done
            stat["".join("-" if v is None else "01"[bool(v)] for v in ok)] += 1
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
