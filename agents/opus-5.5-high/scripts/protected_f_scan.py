# ruff: noqa: E501
"""One pass over the contents: characters of order 3 with W charged (W = 0 on the vevs at every degree), then the one-covector programme on the best D-flat classes (protected-f).

Run: python FILE CACHE.jsonl CHARACTERS.jsonl PROGRAMME.jsonl SECONDS_PER_PROGRAMME SECONDS_PER_CONTENT [KEY,..] [ROOM]     (characters already in the file are read, not made again)
"""

import contextlib
import json
import sys
import time

import numpy as np
import protected_f as pf
import protected_f_characters as ch
import protected_f_program as pp
import zero_scan as zs


def rows_of(path):
    with contextlib.suppress(FileNotFoundError):
        return [json.loads(x) for x in open(path, encoding="utf8")]
    return []


def scan(c, h, z, out, seconds, cap):
    """z: output of characters. Programmes from the best class count down until CAP seconds are used."""
    w, todo, seen = pf.Walk(c, h, c.st(zs.L)[0], 0), [], set()
    for j, (on, t, hds, _, eq) in enumerate(z):
        f = w.flat(pf.bits(c.vev[i] for i in np.flatnonzero(on)))
        if not f or w.left(f):
            continue
        allow = pf.ones(f)
        like = tuple(sorted(c.mult[i] for i in allow)), eq
        if like not in seen and len(allow) - eq - c.full >= 0:
            seen.add(like)
            todo.append((eq - len(allow), j, t, hds, allow, eq))
    todo.sort(key=lambda q: q[:2])
    n, found, t0 = {"feasible": 0, "none": 0, "time": 0}, [], time.time()
    done = 0
    for _, j, t, hds, allow, ne in todo:
        if time.time() - t0 > cap:
            break
        done += 1
        lat, memo = w.lattice(pf.bits(allow)), {}
        en = lambda k: memo[k] if k in memo else memo.setdefault(k, zs.in_lattice(lat, w.goal(k)))  # noqa: B023, E731
        eq = [i for i in c.vev if en((i,))]
        for hd in hds:
            y = pp.start(c, h, hd, seconds, allow, eq, en)
            n["none" if y is None else "time" if y is False else "feasible"] += 1
            if y:
                found.append(round(y[0]) - c.full)
                with open(out, "a", encoding="utf8") as f:
                    f.write(json.dumps({"key": c.key, "H_u": c.name[h], "order": 3, "W": t, "class": j, "H_d": c.name[hd], "r": c.full, "objective": y[0], "bound": y[1], "on": [c.name[i] for i in y[2]], "eq": len(y[3]), "class eq": ne, "allow": [c.name[i] for i in allow], "y": [round(float(v), 6) for v in y[4]]}) + "\n")  # fmt: skip
    print(c.key, c.name[h], "r", c.full, "D-flat classes", len(todo), "asked", done, n, "best objective - r", sorted(found)[::-1][:6], "best (on, eq)", [(len(q[4]), q[5]) for q in todo[:3]], f"{time.time() - t0:.0f} s", flush=True)


def main(cache, chars, out, seconds, cap, keys="", room="8"):
    old = {(r["key"], r["H_u"]) for r in rows_of(chars)}
    want = [k for k in keys.split(",") if k] or [json.loads(x)["key"] for x in open(cache, encoding="utf8")]
    for k in want:
        c = next(zs.cache(cache, {k}))
        for h in sorted(h for h, n in c.top.items() if n == 1):
            if (k, c.name[h]) in old:
                r = next(r for r in rows_of(chars) if (r["key"], r["H_u"]) == (k, c.name[h]))
                at = {n: i for i, n in enumerate(c.name)}
                z = [(np.isin(c.vev, [at[n] for n in x["names"]]), x["W"], [at[n] for n in x["H_d"]], x["on"], x["eq"]) for x in r["list"]]
            else:
                z = ch.characters(c, h, 3, True, int(room))
                z.sort(key=lambda x: x[4] - x[3])
                with open(chars, "a", encoding="utf8") as f:
                    f.write(json.dumps({"key": k, "H_u": c.name[h], "order": 3, "r": c.full, "neutral": len(c.vev), "complete": len(z), "list": [
                        {"W": x[1], "H_d": [c.name[i] for i in x[2]], "on": x[3], "eq": x[4], "names": [c.name[c.vev[i]] for i in np.flatnonzero(x[0])]} for x in z[:400]]}) + "\n")  # fmt: skip
            scan(c, h, z, out, float(seconds), float(cap))


if __name__ == "__main__":
    main(*sys.argv[1:])
