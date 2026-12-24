# ruff: noqa: E501
"""Bounds for every set of vevs that keeps a matter parity or an exact Z3 (task wide2-filters): the ceiling of a2cubed-alist-walk, for any order p.

All fields that the symmetry leaves invariant are on, all selection rules of a2cubed_51_check_rules.py, at most K vevs, random numbers in the allowed entries: ranks are
upper bounds for every set up to K vevs. The class Ceiling is that of a2cubed_alist_ceiling.py (a6fda64d) with its fixed 3 replaced by the order p.
Only the characters stored with D = 0 and the light cubic top in the table of the filters (at most 40 a symmetry and line), one line per different result.
Needs data/a2cubed_KEY_fields.json (a2cubed_filters_second:dump) and the row of KEY in data/a2cubed_filters_all.json of the extracted tree.
Run: python wide2_filters_run.py run TREE wide2_filters_ceiling OUT.jsonl K KEY [symmetry]      (this folder on PYTHONPATH)
"""

import json
import sys
import time
import types
from collections import Counter
from pathlib import Path

import a2cubed_51_check_rules as ru
import a2cubed_filters_all as al
import a2cubed_filters_protect as pr


def general():
    """Module a2cubed_alist_ceiling with `% 3` inside the class replaced by `% self.p`."""
    p = next(Path(d) / "a2cubed_alist_ceiling.py" for d in sys.path if (Path(d) / "a2cubed_alist_ceiling.py").exists())
    s = p.read_text(encoding="utf8")
    a, b = s.index("class Ceiling"), s.index("def fallen")
    m = types.ModuleType("ceiling_p")
    m.__file__ = str(p)
    exec(compile(s[:a] + s[a:b].replace("% 3", "% self.p") + s[b:], str(p), "exec"), m.__dict__)
    return m


def main(out, k, key, only=""):
    t0, v, k, ce = time.time(), pr.Vac(key), int(k), general()
    c = v.c
    cubic = [t for t in v.cubic if all(q[2] != t[2] or q[0] == t[0] or q[1] == t[1] or q == t for q in v.cubic)]
    row = json.loads((ru.DATA / "a2cubed_filters_all.json").read_text())[key]
    eaten = row["forces"]["vectors"]
    print(key, "eaten", eaten, "cubic with rank 1", cubic, "of", len(v.cubic), f"{time.time() - t0:.0f} s", flush=True)
    tab, first = Counter(), {}
    for name, s in row["symmetries"].items():
        if only and name != only:
            continue
        p = 2 if name == "matter parity" else 3
        for line, z in s.items():
            if not line.startswith("D = 0") or "top" not in line or ("net" in line and name == "B+L-2Y" and int(line.split("net ")[1]) <= 0):
                continue
            seen = {}
            for chi in z["chi"]:
                val, even = al.even(c, ce.np.array(chi), p)
                ph = ce.phases(c, val, p)
                x = {q: int(val[i]) for q, i in c.top.items()}
                tops = [t for t in cubic if (x[t[0]], x[t[1]], x[t[2]]) == (ph["Q"], ph["u"], ph["Hu"])]
                if not tops:
                    continue
                same = tuple(sorted(a for a, _ in even)), tuple(x[q] for q in sorted(x) if c.name[q] != "1")
                if same not in seen:
                    seen[same] = ce.Ceiling(v, val, even, k, p, eaten).study(tops)
                r = {"key": key, "K": k, "symmetry": name, "line": line, "chi": chi, **seen[same]}
                r["fallen"] = ce.fallen(r)
                with open(out, "a", encoding="utf8", newline="\n") as f:
                    f.write(json.dumps(r, separators=(",", ":"), default=int) + "\n")
                w = json.dumps([name, line, r["invariant"], "fallen", r["fallen"], r["pairs"], r["rank up, down, lepton; generic Higgs"], r["the same up to order"], "H_u free", r["H_u without mass"], r.get("massless H_u, weight in cubic H_u"),
                                {str(t): [q["pairs"], "mu", q["mu order"], "up", q["rank up with it"]] for t, q in r["tops"].items()}, "LHN", r["least order of L H_u N, by cubic H_u"]], default=int)
                tab[w] += 1
                first.setdefault(w, chi)
    for w, n in tab.most_common():
        print(n, "x", w, flush=True)
    print(f"{time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
