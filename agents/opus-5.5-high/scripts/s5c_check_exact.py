"""Maximal subsets of the 24 even fields of S5c without any term of W, for four sets of rules.

Loop: table of the 2^24 subsets that contain a known term; its maximal free subsets; one integer
program (s5c_check_rules.Rules) on each. It ends when every free maximal subset has no term.
The result is written with every term and every subset; s5c_check_certify.py proves both lists
with exact integers. Run: python FILE [--save]
"""

import json
import sys
from collections import Counter

import numpy as np
from s5c_check_rules import DATA, E24, SING, Rules, direct

OUT = DATA / "s5c_check_exact.json"


def table(ms):
    f = np.zeros(1 << 24, bool)
    f[np.array(ms)] = True
    for i in range(24):
        g = f.reshape(-1, 2, 1 << i)
        g[:, 1] |= g[:, 0]
    return f


def maximal(bad):
    top = ~bad
    for i in range(24):
        top.reshape(-1, 2, 1 << i)[:, 0] &= bad.reshape(-1, 2, 1 << i)[:, 1]
    return np.flatnonzero(top).tolist()


def subset(b):
    return [j for j in range(24) if b >> j & 1]


def loop(strict, n2):
    e = [SING[i] for i in E24]
    terms = {}
    for x in direct(e, 6, strict, n2):
        terms.setdefault(sum(1 << j for j in set(x)), tuple(x))
    free, rounds = set(), 0
    while True:
        rounds += 1
        sets, new = maximal(table(list(terms))), 0
        for b in sets:
            if b in free:
                continue
            on = subset(b)
            x = Rules([e[j] for j in on], strict, n2).solve(sparse=True)
            if x is None:
                free.add(b)
            else:
                full = tuple(j for j, k in zip(on, x, strict=True) for _ in range(k))
                terms[sum(1 << j for j in set(full))] = full
                new += 1
            if new == 60:
                break
        print("  round", rounds, "terms", len(terms), "maximal", len(sets), "new", new, flush=True)
        if not new:
            break
    small = [b for b in terms if not any(c != b and c & b == c for c in terms)]
    return [terms[b] for b in sorted(small)], sets


def main(save):
    out = {}
    for strict, n2 in ((False, True), (True, True), (True, False), (False, False)):
        name = f"{'strict' if strict else 'classes'}, {'N=2 rule' if n2 else 'no N=2 rule'}"
        terms, sets = loop(strict, n2)
        out[name] = {"terms": [[E24[j] for j in x] for x in terms], "maximal": sets}
        print(name, "minimal supports", len(terms), dict(sorted(Counter(map(len, terms)).items())),
              "maximal subsets", len(sets), flush=True)
        if save:
            OUT.write_text(json.dumps(out, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main("--save" in sys.argv)
