"""Which terms of the superpotential are nonzero in the valley (task build-five2).

Valley: on are x0, x++, x+- (five 27), y- (one of the two 27bar), V+ and, optionally, U-+, U--
and the hidden pair D+ D-.  All E6 fields on point along N and nu, the two singlets of the
Standard Model in the 27; they form a doublet of one SU(2) of E6 with a common U(1) charge, so
a term with n27 fields and n27b opposites needs n27 - n27b = 0 (vevs, or one pair 27bar.27),
+3 (two matter fields of 27) or -3 (two of 27bar).
"""

import sys
from collections import Counter

import build_five2_rules as ru

BASE = ("x0", "x++", "x+-", "y-", "V+")
ALL27 = ("x0", "x++", "x+-", "x-+", "x--")


def monomials(on, extra, excess, top):
    """Products of fields that are on (at most top of them) times extra, allowed by all rules."""
    fixed = Counter(extra)

    def grow(i, left, term):
        if i == len(on):
            kinds = Counter()
            for k, n in term.items():
                kinds[ru.FIELDS[k][0]] += n
            if kinds["27"] - kinds["27b"] == excess and sum(term.values()) > 2:
                m = ru.allowed(term)
                if m is not None:
                    yield term, m
            return
        names = on[i].split()
        for n in range(left // len(names) + 1):
            yield from grow(i + 1, left - n * len(names), term + Counter({k: n for k in names}))

    yield from grow(0, top, fixed)


def first(on, extra, excess, top):
    """Shortest terms, as text."""
    got = sorted(
        (sum(t.values()) + m, " ".join(sorted(t.elements())), m)
        for t, m in monomials(on, extra, excess, top)
    )
    return [(n, s, m) for n, s, m in got if n == got[0][0]] if got else []


def lifting(on, top):
    print("terms that could lift the valley, on =", on, "up to", top, "fields that are on")
    got = first(on, (), 0, top)
    print("   all on:", got or "none")
    for k in ru.FIELDS:
        if k in " ".join(on).split() or k in ("Phi", "D+", "D-"):
            continue
        ex = 0
        got = first(on, (k,), ex, top)
        print("  ", k, got[:2] or "none")


def masses(on, top):
    print("mass terms, on =", on)
    for a in ("y+", "y-"):
        for b in ALL27:
            got = first(on, (a, b), 0, top)
            print("  ", a, b, got[:3] or "none")
    for i, a in enumerate(ALL27):
        for b in ALL27[i:]:
            got = first(on, (a, b), 3, top)
            print("  ", a, b, got[:3] or "none")
    for a, b in (("y+", "y+"), ("y+", "y-"), ("y-", "y-")):
        print("  ", a, b, first(on, (a, b), -3, top)[:3] or "none")


if __name__ == "__main__":
    top = (
        int(sys.argv[1]) if len(sys.argv) > 1 else 9
    )  # second argument: how many choices of extra fields
    for extra in ((), ("U-+", "U--"), ("U-+", "U--", "D+ D-"))[: int(sys.argv[2])]:
        lifting(BASE + extra, top + 3)
        masses(BASE + extra, top)
