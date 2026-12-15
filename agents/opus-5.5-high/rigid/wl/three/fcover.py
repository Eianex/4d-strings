# ruff: noqa
"""Pure combinatorics: is there a set of candidates with no cubic-source pair (twist, H, block)
breaking every root outside SU(3) x SU(2) x SU(3)_hid?  Exact search (independent-set cover)."""
import sys
exec(open(__file__.replace('fcover.py', 'fsearch.py')).read().split("rng = random.Random")[0])
keep = set(r for r in M.roots if all(M.ip(r, q) == 0 for q in C))
brk = [r for r in M.roots if r not in keep]
covers = {}
for rt in brk:
    idx = frozenset(i for i in range(n) if M.ip(rt, C[i]) != 0)
    covers[idx] = rt
sets = sorted(covers, key=len)
print('distinct root covers', len(sets), 'smallest sizes', [len(s) for s in sets[:8]])
nb = {i: set() for i in range(n)}
for i, j in bad:
    if i != j: nb[i].add(j); nb[j].add(i)
selfb = {i for i, j in bad if i == j}
sys.setrecursionlimit(10000)
nodes = [0]
def rec(chosen, banned, k):
    nodes[0] += 1
    # first cover not hit
    for s in sets:
        if not (s & chosen):
            break
    else:
        return chosen
    opts = [i for i in s if i not in banned]
    for idx, i in enumerate(opts):
        r = rec(chosen | {i}, banned | nb[i] | set(opts[:idx]), k + 1)
        if r: return r
    return None
r = rec(frozenset(), frozenset(selfb), 0)
print('cover without cubic pairs:', sorted(r) if r else None, 'nodes', nodes[0])
