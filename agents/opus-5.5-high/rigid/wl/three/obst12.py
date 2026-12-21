# ruff: noqa  (scratch)
"""Exact version of the model-12 k_Y = 11/3 obstruction (embedding (0, 4), face (4, 7)): every
D-flat support among the 95 Y-neutral SM singlets that leaves exactly the target group contains
a cubic source pair. Branch and bound: state = allowed candidates A; alive(A) from the max-support
LP with an exact Farkas certificate for the rest; a leaf is dead if stab(alive(A)) != target
(exact: no D-flat config within A can break more); otherwise branch on a bad pair (i, j) inside
alive(A): drop i, or drop j. Prints the tree size and every leaf's excluded set."""
import sys, time, pickle
sys.argv = ['pipeline.py', '12', '0']
exec(open(__file__.replace('obst12.py', 'pipeline.py')).read().split('summary = Counter()')[0])
e = embs[0, 4]
F = T.Frame(M, e)
F.index = {q: i for i, q in enumerate(M.fields)}
basis, its = T.items(M, e)
tgt = T.target(3, 1)
S_all = sorted(set(q for q in M.fields if all(M.ip(q, v) == 0 for v in e)))
coords, it2, ineq = F.items((4, 7))
sols, _ = T.hypercharges(it2, tgt, len(coords), ineq=ineq)
Ys = set()
for Sp in T.maximal(sols):
    for p in flats(F, coords, Sp.point(), Sp.directions(), S_all):
        Ys.add(F.y(coords, p))
print('Y points', len(Ys), [2 * M.ip(Y, Y) for Y in Ys], flush=True)
res = []
for Y in Ys:
    C = [q for q in S_all if M.ip(q, Y) == 0]
    target = T.stabiliser(M, e, C)
    ok, alive, h = T.d_flat_support(M, C, None)
    print('cand', len(C), 'alive', len(alive), 'target', target, 'stab(alive)', T.stabiliser(M, e, alive))
    n = len(C)
    bad = set()
    for i in range(n):
        for j in range(i, n):
            q = tuple(-(x + y) for x, y in zip(C[i], C[j]))
            if q in fset and rules([q, C[i], C[j]]) == 'pass':
                bad.add((i, j))
    print('bad pairs', len(bad), 'self', sum(i == j for i, j in bad), flush=True)
    leaves, nodes = [], [0]

    def rec(excl):
        nodes[0] += 1
        A = [i for i in range(n) if i not in excl]
        ok, al, hh = T.d_flat_support(M, [C[i] for i in A], None)
        ali = [i for i in A if C[i] in set(al)]
        st = T.stabiliser(M, e, [C[i] for i in ali]) if ali else None
        if st != target:
            forced = [i for i in A if i not in ali]
            leaves.append((tuple(sorted(excl)), tuple(ali), st, hh is not None or not forced))
            return
        bp = next(((i, j) for i, j in sorted(bad) if i in ali and j in ali), None)
        if bp is None:
            leaves.append((tuple(sorted(excl)), tuple(ali), st, 'FEASIBLE'))
            print('FEASIBLE support', ali, flush=True)
            return
        i, j = bp
        rec(excl | {i})
        if j != i:
            rec(excl | {j})

    rec(frozenset())
    print('nodes', nodes[0], 'leaves', len(leaves), 'all certified', all(l[3] is True for l in leaves),
          'feasible', sum(l[3] == 'FEASIBLE' for l in leaves), f'{time.time()-t0:.0f}s', flush=True)
    res.append(dict(Y=Y, C=C, bad=sorted(bad), leaves=leaves, target=target))
pickle.dump(res, open(HERE / 'obst12.pkl', 'wb'))
