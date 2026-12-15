# ruff: noqa
"""Randomised maximal independent sets (no conflict, no cubic source pair) among the 217
candidates of the k_Y = 5/3 vacuum; keep those whose D-flat part leaves exactly SM x SU(3)_hid."""
import sys, pickle, time, random
from collections import Counter
TRIALS = int(sys.argv[1]) if len(sys.argv) > 1 else 300
sys.argv = ['pipeline.py', '12', '0']
exec(open(__file__.replace('hl_greedy.py', 'pipeline.py')).read().split('summary = Counter()')[0])
e = embs[0, 4]
H_ = pickle.load(open(HERE / 'hl.pkl', 'rb'))
Y, C = H_['Y'], H_['alive']
n = len(C)
target = (6, 2, 1, (2, 6, 6))
bad = [(i, j) for i in range(n) for j in range(i, n)
       if (q := tuple(-(x + y) for x, y in zip(C[i], C[j]))) in fset and rules([q, C[i], C[j]]) == 'pass']
conf = [(i, j) for i in range(n) for j in range(i + 1, n)
        if tuple(x - y for x, y in zip(C[i], C[j])) in rs and twist[C[i]] == twist[C[j]] and hmom[C[i]] == hmom[C[j]]]
selfb = {i for i, j in bad if i == j}
adj = {i: set() for i in range(n)}
for i, j in bad + conf:
    if i != j: adj[i].add(j); adj[j].add(i)
print('bad', len(bad), 'self', len(selfb), 'conf', len(conf), flush=True)
rng = random.Random(0)
best = Counter(); found = []
for trial in range(TRIALS):
    order = [i for i in range(n) if i not in selfb]; rng.shuffle(order)
    S = []
    for i in order:
        if not adj[i] & set(S): S.append(i)
    ok, alive, h = T.d_flat_support(M, [C[i] for i in S], None)
    st = T.stabiliser(M, e, alive) if ok and alive else None
    best[st] += 1
    if st == target:
        found.append([C.index(a) for a in alive])
        print('FOUND trial', trial, len(alive), flush=True)
        break
print(best.most_common(8))
pickle.dump(found, open(HERE / 'hl_greedy.pkl', 'wb'))
