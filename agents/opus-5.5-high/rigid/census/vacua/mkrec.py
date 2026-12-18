# ruff: noqa  (scratch)
"""Turn the integer-charge hits of top_K0.pkl into hyp-style records (hyp_<tag>_K0.pkl)."""
import pickle
from cv import *
top = pickle.load(open(str(HERE / 'top_K0') + '.pkl', 'rb'))
for tag in ('A54D4_23', 'A38_9'):
    name, pi, a = MODELS[tag]
    X = Census(name, pi, a); M = X.M
    recs = []
    for r in top:
        if (r[0], r[1], r[3]) != (name, pi, a) or r[8] != 0:
            continue
        ei = X.emb_class.index(r[4]); e = X.embs[ei]; Y = r[11]
        S_all = sorted(set(q for q in M.fields if all(M.ip(q, v) == 0 for v in e)))
        Cn = [q for q in S_all if M.ip(q, Y) == 0]
        ok, alive, _ = T.d_flat_support(M, Cn, None)
        recs.append(dict(emb=ei, free=(), Y=Y, kY=2 * M.ip(Y, Y), cand=len(Cn), alive=alive, sm=True,
                         D=T.stabiliser(M, e, alive)))
        print(tag, r[4], 'emb', ei, 'k_Y', recs[-1]['kY'], 'cand', len(Cn), 'alive', len(alive), recs[-1]['D'])
    pickle.dump(recs, open(str(HERE / f'hyp_{tag}_K0') + '.pkl', 'wb'))
