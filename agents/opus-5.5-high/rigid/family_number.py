# ruff: noqa  -- scratch scan script (notes/rigid-family-number.md)
"""Family number of every chiral orbit of level-matched order-6 central shifts of the rigid A8^3
model: for each orbit representative, the net chiral content N (virtual G-representation), and
for every embedding of SU(3) x SU(2) in the factors N uses, the (3,2) multiplicity n, whether
the coloured content is exactly n families, and whether the embedding passes the vev test
(every non-SM factor that the embedding touches can be broken by an SM-singlet component of some
massless field). Uses the helpers of tests/test_rigid_family_number.py; fields come from
local/scratch/famnum/reps.pkl (written by the dump scripts) if present.

  python family_number.py dump                 compute and cache the fields of every representative
  python family_number.py CLS [CLS ...]        (I Ib II IIb IIc IId IV V Ve Vf VI VIb VII VIIb)
"""
import os
import pickle
import sys
import time
from collections import Counter
from fractions import Fraction as F

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
sys.path.insert(0, os.path.join(ROOT, 'tests'))
import test_rigid_family_number as T  # noqa: E402

REPS = os.path.join(ROOT, 'local', 'scratch', 'famnum', 'reps.pkl')
# one representative per chiral orbit of level-matched order-6 central shifts (up to d in I*, sign);
# Ve = V + e and Vf = V + f are two other members of the class-V orbit (controls)
SHIFTS = {
    'I': (0,) * 10 + (3, 1, 2, 3, 4, 5, 0, 0, 2, 0, 2, 0),
    'Ib': (2, 4, 2, 5, 4, 0, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 2, 4, 4, 0),
    'II': (0, 0, 0, 3) + (0,) * 7 + (1, 2, 3, 4, 5, 0, 0, 2, 0, 2, 0),
    'IIb': (0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 3, 2, 4, 0, 2, 4, 0, 0, 1, 0, 4, 0),
    'IIc': (2, 4, 2, 2, 4, 0, 0, 0, 0, 0, 3, 3, 0, 3, 0, 3, 0, 0, 2, 4, 4, 0),
    'IId': (2, 4, 2, 5, 4, 0, 0, 0, 0, 0, 0, 3, 0, 3, 0, 3, 0, 0, 2, 4, 4, 0),
    'IV': (2, 4, 2, 5, 4, 0, 0, 0, 0, 0, 0, 5, 4, 3, 2, 1, 0, 0, 0, 4, 2, 0),
    'V': (2, 4, 2, 5, 4, 0, 0, 0, 0, 0, 0, 1, 2, 3, 4, 5, 0, 0, 1, 4, 0, 0),
    'Ve': (2, 4, 2, 5, 4, 0, 0, 0, 0, 0, 0, 1, 2, 3, 4, 5, 0, 1, 1, 4, 2, 0),
    'Vf': (2, 4, 2, 5, 4, 0, 0, 0, 0, 0, 0, 1, 2, 3, 4, 5, 0, 0, 4, 4, 0, 0),
    'VI': (2, 4, 2, 2, 4, 0, 0, 0, 0, 0, 3, 1, 2, 3, 4, 5, 0, 0, 1, 4, 0, 0),
    'VIb': (2, 4, 2, 5, 4, 0, 0, 0, 0, 0, 3, 4, 2, 0, 4, 2, 0, 0, 1, 4, 0, 0),
    'VII': (2, 4, 2, 2, 4, 0, 0, 0, 0, 0, 3, 5, 4, 3, 2, 1, 0, 0, 0, 4, 2, 0),
    'VIIb': (2, 4, 2, 5, 4, 0, 0, 0, 0, 0, 3, 2, 4, 0, 2, 4, 0, 0, 0, 4, 2, 0),
}


def dump():
    from strings4d.niemeier_e6_shift import shift_counts
    from strings4d.z6ii_flat import left_handed_with_r
    import test_rigid_non_chiral as rnc
    os.makedirs(os.path.dirname(REPS), exist_ok=True)
    out = pickle.load(open(REPS, 'rb')) if os.path.exists(REPS) else {}
    _, sh = rnc._rigid_model()
    for c, a in SHIFTS.items():
        if c not in out:
            out[c] = (a, dict(left_handed_with_r({k: shift_counts(sh, a, k) for k in (1, 2, 3)})))
            pickle.dump(out, open(REPS, 'wb'))
            print(c, sum(out[c][1].values()), flush=True)


D = pickle.load(open(REPS, 'rb')) if os.path.exists(REPS) else {}


def fields(cls):
    a, f = D[cls]
    out = Counter()
    for (q, t, _), n in f.items():
        out[(tuple(F(int(x.p), int(x.q)) for x in q), int(t))] += n
    return a, out


def pr(rep):
    cn = {(0, 0): '1', (1, 0): '3', (0, 1): '3b', (2, 0): '6', (0, 2): '6b'}
    s = '+'.join(f'({cn[c]},{k})' for c, k in rep if (c, k) != ((0, 0), 1))
    return s or '-'


def tier(emb):
    """A: regular (one colour triplet, one weak doublet); B: one colour triplet, weak SU(2)
    diagonal over several doublets; C: anything else (diagonal colour, triplets, (3,2) or 6)."""
    pieces = [(c, k) for r in emb for c, k in r if (c, k) != ((0, 0), 1)]
    col = [p for p in pieces if p[0] != (0, 0)]
    weak = [p for p in pieces if p[1] > 1]
    if any(p not in {((1, 0), 1), ((0, 1), 1), ((0, 0), 2)} for p in pieces) or len(col) != 1:
        return 'C'
    return 'A' if len(weak) == 1 else 'B'


def main(classes):
    for cls in classes:
        a, f = fields(cls)
        net = T._net_irreps(f)
        content = T._content_irreps(f)
        t0 = time.time()
        stats, fam = Counter(), Counter()
        examples = {}
        for emb in T._embeddings(net):
            n, ok = T._family_number(net, emb)
            stats[abs(n)] += 1
            if ok:
                blocked = T._blocked_factors(content, emb)
                key = (tier(emb), abs(n), not blocked)
                fam[key] += 1
                examples.setdefault(key, (emb, blocked))
        print(f'== {cls} {a} fields {sum(f.values())} ({time.time() - t0:.0f}s)')
        print('   net N:', {T._name(lab): m for lab, m in sorted(net.items()) if m > 0})
        print('   |n| over all embeddings:', dict(sorted(stats.items())))
        print('   family-type (tier, |n|, passes vev test): count', dict(sorted(fam.items())))
        for k, (emb, bl) in sorted(examples.items()):
            if k[0] == 'C' and k[1] != 3:
                continue
            print(f'     e.g. {k}:', ' | '.join(pr(r) for r in emb), ' blocked factors', bl)
        sys.stdout.flush()


if __name__ == '__main__':
    if sys.argv[1:] == ['dump']:
        dump()
    else:
        main(sys.argv[1:])
