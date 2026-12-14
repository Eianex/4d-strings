"""Exact character orbits and spectra of faithful SU(3) 6–3–2 actions."""

from itertools import combinations_with_replacement, product
from unittest import TestCase

from test_mixed_six_nonabelian_cover import A6, ZERO, affine_quotient, plus, reduce
from test_mixed_six_peer_controls import _apply, _dot


def census(a,b):
    # Characters of the translation quotient, expressed as exponent vectors
    # modulo six before quotienting. Rotation pulls back each character.
    red,_ = affine_quotient(a,b)
    ideal = [v for v in red if red[v]==ZERO]
    chars = [w for w in red if all(_dot(v,w)%6==0 for v in ideal)]
    dual = list(zip(*A6, strict=False))
    output = []
    for ws in combinations_with_replacement(chars,3):
        if plus(plus(*ws[:2]),ws[2]) != ZERO:
            continue
        if sorted(reduce(_apply(w,dual)) for w in ws) != list(ws):
            continue
        if any(v != ZERO and all(_dot(v,w)%6==0 for w in ws)
               for v in set(red.values())):
            continue
        output.append(ws)
    return output


class SU3Triangle(TestCase):
    def test_only_three_translation_types_have_faithful_weight_sets(self):
        got = {(a,b):census(a,b) for a,b in product(range(2),range(3))}
        self.assertEqual({k:len(v) for k,v in got.items()},
                         {(0,0):1,(0,1):1,(0,2):0,(1,0):1,(1,1):0,(1,2):0})
        even_weights = got[(1,0)][0]
        self.assertTrue(all(w!=ZERO and plus(w,w)==ZERO for w in even_weights))
        # For this orbit r^3 is central and scalar ±1. det=1 forces +1.
        self.assertEqual([sign for sign in (-1,1) if sign**3==1],[1])

    def test_noncommuting_embedding_phases(self):
        # Exponents are in zeta units. r^2 is omega^c on the paired
        # translation weights. The third eigenvalue is fixed by det r.
        reps = []
        for c in range(3):
            block = (c,c+3)
            line = (-sum(block))%6
            r = tuple(sorted(block+(line,)))
            if all(2*x%6==0 for x in r):
                continue
            b = tuple(sorted((2*(c+1)%6,2*(c-1)%6,2*c%6)))
            self.assertEqual(b,(0,2,4))
            self.assertEqual((3-line)%6,2*c%6)
            self.assertEqual(sum(r)%6,0)
            reps.append(r)
        self.assertEqual(reps,[(1,1,4),(2,5,5)])

    def test_cyclic_spectra_without_local_supersymmetry_assumptions(self):
        out = set()
        for w in combinations_with_replacement(range(6),3):
            if sum(w)%6 or any(all(k*x%6==0 for x in w) for k in (2,3)):
                continue
            out.add(min(w,tuple(sorted(-k%6 for k in w))))
        self.assertEqual(out,{(0,1,5),(1,2,3),(1,1,4)})
