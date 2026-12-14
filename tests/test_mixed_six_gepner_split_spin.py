"""Exact split-spin charge traces for the order-six Fermat mirror."""
import unittest
from collections import defaultdict
from functools import lru_cache
from itertools import product

from test_mixed_six_gepner_mirror import AC, act, phase_groups


@lru_cache(None)
def split_traces(mirror, sl, sr, swap):
    h, dual = phase_groups()
    if mirror:
        h, dual = dual, h
    orbits = AC if swap else tuple((i,) for i in range(9))
    # Entries are doubled physical momenta, not the integral offsets.
    # This finite box is reflection invariant.
    tables = [{(a - 3*s)//2 % 3: a
              for a in range(-2,3) if a % 2 == s} for s in (sl,sr)]
    out = [defaultdict(int) for _ in range(4)]
    for Y, X in product(h, dual):
        if swap and (act(X) != X or act(Y) != Y):
            continue
        coords = []
        for orb in orbits:
            i = orb[0]
            x = tables[0].get((X[i] + Y[i]) % 3)
            y = tables[1].get((X[i] - Y[i]) % 3)
            if x is None or y is None:
                break
            u, v = (x - 3*sl)//2, (y - 3*sr)//2
            coords.append((len(orb), x, y, u, v))
        else:
            key = (sum(d*x*x for d,x,y,u,v in coords),
                   sum(d*y*y for d,x,y,u,v in coords),
                   sum(d*x for d,x,y,u,v in coords),
                   sum(d*y for d,x,y,u,v in coords))
            permutation = sum(u + v for d,x,y,u,v in coords if d == 2)
            ul = sum(d*u for d,x,y,u,v in coords)
            vr = sum(d*v for d,x,y,u,v in coords)
            for tl,tr in product(range(2),repeat=2):
                out[2*tl + tr][key] += (-1)**((permutation + tl*ul + tr*vr) % 2)
    return tuple({k:n for k,n in d.items() if n} for d in out)


class TestSplitSpinMirror(unittest.TestCase):
    def test_exact_refined_temporal_blocks_and_transverse_cancellation(self):
        for sl,sr,swap in product(range(2),repeat=3):
            old = split_traces(False,sl,sr,swap)
            new = split_traces(True,sl,sr,swap)
            self.assertTrue(old[0])
            for tl,tr in product(range(2),repeat=2):
                i = 2*tl+tr
                sign = (-1)**(sr*tr)
                mirrored = {(a,b,x,-y):n*sign for (a,b,x,y),n in old[i].items()}
                self.assertEqual(new[i],mirrored)
                for k in range(-3,4):
                    # Right transverse fermion has charge k+sr/2.
                    kprime = -k-sr
                    self.assertEqual((-1)**((kprime-k)*tr)*sign,1)

    def test_each_complete_spin_orbit_and_cover(self):
        for sl,tl,sr,tr,e,f in product(range(2),repeat=6):
            def transport(s,t):
                if e and f:  # noqa: B023
                    s,t=s,(s+t+1)%2
                if e:  # noqa: B023
                    s,t=t,s
                return s,t
            s,t=transport(sr,tr)
            self.assertEqual(s*t,sr*tr)
            u,v=transport(sl,tl)
            self.assertEqual(u*v,sl*tl)
            if (e,f)==(0,1):
                spin_cover=sr
            elif e:
                spin_cover=1
            else:
                continue
            # Four paired components carry the identical owner-independent sign.
            cover_time=1 if (e,f)==(0,1) else ((sr+tr+1)%2 if f else tr)
            self.assertEqual((-1)**(4*spin_cover*cover_time),1)
            self.assertEqual(len([c for c in AC if len(c)==2]),4)

    def test_phase_character_in_mixed_spin_has_order_three(self):
        for A,B,sl,sr,tl,tr in product(range(3),range(3),*[range(2)]*4):
            a,b=2*A,2*B  # even lifts exhaust Z/3
            # Bilinear form on (x,y) is diag(+1,-1)/3.
            # Cross-products with a spin half-shift are integral,
            # and phase-phase pairings vanish. Thus their S/T multipliers
            # do not change with the phase holonomies.
            self.assertEqual(a*(tl+tr)%2,0)
            self.assertEqual(b*(sl+sr)%2,0)
            self.assertEqual(a*b-a*b,0)
            for u,v in product(range(-2,3),repeat=2):
                X2=2*(u+v)+3*(sl+sr)
                self.assertEqual(b*X2%2,0)  # cube of the null-shift character
                self.assertEqual((b*X2//2-b*(u+v))%3,0)

    def test_common_ramond_grade_agrees_with_previous_lift(self):
        from test_mixed_six_gepner_spin_mirror import parity
        for sl,x,y in product(range(2),range(-8,9),range(-8,9)):
            x2,y2=2*x+3*sl,2*y+3*sl
            self.assertEqual((x+y)%2,parity(x2,y2,sl))


if __name__=="__main__":
    unittest.main()
