"""Exact charge protection for one 6–3–2 tensor on the central cusp ray."""

from collections import Counter
from unittest import TestCase

from test_mixed_six_e6_central_three import DS, E6, MIN, H, census, energy72, phase
from test_mixed_six_e6_central_three_cusp import ACTION, RR, W2, split_basis
from test_mixed_six_peer_controls import Q, _apply, _dot, _mul, _rank, _unit

PROTECTED_WITNESS = (
    (((-3,1,1,1,1,-3),(0,0),(0,0),(-5,3,1,1,1,-5),(-4,2,2,0,2,-4)),
     ((0,-4,-4,8,-4,0),(0,0),(0,0),(2,0,2,-4,2,2),(4,-2,-2,0,-2,4)),
     ((3,3,3,-9,3,3),(0,0),(0,0),(3,-3,-3,3,-3,3),(0,0,0,0,0,0))),
    ((1,-5,1,1,1,1),(2,2,-4,2,-4,2),(-3,3,3,-3,3,-3)),
)


def powmat(a,k):
    b = _unit(len(a))
    for _ in range(k):
        b = _mul(b,a)
    return b


def sub(a,b):
    return [tuple(x-y for x,y in zip(u,v,strict=True)) for u,v in zip(a,b,strict=True)]


class CentralThreeCuspYukawa(TestCase):
    def test_only_the_order_three_pair_can_supply_boosted_zero_modes(self):
        l,r = split_basis()  # noqa: E741
        movers = [x+(0,)*6 for x in l]+[(0,)*22+x for x in r]
        rs = []
        for k in (1,2,3):
            ak = powmat(ACTION,k)
            rs.append(_rank(sub(_mul(movers,ak),movers)))
        self.assertEqual(rs,[12,12,8])
        fixed = movers[4:6]+movers[10:12]
        self.assertEqual(_mul(fixed,powmat(ACTION,3)),fixed)
        # Both left and right active fixed planes sit in a six-boson block
        # with four real half twists (ground weight 4/16).
        for w in W2,RR:
            self.assertEqual(_rank(sub(powmat(w,3),_unit(6))),4)

    def test_projected_cubic_can_saturate_both_half_twisted_blocks(self):
        _,witnesses = census()
        self.assertIn(PROTECTED_WITNESS,witnesses)
        left,right = PROTECTED_WITNESS
        self.assertEqual(tuple(phase(k,l,r) for k,(l,r) in enumerate(zip(left,right, strict=False),1)),(0,0,0))  # noqa: E501, E741
        self.assertEqual(tuple(tuple(energy72(z,d) for z,d in zip(l,DS, strict=False)) for l in left),  # noqa: E501, E741
                         ((14,0,0,34,24),(32,0,0,16,24),(54,0,0,18,0)))
        self.assertEqual(energy72(right[2], DS[0]),18)
        self.assertEqual(_dot(H[2],H[2])/2+Q(18,72),Q(1,2))
        count = Counter(energy72(l[2][3],DS[3]) == MIN[3][2]
                        for l,_ in witnesses)  # noqa: E741
        self.assertEqual(count,{True:18,False:54})

    def test_fixed_duals_do_not_exclude_the_previous_momentum_shells(self):
        a,b = (1,0,0,0,1,0),(0,0,1,0,0,1)
        self.assertEqual(_mul((a,b),powmat(W2,3)),[a,b])
        # ((a+b)/2) in A2(2)^* has norm 1, not forbidden.
        g = tuple(tuple(_dot(_apply(x,E6),y) for y in (a,b)) for x in (a,b))
        v = (Q(1,2),Q(1,2))
        self.assertEqual(_apply(v,g),(1,1))
        self.assertEqual(_dot(v,_apply(v,g)),1)
        # One fundamental weight of A2 has norm 2/3.
        u = (Q(2,3),Q(-1,3))
        self.assertEqual(_apply(u,((2,1),(1,2))),(1,0))
        self.assertEqual(_dot(u,(1,0)),Q(2,3))
