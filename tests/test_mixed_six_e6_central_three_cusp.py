"""An exact stable primitive Narain polarization for the central-three rotation."""

from unittest import TestCase

from test_mixed_six_e6_central_three import A2, E6, Q, graph
from test_mixed_six_peer_controls import _apply, _diag, _dot, _mul, _rank, _unit, _weyl

W0 = _weyl((2,3,4,1))
W2 = _weyl((0,2,3,4,5),True)
W3 = _weyl((0,2,4,5,1),True)
WR = _weyl(tuple(range(6)))
RR = _mul(WR,WR)
GL = _diag(E6,A2,A2,E6,E6)
GR = E6
ACTION = _diag(W0,_unit(2),_unit(2),W2,W3,RR)
FORM = _diag(GL,[tuple(-x for x in row) for row in GR])
FIRST = ((0,0,1,1,0,0),(1,0,2,2,1,0),(1,0,0,0,1,0))
RIGHT = ((0,1,0,0,0,0),(1,0,1,0,-1,-1),(1,0,0,0,1,0))
CUSP_ACTION = _diag(((0,1),(-1,1)),((0,1),(-1,1)),((0,1),(-1,-1)))
MATCHED_GRAM = _diag(((2,1),(1,2)),((4,2),(2,4)),((4,-2),(-2,4)))


def split_basis():
    left, right = [], []
    for i,(l,r) in enumerate(zip(FIRST,RIGHT,strict=True)):  # noqa: E741
        w = W0 if i==0 else W2
        a = 0 if i==0 else 10
        for v in (l,_apply(l,w)):
            left.append((0,)*a+v+(0,)*(16-a))
        right.extend((r,_apply(r,RR)))
    return left,right


def cusp_rows():
    l,r = split_basis()  # noqa: E741
    return [a+b for a,b in zip(l,r,strict=True)]


def gram(a,b,g):
    return [[_dot(x,_apply(y,g)) for y in b] for x in a]


def det(a):
    rows = [list(map(Q,v)) for v in a]
    out = Q(1)
    for i in range(len(rows)):
        j = next((j for j in range(i,len(rows)) if rows[j][i]),None)
        if j is None:
            return 0
        if i!=j:
            rows[i],rows[j] = rows[j],rows[i]
            out = -out
        f = rows[i][i]
        out *= f
        for j in range(i+1,len(rows)):
            m = rows[j][i]/f
            rows[j] = [x-m*y for x,y in zip(rows[j],rows[i],strict=True)]
    return out


class CentralThreeCusp(TestCase):
    def test_exact_matching_planes_and_opposite_null_graph(self):
        l,r = split_basis()  # noqa: E741
        self.assertEqual(gram(l,l,GL),list(map(list,MATCHED_GRAM)))
        self.assertEqual(gram(r,r,GR),list(map(list,MATCHED_GRAM)))
        self.assertEqual(det(r),12)
        p = cusp_rows()
        q = [a+tuple(-x for x in b) for a,b in zip(l,r,strict=True)]
        self.assertEqual(_mul(p,ACTION),_mul(CUSP_ACTION,p))
        self.assertEqual(_mul(q,ACTION),_mul(CUSP_ACTION,q))
        self.assertEqual(gram(p,p,FORM),[[0]*6 for _ in range(6)])
        self.assertEqual(gram(q,q,FORM),[[0]*6 for _ in range(6)])
        self.assertEqual(gram(p,q,FORM),[[2*x for x in row] for row in MATCHED_GRAM])
        self.assertEqual(_rank(p+q),12)
        x = p[0]
        orbit = set()
        for _ in range(6):
            orbit.add(x)
            x = _apply(x,ACTION)
        self.assertEqual((len(orbit),x),(6,p[0]))

    def test_primitivity_in_the_glued_integral_lattice(self):
        e = _unit(28)
        glue_l,glue_r = tuple(graph().items())[-1]
        glue = sum(glue_l,())+glue_r
        partners = [e[i] for i in (1,13,14,24,26)]+[glue]
        mat = gram(cusp_rows(),partners,FORM)
        self.assertEqual(mat,[[-1,0,0,0,0,-1],[-1,0,0,1,1,0],[0,1,0,-1,1,0],
                              [0,0,-1,-1,0,0],[0,-1,2,1,-2,0],[0,2,-1,-2,1,-4]])
        self.assertEqual(det(mat),-1)
        # Entire final left E6 embeds isometrically in the quotient.
        roots = [(0,)*16+z+(0,)*6 for z in _unit(6)]
        self.assertEqual(gram(roots,cusp_rows(),FORM),[[0]*6 for _ in range(6)])
        self.assertEqual(gram(roots,roots,FORM),list(map(list,E6)))


    def test_prime_fixed_loci_and_their_intersection_allow_deformations(self):
        left = _diag(W0,_unit(2),_unit(2),W2,W3)
        def traces(w,n):
            x = _unit(len(w))
            out = []
            for _ in range(n):
                out.append(sum(r[i] for i,r in enumerate(x)))
                x = _mul(x,w)
            return out
        tl,tr = traces(left,6),traces(RR,6)
        self.assertEqual((tl,tr),([22,0,4,6,4,0],[6,1,-3,-2,-3,1]))
        inv = lambda step: sum(tl[i]*tr[i] for i in range(0,6,step))//(6//step)  # noqa: E731
        self.assertEqual([inv(i) for i in (3,2,1)],[60,36,16])
