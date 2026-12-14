"""Purely left g² fibres for the neutral order-two leg of tilted Z6-II."""

from fractions import Fraction
from itertools import product

from sympy import Matrix, diag, eye

# Data obtained by integral right-kernel and exact LLL on the class-1728 model.
# The shared F2 coordinates are those of mixed_six_z6ii.symmetric_block_norm.
GRAM3 = (
    (4,-1,-1,-2,2,2,-2,2,-2,-2),
    (-1,4,2,1,-2,-2,-1,-2,2,2),
    (-1,2,4,2,-1,-1,1,-2,2,0),
    (-2,1,2,4,-2,-2,2,-2,1,1),
    (2,-2,-1,-2,4,1,-1,2,-1,-2),
    (2,-2,-1,-2,1,4,-1,1,-1,-1),
    (-2,-1,1,2,-1,-1,4,0,1,0),
    (2,-2,-2,-2,2,1,0,4,-2,-1),
    (-2,2,2,1,-1,-1,1,-2,4,2),
    (-2,2,0,1,-2,-1,0,-1,2,4),
)
PROJECT2 = (
    (2,0,0,0,0,0),(0,-1,1,0,0,0),(0,-1,0,1,1,0),(-1,0,0,0,1,0),
    (1,0,-1,0,-1,1),(1,0,-1,1,0,0),(-1,0,0,0,1,0),(1,0,0,0,-1,0),
    (-1,0,0,1,0,1),(-1,0,1,0,-1,1),
)
SHIFT3 = {
    (-1,1,1):(1,0,2,2,0,0,2,2,0,2),
    (-1,1,-1):(0,0,2,2,1,0,1,0,0,0),
    (1,1,1):(2,2,2,2,1,1,0,2,2,2),
    (1,1,-1):(1,2,2,2,2,1,2,0,2,0),
}
SHIFT3.update({tuple(-s for s in signs):tuple(-x%3 for x in center)
               for signs,center in SHIFT3.copy().items()})


def projection(vector):
    return tuple(sum(Fraction(x)*PROJECT2[j][i]/2 for j,x in enumerate(vector))
                 for i in range(6))


def pure_left_action():
    """On g²-fixed directions, g flips precisely the part not in I."""
    f2 = diag(*(Matrix([[4,2],[2,4]])/3 for _ in range(3)))
    project = Matrix(PROJECT2)/2
    included = f2*project.T*(Matrix(GRAM3)/3).inv()
    assert included*project == eye(6)
    return 2*project*included-eye(10)


def shifted_shell(signs, bound=Fraction(2,3)):
    """Enumerate all points of P+2h with p² <= bound using rational LDL."""
    if signs not in set(product((-1,1),repeat=3)):
        raise ValueError("use a nontrivial chiral sign triple")
    shift = tuple(Fraction(x,3) for x in SHIFT3[signs])
    low,d = (Matrix(GRAM3)/3).LDLdecomposition()
    lower = [tuple(Fraction(x) for x in row) for row in low.tolist()]
    diag_ = tuple(Fraction(d[i,i]) for i in range(10))
    x = [Fraction(0)]*10

    def visit(i,partial):
        if i < 0:
            yield tuple(x),partial
            return
        tail = sum(lower[j][i]*x[j] for j in range(i+1,10))
        center = -shift[i]-tail
        floor = center.numerator//center.denominator
        for edge,step in ((floor,-1),(floor+1,1)):
            a = edge
            while (new := partial+diag_[i]*(a-center)**2) <= bound:
                x[i] = a+shift[i]
                yield from visit(i-1,new)
                a += step

    return tuple(visit(9,Fraction(0)))


def oscillator_multiplicities():
    """g phases of the one-half left oscillators in the g³ sector."""
    m = {1:0,3:0,5:0}
    for d in (1,2,3,6):
        for j in range(d):
            r = 6*j//d
            if r in m:
                m[r] += 2
    return m
