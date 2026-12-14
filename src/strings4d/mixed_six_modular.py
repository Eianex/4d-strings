"""Arithmetic stabilizer checks for flavored order-six torus seeds."""

from fractions import Fraction
from math import gcd

from sympy import ZZ
from sympy.matrices.normalforms import smith_normal_form

ONE = (1,0,0,1)
S = (0,-1,1,0)
T = (1,1,0,1)
LEFT = {1:{2:2,3:2,6:2}, 2:{1:4,3:6}, 3:{1:6,2:8}}
RIGHT = {1:{1:-2,2:1,6:1}, 2:{3:2}, 3:{1:-2,2:4}}
H_TWIST = tuple(Fraction(x,6) for x in (0,1,2,-3))


def multiply(g,h):
    a,b,c,d = g
    e,f,i,j = h
    return (a*e+b*i,a*f+b*j,c*e+d*i,c*f+d*j)


def inverse(g):
    a,b,c,d = g
    return (d,-b,-c,a)


def stabilizer_certificate(n):
    """Index, number of Schreier generators, and maximal word length."""
    if n not in (2,3,6):
        raise ValueError(n)
    gens = [T,(1,0,-n,1)]
    if n == 6:
        gens.append((-5,2,-18,7))
    if n == 2:
        gens.append((-1,0,0,-1))
    word = gens + [inverse(g) for g in gens]

    def bottom(g):
        return tuple(v % n for v in g[2:])

    reps = {bottom(ONE):ONE}
    frontier = [ONE]
    for g in frontier:
        for x in (S,T):
            h = multiply(g,x)
            if bottom(h) not in reps:
                reps[bottom(h)] = h
                frontier.append(h)
    schreier = {multiply(h,inverse(reps[bottom(h)]))
                for g in frontier for x in (S,T) for h in [multiply(g,x)]}
    assert all(bottom(g) == bottom(ONE) for g in schreier | set(gens))
    distances = {ONE:0}
    shell = {ONE}
    for depth in range(1,4):
        shell = {multiply(g,x) for g in shell for x in word} - distances.keys()
        distances.update({g:depth for g in shell})
    return len(reps),len(schreier),max(distances[g] for g in schreier)


def oscillator_data(frame,c):
    """Eta q-vacuum and exponent steps after matrix with lower-left c."""
    steps = {ell:Fraction(gcd(ell,c)**2,ell) for ell in frame}
    return -sum(m*steps[ell] for ell,m in frame.items())/24,tuple(steps.values())


def even_integral(gram):
    return all(x.is_integer for x in gram) and all(gram[i,i]%2==0 for i in range(gram.rows))


def discriminant_factors(gram):
    return tuple(abs(int(a)) for a in smith_normal_form(gram,domain=ZZ).diagonal() if abs(a)>1)


def untwisted_seed_period(d):
    """Check T on an even lattice with right D4 V/S classes, q^2/2=1/2 mod 1."""
    left,dl = oscillator_data(LEFT[d],0)
    right,dr = oscillator_data(RIGHT[d],0)
    # Right fermion eta^(-4) and unshifted H-class weight 1/2.
    return (left-right+Fraction(1,6)-Fraction(1,2))%1==0 and all(
        x.denominator==1 for x in dl+dr)


def transformed_period(d,gram,shift,primitive_cusp=False):
    """Check the spectral T^n phase termwise at S or the extra primitive cusp.

    shift is h in coordinates of Γ^(g^d); for the primitive cusp, use Γ^g.
    Use support in 3A for the Weil image of the primitive seed at c=3.
    """
    if primitive_cusp and d!=1:
        raise ValueError(d)
    p,c,n = (3,3,2) if primitive_cusp else (d,1,6//d)
    gi = gram.inv()
    multiple = 1
    if primitive_cusp:
        if any(6%d0 for d0 in discriminant_factors(gram)):
            raise ValueError("the primitive finite Fourier support needs exponent dividing six")
        multiple = 3  # orthogonal to the 3-primary radical
    if not even_integral(n*multiple**2*gi):
        return False

    x = p*shift
    if any((n*multiple*t).q != 1 for t in x):
        return False
    h = [n*p*t for t in H_TWIST]
    if any(t.denominator != 1 for t in h) or sum(h)%2:
        return False  # D4 pairs integrally with both V and S.
    left,dl = oscillator_data(LEFT[d],c)
    right,dr = oscillator_data(RIGHT[d],c)
    if any((n*t).denominator!=1 for t in dl+dr):
        return False
    drift = (x*gram*x.T)[0]/2 - sum((p*t)**2 for t in H_TWIST)/2
    return (n*(left-right+Fraction(1,6)-Fraction(1,2)+drift)).is_integer
