"""Consecutive periods for the six real marks 0,...,5 (R2378–79)."""
from itertools import combinations, permutations
from math import prod

import sympy as sp
from mpmath.ctx_iv import MPIntervalContext

X = sp.Symbol("x")
A = prod(X-i for i in range(3, 6))


def representatives():
    """Multiply by A after removing the poles at 0,1,2 by exact derivatives."""
    slope = sum(sp.Rational(-1 if i < 3 else 1, 3)/(X-i) for i in range(6))
    for i in range(1, 5):
        row = 1/(X-i)-1/(X-5)
        if i < 3:
            g = 3*prod((X-j)/(i-j) for j in range(3) if j != i)
            row += g.diff(X)+slope*g
        else:
            row /= i-5
        yield sp.Poly(sp.cancel(A*row), X)


def half_moments(iv, endpoint, direction, powers, degree, cutoff=132):
    """Integrate powers of the half-interval coordinate against the positive weight."""
    # The analytic factor f is normalized to f(0)=1 and D f'=N f.
    d, n, denom = sp.S.One, sp.S.Zero, 1
    for i, power in enumerate(powers):
        if i == endpoint:
            continue
        denom *= abs(endpoint-i)**power
        slope = sp.Rational(direction, 2*(endpoint-i))
        factor = 1+slope*X
        n = sp.expand(n*factor-d*slope*power/3)
        d = sp.expand(d*factor)
    d, n = [sp.Poly(p, X) for p in (d, n)]
    coeff = [sp.S.One]
    for k in range(cutoff):
        coeff.append(sum((n.nth(j)-(k-j)*d.nth(j+1))*coeff[k-j]
                         for j in range(min(k+1, 5)))/(k+1))
    # Bound the positive cube root using an integer floor, no floating powers.
    scale = 10**32
    a = powers[endpoint]
    root = int(sp.integer_nthroot((2**a*scale**3)//denom, 3)[0])
    prefactor = iv.mpf([root, root+1])/(2*scale)
    # On |v|=3/2 each of five factors is bounded by 4.
    tail = 9*4**5*(iv.mpf(2)/3)**(cutoff+1)
    result = []
    for j in range(degree+1):
        value = sum(3*c/(3*(k+j+1)-a) for k, c in enumerate(coeff))
        result.append(prefactor*(iv.mpf(int(value.p))/int(value.q)+iv.mpf([-1, 1])*tail))
    return result


def period_rows(iv):
    """Columns are two holomorphic, two conjugate and four reduced forms."""
    polys = (sp.Poly(1, X), sp.Poly(X, X), *representatives())
    rows = []
    for i in range(5):
        row = [iv.mpf(0) for _ in range(8)]
        for endpoint, direction in ((i, 1), (i+1, -1)):
            for dual in (False, True):
                powers = (2, 2, 2, 1, 1, 1) if dual else (1, 1, 1, 2, 2, 2)
                moments = half_moments(iv, endpoint, direction, powers, 4)
                sign = (-1)**sum(j > i for j in (range(3) if dual else range(3, 6)))
                for j, poly in enumerate(polys[:2] if dual else polys):
                    index = j+2 if dual or j >= 2 else j
                    shifted = sp.Poly(poly.as_expr().subs(X, endpoint+direction*X/2), X)
                    for (k,), c in shifted.terms():
                        row[index] += sign*moments[k]*int(c.p)/int(c.q)
        rows.append(row)
    return rows


def determinant(rows):
    return sum((-1)**sum(i > j for i, j in combinations(p, 2))
               *prod(row[j] for row, j in zip(rows, p, strict=True))
               for p in permutations(range(len(rows))))


def period_projection():
    """Cramer bounds on the holomorphic coefficients, fifth interval as control."""
    iv = MPIntervalContext()
    iv.dps = 44
    rows = period_rows(iv)
    basis = [row[:4] for row in rows[:4]]
    det = determinant(basis)
    assert 0 not in det
    solution = iv.matrix(4, 4)
    for i in range(4):
        for j in range(4):
            replaced = [row[:i]+[row[4+j]]+row[i+1:4] for row in rows[:4]]
            solution[i, j] = determinant(replaced)/det
    for j in range(4):
        assert rows[4][4+j] in sum(rows[4][k]*solution[k, j] for k in range(4))
    return iv, solution[:2, :]
