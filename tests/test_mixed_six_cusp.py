from sympy import Matrix, diag, eye, zeros

from strings4d.mixed_six_cusp import (
    RIGHT_ACTION,
    RIGHT_METRIC,
    cusp_graph,
    quotient_rows,
    root_components,
    root_rows,
    saturate,
)


def test_cusp_graph_is_rational_equivariant_isometry():
    c2, c6 = (0,1), (2,3,4,5,6,7)
    a = eye(24)
    for c in (c2,c6):
        for i,j in zip(c,c[1:]+c[:1], strict=False):
            a[i,i], a[i,j] = 0,1
    w = cusp_graph(c2,c6)
    right = w[:,24:]
    left = w[:,:24]
    assert right.det() != 0
    assert w * diag(eye(24)/8,-RIGHT_METRIC) * w.T == zeros(6)
    assert left * a == right * RIGHT_ACTION * right.inv() * left
    assert (right*RIGHT_ACTION**2*right.inv()).trace() == 0


def test_saturation_and_quotient_control():
    u = Matrix([[0,1],[1,0]])
    a2 = Matrix([[2,-1],[-1,2]])
    gram = diag(u,u,a2)
    w = saturate(Matrix([[2,0,0,0,0,0],[1,0,3,0,0,0]])/7)
    assert w.rows == 2
    q = quotient_rows(gram,w)
    assert q * gram * w.T == zeros(2)
    gauge = q * gram * q.T
    assert gauge.det() == 3
    assert root_components(gauge,root_rows(gauge)) == ((6,2),)
