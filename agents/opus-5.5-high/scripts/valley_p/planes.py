import numpy as np, sympy as sp, e6_model_p as mp
def shifted(c,plane,y2):
    g=c.par.form; y2=sp.Rational(y2); w1,w2=plane.row(0),plane.row(1)
    null=sp.Matrix([list(map(int,c.null))])*c.nb
    x=w1+(-1/y2-(w1*g*w1.T)[0])/2/(w1*g*null.T)[0]*null
    return sp.Matrix.vstack(x,w2)
