"""Conditional one-loop update of High R6040 with the absolute threshold.

Inputs are the converged numerical integrals from
opus_e6_orbit0_plane3_threshold_absolute and threshold_fixed_orbits.
Local interpolation only around V=63.6. Preserves High's tree string/
Planck relation and R6019 mass assumptions. Not a full loop vacuum.
"""
import math
import mpmath as mp
from scipy.optimize import root
# High's published R6019 one-loop equations.
from e6_scales import INV,SM,MZ,R6019,b


def f(V):
    t=mp.mpf(V)/mp.sqrt(3)
    return 6/5*sum(mp.log(mp.jtheta(3,0,mp.exp(-mp.pi*u))**2/
                         (2*mp.jtheta(2,0,mp.exp(-mp.pi*u))*mp.jtheta(4,0,mp.exp(-mp.pi*u))))
                  for u in (t,3*t))


def run(ms):
    d=b(R6019);gap=INV-SM/(2*math.pi)*math.log(ms/MZ)
    t=2*math.pi*(gap[1]-gap[2])/((d-SM)[1]-(d-SM)[2])
    return ms*math.exp(-t),gap-(d-SM)/(2*math.pi)*t


def delta2(V):
    assert 63<=V<=64.5
    # cutoff 7/20 at V63.5,63.6,64 and stable fixed-orbit quadrature.
    rate=(80.2148708567814-79.54658010210261)/.5
    return (79.68023070961577+rate*(V-63.6)-3.30365-1.92522)/(2*math.pi)


def main():
    mp.mp.dps=35
    def eq(z):
        ms=math.exp(z[0]);V=z[1];msoft,x=run(ms)
        a2=x[1]-delta2(V)
        return [math.log(ms/(5.27e17*math.sqrt(8*math.pi/a2))),
                x[0]-x[1]-(.031-f(V)/(4*mp.pi))]
    sol=root(eq,[math.log(4.9e17),63.6])
    assert sol.success
    Ms=math.exp(sol.x[0]);V=sol.x[1];msoft,x=run(Ms)
    a2=x[1]-delta2(V)
    loop=V/(4*math.sqrt(3)*a2)
    print("V",V,"Ms",Ms,"msoft",msoft,"alpha_run",x,"tree alpha2^-1",a2,
          "absolute delta alpha2",delta2(V),"tree gauge gs",math.sqrt(8*math.pi/a2),
          "grav,vector",Ms*math.sqrt(2/V),Ms/math.sqrt(2*V),
          "correction/tree",delta2(V)/a2,"6D NDA",loop,"times C_A=3",3*loop,
          "times summed hyper T=18",18*loop)


if __name__=="__main__":
    main()
