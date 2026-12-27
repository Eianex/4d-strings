"""Finite-volume numerical kinetic-block diagnostic for rank7 U(1)^4.

Each hidden diagonal and polarization is integrated by the absolute
threshold verifier. V-dependent differences only, no charged-vev or
soft threshold. The Y/first-hidden subblock is independently exact.
"""
import argparse
from itertools import combinations_with_replacement
import numpy as np
from scipy.linalg import eigvalsh
import sympy as sp
from opus_e6_orbit0_W5_physical import frame
from opus_e6_orbit0_W5_light import spectrum,pick
from opus_e6_orbit0_rank7_support import S
from opus_e6_orbit0_plane3_threshold_absolute import coeffs,integrate
from opus_e6_orbit0_plane3_matching import f


def verify(FR,M,cut,Rcut):
    G,Q,H,Lf,Rf,K=FR
    F=spectrum(M);ni=pick(F,(0,0),0,0);N=[F[i][4] for i in ni]
    basis=sp.Matrix([N[j] for j in S]).T
    V=sp.Matrix([list(a[:2])+[a[2],2*a[2],0,0]+list(a[3:])
                 for a in map(list,basis.T.nullspace())])
    zg=(Lf*G*Lf.T).inv()
    y=sp.Matrix([[0,0,sp.Rational(1,6),sp.Rational(1,3),0,0,sp.Rational(1,3),
                  -sp.Rational(2,3),sp.Rational(2,3),-1,-1,1,-1,1]])
    g=V*zg*V.T;yn=(y*zg*y.T)[0]
    YY=y*zg*V.T*g.inv()
    H=(sp.eye(4)-(V*zg*y.T)*YY/yn)*V
    H=sp.Matrix.vstack(*[H.row(j) for j in H.T.rref()[1]])
    hg=H*zg*H.T
    r=[sp.Matrix([[-1,0,-1,-1],[0,-1,0,1]]),
       sp.Matrix([[-1,0,0,1],[0,-1,1,0]])]
    dat=coeffs(FR,cut)
    col1=integrate(dat,r[0],sp.Integer(1),Rcut)
    col64=integrate(dat,r[0],sp.Integer(64),Rcut)
    col=float(sum(col64-col1))
    D=np.zeros((2,3,3))
    for i,j in combinations_with_replacement(range(3),2):
        v=H.row(i) if i==j else H.row(i)+H.row(j)
        norm=(v*zg*v.T)[0];data=coeffs(FR,cut,list(v))
        rf=integrate(data,r[0],sp.Integer(1),Rcut)
        for k,N in enumerate(r):
            rr=integrate(data,N,sp.Integer(64),Rcut)
            D[k,i,j]=float(norm)*sum(rr-rf)
    gmat=np.zeros((4,4));gmat[0,0]=float(yn);gmat[1:,1:]=np.array(hg.tolist(),float)
    delta=-float(f(64))/2
    for k in range(2):
        for i,j in combinations_with_replacement(range(3),2):
            if i==j:continue
            D[k,i,j]=D[k,j,i]=(D[k,i,j]-D[k,i,i]-D[k,j,j])/2
        DD=np.zeros((4,4))
        DD[0,0]=float(yn)*delta
        DD[0,1:]=DD[1:,0]=np.array([-2,-1/6,-1/12])*delta
        DD[1:,1:]=D[k]-col*gmat[1:,1:]
        metric=21.25*gmat+DD/(4*np.pi)
        eig=eigvalsh(metric,gmat)
        diag=metric[0,0]/float(yn)
        eff=1/(np.linalg.inv(metric)[0,0]*float(yn))
        print("ray",k,"eigenvalues",eig,"Schur alpha1 change",2*(diag-eff))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--cut",type=int,default=6)
    p.add_argument("--majorant",type=int,default=16)
    a=p.parse_args()
    F=frame();verify(F[:6],F[-1],a.cut,a.majorant)
