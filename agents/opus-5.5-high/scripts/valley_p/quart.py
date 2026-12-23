"""Quartic exchange for model P at any plane of N' (adapted from e6_cubics_2532.Quartic)."""
import numpy as np, sympy as sp, e6_model_p as mp, e6_parent_first as pf, e6_mixed_quartic as mq
import e6_cubics_2532 as cq, verify_610_hamiltonian as vh
class Q(cq.Quartic):
    def __init__(self, folder, plane, point="valley", al=1):
        c,w=self.c,self.w = mp.get(folder); self.states=mp.model(point); self.al=al
        self.set(plane if not isinstance(plane,str) else w[plane])
        m=self.m
        self.minus=sum((-1)**k*np.linalg.matrix_power(m.act,k) for k in range(6))/6
        b=m.basis[2]; self.dual=np.linalg.inv(b@m.g@b.T)@b
        ch=np.round(6*self.dual@m.g@m.ib.T).astype(int)
        self.h,self.u,r=self.reduce(ch); self.ker=self.u[r:]@self.dual
        act=np.round(m.act).astype(int)
        _,u,r=self.reduce(np.linalg.matrix_power(act,3)+np.eye(28,dtype=int))
        p=3*u[r:]@self.minus; h,_,r=self.reduce(np.round(p).astype(int))
        assert abs(p-np.round(p)).max()<1e-6
        self.proj=h[:r]/3
        self.off=2*m.h+(al+c.odd)*m.delta
        # charges of the labels are in the basis i of the stored rows
    def set(self,plane): self.m=self.c.model(plane)
