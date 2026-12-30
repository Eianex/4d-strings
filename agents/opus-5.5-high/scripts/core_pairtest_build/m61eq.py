# ruff: noqa
import mpmath as mp, core_m61vac as v
v.c61.D; x=v.point(v.c61.S['raw'],v.c61.S['log values'],mp)
f,p=v.grad([*v.low(),*(z for z in v.high('W40') if len(z[0])==5)],x,mp)
for a in ('109.0','109.1','31.0','40.0','40.1','104.0'):
    if v.IX[a] in p: print(a,'ON' if v.IX[a] in x else '',[(t,mp.nstr(z,3)) for t,z in p[v.IX[a]]])
print([ (t,c) for t,c in v.low() if v.IX['109.0'] in t or v.IX['31.0'] in t or v.IX['109.1'] in t][:20] and [( ' '.join(v.NAMES[i] for i in t),round(float(c.real if hasattr(c,'real') else c),4)) for t,c in v.low() if set(t)&{v.IX['109.0'],v.IX['31.0'],v.IX['109.1']} and sum(i not in x for i in t)<2])
