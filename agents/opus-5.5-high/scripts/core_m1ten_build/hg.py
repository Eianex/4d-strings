# ruff: noqa
# the one number tuned by hand can make ANY singular pair of the Higgs block light: masses for each choice
import sys,json,warnings,numpy as np
warnings.filterwarnings('ignore')
import core_fair1 as c, core_m1both as b
c.load()
def choices(s):
    C=s.C; T,B=c.T,c.B; out=[]
    for h in {s.c[j] for j in T['H']}:
        U=[i for i,j in enumerate(T['H']) if s.c[j]==h]; D=[i for i,j in enumerate(T['L']) if s.c[j]==s.red(c.m.t-np.array(h))]
        if len(U)==len(D): break
    u,S_,w=np.linalg.svd(C['L'][np.ix_(U,D)])
    il,ih=[i for i in range(len(T['L'])) if i not in D],[i for i in range(len(T['H'])) if i not in U]
    sv=lambda M:np.linalg.svd(M,compute_uv=False); LL=s.l['L']
    for k in range(len(S_)):
        hu,hd=np.zeros(len(T['H']),complex),np.zeros(len(T['L']),complex); hu[U],hd[D]=u[:,k].conj(),w[k].conj()
        yu=s.l['Q'].T@np.einsum('quh,h->qu',C['yu'],hu); yd=s.l['Q'].T@np.einsum('qdl,l->qd',C['yd'],hd)@s.l['d']; ye=LL.T@np.einsum('lek,k->le',C['ye'],hd)@s.l['e']
        ck=abs(np.linalg.svd(yu)[0].conj().T@np.linalg.svd(yd)[0])
        out.append((S_[k]*c.MS,sv(yu),sv(yd),sv(ye),ck[0,1]))
    return out,[c.nm and U,D]
for tag in sys.argv[1:]:
    c.STORE=json.loads((c.WORK/f'm{tag}.json').read_text()); s=c.At(tag); R=[]
    for k in range(100,104): s.draw(k); o,ud=choices(s); R.append(o)
    print(tag,'Higgs block',ud)
    for k in range(len(R[0])):
        f=lambda i:'  '.join('%.0e..%.0e'%(min(r[k][i][q] for r in R),max(r[k][i][q] for r in R)) for q in range(3))
        print('  pair',k,'mass before tuning %.0e..%.0e GeV'%(min(r[k][0] for r in R),max(r[k][0] for r in R)),'| up',f(1),'| down',f(2),'| lepton',f(3))
