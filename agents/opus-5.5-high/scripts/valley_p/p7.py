import sys; N=int(sys.argv[1]); from p6 import *
hits=pickle.load(open(f'/tmp/valley-p/p6_{N}.pkl','rb'))
for h in hits:
    chi=np.array(h); B=[k for k in range(len(fields)) if (FH[k]@chi)%N==0]
    print('chi',h,'neutral fields',len(B),Counter(m.S[fields[k]]["k"] for k in B),'Q',[(m.F[i]["k"],int(E["Q",i]@chi%N)) for i in m.f["Q"]],'u',[(m.F[i]["k"],int(E["u",i]@chi%N)) for i in m.f["u"]])
    for an in (0,1):
        fl=flat(B,an); on=[fields[k] for k in fl]
        print('  an',an,'flat',len(fl), mp.masses(m,on) if on else '', em.proton_some_order(m,on) if on else '', 'Yuk',mp.yukawas(m,on) if on else '',flush=True)
