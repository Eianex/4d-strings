# ruff: noqa
from full import *; from need import need
rl=json.load(open(X+'/ruleS40.json')); Z={k for k,v in rl.items() if v=='zero'}
out={}
for z in map(int,sys.argv[1].split(',')):
    put('S40',z); R=json.load(open(X+'/ref4.json')) if z==4 else None
    if R: cf.STORE['S40']['log values']=[[float(a),float(b)] for a,b in R['log values']]
    cf.STORE['S40']['exact_zeros']=sorted(Z); s=At('S40'); D=[s.draw(q) for q in range(100,108)]
    print('zero',z)
    for k in D[0]: print('  ',k,[f"{min(r[k][i] for r in D):.1e}..{max(r[k][i] for r in D):.1e}" for i in range(len(D[0][k]))])
    print('  2nd/top',[round(r['up'][1]/r['up'][0],3) for r in D]); m={f:[force(r,f=f)[0] for r in D] for f in (1,3)}; n=[need(r) for r in D]
    print('  miss',m,'factor needed',n,flush=True); out[z]=(D,m,n); pickle.dump(out,open(X+f'/z4b_{sys.argv[1]}.pkl','wb'))
