import json
from reducible_chabauty import *
from field_descent import chis
from functools import lru_cache
data={z['signs']:z for z in json.load(open('twisted.json'))}
ranks={'+++-+-++':2,'+-+++++-':1,'++-++++-':2}
@lru_cache(None)
def allowed(s,p):
    z=data[s];fs=[P(q.replace('**','^')) for q in z['factors']]
    if any(int(P.poldisc(f))%p==0 for f in fs):return set(range(p))
    a=[P(g) for g in next(c for c in z['cases'] if c['d']==[2,2])['survivors'][0]['a']]
    C=[]
    for f in fs:
        if deg(f)==1:continue
        g=a.pop(0)
        Q=list(P.factormod(f,p)[0]);chi=[chis(g,q,p) for q in Q]
        C.append((Q,chi))
    R=set()
    for r in range(p):
        if any(pow(int(eval(f,r))*pow(2,-1,p)%p,(p-1)//2,p) not in (0,1) for f in fs):continue
        if all(all(chis(r-X,q,p) in (0,c) or c==0 for q,c in zip(Q,chi)) for Q,chi in C):R.add(r)
    return R
if __name__=='__main__':
    for s,rank in ranks.items():
        print('CASE',s,'rank',rank,flush=True)
        f=make_f(s)
        cand=[]
        for p in map(int,S.primerange(3,250)):
            if int(P.poldisc(f))%p==0:continue
            R=allowed(s,p)
            if R.issubset({1%p}):cand.append(p)
        print('KNOWN DISCS',cand,flush=True)
        for p in sorted(set(cand)|set(map(int,S.primerange(3,32)))):
            if int(P.poldisc(f))%p==0:continue
            R=allowed(s,p)
            print('TRY',p,R,flush=True)
            try:
                if test_filtered(s,p,known=(1,2),allowed_x=R,rank=rank,verbose=True,pr=100):break
            except Exception as e: print('EXCEPTION',repr(e),flush=True)
