from first_order_chabauty import *
from functools import lru_cache
from rank2_chabauty import divs
import json
def rational_divs(s):
 f=make_f(s);out={}
 for u,v in divs(f):
    if v==0:continue
    if any(c.denominator()!=1 for a in [u,v] for c in a.Vec()):continue
    if deg(P.gcd(u,P.deriv(u))) or deg(P.gcd(u,v)):continue
    sv=str(v) if str(v)<str(-v) else str(-v);out[(str(u),sv)]=(u,P(sv))
 return list(out.values())
def split(s,p,ds):
 f=make_f(s)
 if int(P.poldisc(f))%p==0:return []
 return [(u,v) for u,v in ds if P.gcd(P.Mod(u,p),P.Mod(P.deriv(u)*v,p)).poldegree()==0 and all(deg(q)==1 for q in P.factormod(u,p)[0])]
if __name__=='__main__':
 for s in json.load(open('round5_final.json'))['remaining']:
    if s=='+---+-++':continue
    ds=rational_divs(s)
    print(s,'DIVISORS',len(ds),[tuple(map(str,D)) for D in ds],flush=True)
    for p in map(int,S.primerange(7,40)):
        if int(P.poldisc(make_f(s)))%p==0:continue
        if int(P.hyperellcharpoly(P.Mod(make_f(s),p)).polcoef(3))%p==0:continue
        dd=split(s,p,ds)
        pairs=sum(deg(P.gcd(P.Mod(u,p),P.Mod(v,p)))==0 for (u,_),(v,_) in combinations(dd,2))
        print('  prime',p,'split',len(dd),'pairs',pairs,flush=True)
