from candidates import *
def expanded(s,p):
    f=make_f(s);old=rational_divs(s);seen={tuple(map(str,D)) for D in old}
    for u,v in old:
        U=quo(f-v*v,u);V=rem(v,U)
        if not U.pollead()==1:continue
        if deg(P.gcd(U,P.deriv(U))) or deg(P.gcd(U,V)):continue
        if deg(P.gcd(P.Mod(U,p),P.Mod(P.deriv(U)*V,p)))!=0:continue
        if (str(U),str(V)) not in seen:old.append((U,V));seen.add((str(U),str(V)))
        if len(old)>=35:break
    # expand v-coefficients (degree <=3) bounded, exact factor and integrality
    for b in range(3,6):
        for d in (1,2,3):
            for cs in product(range(-b,b+1),repeat=d+1):
                if max(map(abs,cs))!=b or cs[-1]<=0:continue
                w=sum(c*X**i for i,c in enumerate(cs))
                for u in P.factor(f-w*w)[0]:
                    if not 1<=deg(u)<=3 or u.pollead()!=1:continue
                    v=rem(w,u)
                    if deg(P.gcd(P.Mod(u,p),P.Mod(P.deriv(u)*v,p)))!=0:continue
                    v=min(str(v),str(-v));key=(str(u),v)
                    if key not in seen:old.append((u,P(v)));seen.add(key)
                if len(old)>=40:return old
    return old
if __name__=='__main__':
 import sys
 s=sys.argv[1];p=int(sys.argv[2]);print(s,p,[(str(u),str(v)) for u,v in expanded(s,p)])
