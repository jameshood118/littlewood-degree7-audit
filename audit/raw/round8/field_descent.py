from itertools import product
from cypari2 import Pari
import sympy as S
P=Pari(); P.allocatemem(128_000_000,silent=True)
x=S.symbols('x'); X=P('x')
def chis(poly,q,p):
    a=P.Mod(P.Mod(poly,p),q)
    if a==0:return 0
    r=a**((p**int(q.poldegree())-1)//2)
    assert r==1 or r==-1
    return 1 if r==1 else -1
def solve_field(f):
    F=P(str(f).replace('**','^')); b=P.bnfinit(F,1);nf=b[6]
    if nf[3]!=1 or int(b.bnf_get_no())%2==0 or P.bnfcertify(b)!=1:return
    units=list(b.bnf_get_fu()); print('FIELD',str(f),'index',nf[3],'h',b.bnf_get_no(),'signature',nf[1],'units',units,flush=True)
    # odd degree => -1 has negative norm, so choose its sign uniquely.
    us=[]
    for exps in product((0,1),repeat=len(units)):
        u=P.Mod(1,F)
        for u0,e in zip(units,exps):
            if e:u*=u0
        u*=int(P.norm(u))
        assert P.norm(u)==1
        us.append((exps,u.lift()))
    survivors=us[:]
    primes2=list(P.idealprimedec(nf,2))
    if len(primes2)==1 and int(primes2[0][2])==7:
        q=primes2[0]; e=7
        pi=P.nfbasistoalg(nf,q[1])
        assert P.idealval(nf,pi,q)==1
        bid=P.idealstar(nf,P.idealpow(nf,q,2*e+1),2)
        cyc=list(bid.bid_get_cyc())
        theta=P.Mod(X,F)
        # P^15 divides 8/P^v for v <= 6, so these local classes are
        # constant on each residue class modulo 8.
        pats=[]
        for r in range(8):
            z=r-theta; v=int(P.idealval(nf,z,q))
            assert 0<=v<=6
            if v%2==0:
                logs=P.ideallog(nf,z/pi**v,bid)
                pats.append((r,tuple(int(l)%2 if n%2==0 else 0 for l,n in zip(logs,cyc))))
        print(' 2-adic patterns',pats,flush=True)
        new=[]
        for bits,u in survivors:
            logs=P.ideallog(nf,P.Mod(u,F),bid)
            chi=tuple(int(l)%2 if n%2==0 else 0 for l,n in zip(logs,cyc))
            if any(chi==pat for r,pat in pats):new.append((bits,u))
            else:print(' eliminated',bits,'p 2^local',flush=True)
        survivors=new
    for p in S.primerange(3,250):
        if not survivors:break
        p=int(p)
        if int(nf[2])%p==0:continue
        Q=list(P.factormod(F,p)[0])
        # precompute the patterns of x-alpha for all residues x
        pats=[tuple(chis(r-X,q,p) for q in Q) for r in range(p)]
        new=[]
        for e,u in survivors:
            chi=tuple(chis(u,q,p) for q in Q)
            assert 0 not in chi
            if any(all(a==0 or a==b for a,b in zip(pat,chi)) for pat in pats):new.append((e,u))
            else:print(' eliminated',e,'p',p,flush=True)
        survivors=new
        if not survivors:break
    print(' SURVIVORS',len(survivors),[e for e,u in survivors],flush=True)
    return survivors
def main():
    for c in product((1,-1),repeat=7):
        f=x**7+sum(c[i]*x**i for i in range(7))
        if not S.Poly(f,x).is_irreducible:continue
        solve_field(f)
if __name__=='__main__':main()
