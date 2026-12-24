import json, re, ast
from first_order_chabauty import *
from field_descent import chis
from functools import lru_cache
ranks=dict((s,int(k)) for s,k in map(str.split,open('magma_genus3_ranks.txt')))
cases=json.load(open('final_summary.json'))['unresolved']
def get_survivor_bits():
    out={}
    for line in open('field_results.txt'):
        if line.startswith('FIELD '):
            f=S.sympify(line.split(' index ')[0][6:]); s=''.join('+' if int(a)>0 else '-' for a in S.Poly(f).all_coeffs())
        elif line.startswith(' SURVIVORS '):
            out[s]=tuple(ast.literal_eval(line.split(' ',3)[3]))
    return out
bits=get_survivor_bits()
@lru_cache(None)
def units(s):
    f=make_f(s)
    b=P.bnfinit(f,1)
    assert b[6][3]==1 and int(b.bnf_get_no())%2==1 and P.bnfcertify(b)==1
    us=list(b.bnf_get_fu())
    # Do not assume the fundamental units are identical to previous run.
    # Recompute local class filters from scratch.
    reps=[]
    for bb in product((0,1),repeat=len(us)):
        u=P.Mod(1,f)
        for a,e in zip(us,bb):
            if e:u*=a
        u*=int(P.norm(u))
        assert P.norm(u)==1
        reps.append(u.lift())
    nf=b[6];pr=P.idealprimedec(nf,2)[0];e=int(pr[2]);assert e==7
    pi=P.nfbasistoalg(nf,pr[1]);assert P.idealval(nf,pi,pr)==1
    bid=P.idealstar(nf,P.idealpow(nf,pr,2*e+1),2);cyc=bid.bid_get_cyc()
    def pat(z):
        v=int(P.idealval(nf,z,pr));a=P.ideallog(nf,z/pi**v,bid)
        return v,tuple(int(l)%2 if int(c)%2==0 else 0 for l,c in zip(a,cyc))
    R=set()
    for r in range(8):
        v,h=pat(r-P.Mod(X,f));assert 0<=v<=6
        if v%2==0:R.add(h)
    reps=[u for u in reps if pat(P.Mod(u,f))[1] in R]
    def possible(u,patterns,qs,p):
        chi=tuple(chis(u,q,p) for q in qs)
        assert 0 not in chi
        return any(all(a==0 or a==b for a,b in zip(t,chi)) for t in patterns)
    disc=int(P.poldisc(f))
    for p in map(int,S.primerange(3,250)):
        if disc%p==0:continue
        qs=list(P.factormod(f,p)[0]);patterns=[tuple(chis(r-X,q,p) for q in qs) for r in range(p)]
        reps=[u for u in reps if possible(u,patterns,qs,p)]
    assert len(reps)==len(bits[s]), (s,len(reps),bits[s])
    return reps
def allowed(s,p):
    f=make_f(s);assert int(P.poldisc(f))%p
    qs=list(P.factormod(f,p)[0])
    C=[tuple(chis(u,q,p) for q in qs) for u in units(s)]
    R=set()
    for r in range(p):
        pat=tuple(chis(r-X,q,p) for q in qs)
        if any(all(a==0 or a==b for a,b in zip(pat,chi)) for chi in C):
            R.add(r)
    return R
if __name__=='__main__':
    for s,v in cases.items():
        if v!=['degree 7'] or s not in bits:continue
        f=make_f(s); known=[(a,isqrt(int(eval(f,a)))) for a in range(-2,3) if int(eval(f,a))>=0 and isqrt(int(eval(f,a)))**2==int(eval(f,a))]
        best=[]
        for p in map(int,S.primerange(3,100)):
            if int(P.poldisc(f))%p==0:continue
            R=allowed(s,p)
            if R.issubset({a%p for a,b in known}):best.append(p)
        print(s,ranks[s],len(units(s)),known,'candidate primes',best,flush=True)
