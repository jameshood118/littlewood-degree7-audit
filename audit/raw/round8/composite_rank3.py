"""Sparse composite Mordell-Weil sieve from QC coefficient constraints.
All finite Jacobian group computations are exact. QC inputs are provisional.
"""
from rank3_sieve import *
from math import gcd
from itertools import product
from collections import defaultdict
import sys
@lru_cache(None)
def sat(s,l,B=600):
    # saturation from finite group projections; no requirement on point filter
    qs=[q for q in map(int,S.primerange(3,B)) if q!=l and good(s,q)]
    tors=next((q for q in qs if nJ(s,q)%l),None)
    if tors is None:return False
    K=set(product(range(l),repeat=3));cert=[]
    for q in qs:
        N=nJ(s,q)
        if N%l:continue
        J=ExactJ(P.Mod(make_f(s),q));G=[J.times(N//l,tuple(P.Mod(a,q) for a in D)) for D in basis[s]]
        O=key(J.O,q);seq=[[J.times(i,D) for i in range(l)] for D in G]
        K0={c for c in K if key(J.add(J.add(seq[0][c[0]],seq[1][c[1]]),seq[2][c[2]]),q)==O}
        if K0!=K:cert.append(q);K=K0
        if K=={(0,0,0)}:
            print('SAT',s,l,'torsion',tors,'witnesses',cert,flush=True);return True
    print('SAT FAIL',s,l,len(K),flush=True);return False
def qc_coeff(s,p,exponent=1,path=None,K=None):
    assert sat(s,p)
    path=path or f'qc_{s}_p{p}.log'
    f=make_f(s);pr=75;K=K or (14 if p==5 else 10);mod=p**exponent
    a.DEG=7;a.GENUS=3;F,H,_=frobenius_functions(f,p,K,pr)
    cols=[]
    for U,V in basis[s]:
        if deg(P.gcd(P.Mod(U,p),P.Mod(P.deriv(U)*V,p)))!=0:
            # use independent formal group logarithm routine; it gives N/p times log
            from qc_logs import get_logs
            vals,n=get_logs(s,p,pr=240,choice=0,k=9,explicit=basis[s],allowed_x=set(range(p)))
            o=P(f'O({p}^8)')
            cols=[[P(z)*p/n+o for z in v] for v in vals]
            break
        D=target_data(f,U,V,p,pr,24);I=trace_integrals(f,p,F,H,D,pr)
        cols.append([I[i] for i in range(3)])
    M=mat(cols).mattranspose();Mi=M**-1
    loss=max(0,max(-int(P.valuation(Mi[i,j],p)) for i in range(3) for j in range(3) if Mi[i,j]!=0))
    print('LOG MATRIX',s,p,'det val',P.valuation(P.matdet(M),p),'inverse loss',loss,flush=True)
    roots={}
    data=open(path).read().splitlines()
    if any('BRANCH DISK NOT IMPLEMENTED' in l or 'LOW PRECISION' in l for l in data):raise ValueError('incomplete residue disks')
    for line in data:
        if not line.startswith('LIFTS') or 'level 5 ' not in line:continue
        x=int(line.split()[3]);rs=ast.literal_eval(line.split('values ')[1]);count=int(line.split(' # ')[1].split()[0]);assert count==len(rs)
        for t in rs:
            # x known mod p^6, holomorphic log derivative integral at y unit.
            assert 6-loss>=exponent
            x1=P(x+p*t);yy=P.sqrt(eval(f,x1)+P(f'O({p}^{pr})'))
            I=a.single_integrals(f,p,F,H,[(x1,yy)],pr);b=Mi*col([I[i,0] for i in range(3)])
            if min(P.valuation(z,p) for z in b)<0:continue
            c=tuple(intmod(z,p,exponent) for z in b)
            roots.setdefault(c,[]).append((x,t));roots.setdefault(tuple(-z%mod for z in c),[]).append((x,t))
    print('QC COEFF',s,p,exponent,'roots',roots,flush=True)
    return roots
def combined(s, specs, aux=(3,), B=2000,known_x=0):
    # specs = [(p,exponent)...], each QC constraint covers all allowed disks
    M=1;C={(0,0,0)};metadata={}
    for p,e in specs:
        R=qc_coeff(s,p,e)
        metadata[p**e]=R
        d=p**e
        C={tuple((a[i]+M*((b[i]-a[i])*pow(M,-1,d)%d))%(M*d) for i in range(3)) for a in C for b in R}
        M*=d
    for l in aux:
        if gcd(l,M)>1 or not sat(s,l):continue
        # no need to pre-run single sieve, composite constraints will sieve all primes
        C={tuple((a[i]+M*((b[i]-a[i])*pow(M,-1,l)%l))%(M*l) for i in range(3)) for a in C for b in product(range(l),repeat=3)}
        M*=l
    print('COMPOSITE START',s,'M',M,'count',len(C),flush=True)
    # evaluate d with strongest interaction first, so sparse constraint sets are processed quickly
    qs=((gcd(M,nJ(s,q)),q) for q in map(int,S.primerange(3,B)) if good(s,q))
    for d,q in qs:
        if d<=1:continue
        N=nJ(s,q);J=ExactJ(P.Mod(make_f(s),q));G=[J.times(N//d,tuple(P.Mod(a,q) for a in D)) for D in basis[s]]
        # projection N/d annihilates d times any element; therefore factors through mod d
        O=key(J.O,q);seq=[[J.times(i,D) for i in range(d)] for D in G]
        target=set()
        for x in allowed(s,q):
            z=int(eval(make_f(s),x))%q
            for y in range(q):
                if y*y%q==z:target.add(key(J.times(N//d,(P.Mod(X-x,q),P.Mod(y,q))),q))
        pr={tuple(z%d for z in c) for c in C}
        ok={c for c in pr if key(J.add(J.add(seq[0][c[0]],seq[1][c[1]]),seq[2][c[2]]),q) in target}
        old=len(C);C={c for c in C if tuple(z%d for z in c) in ok}
        if len(C)!=old:print('COMPOSITE FILTER',s,q,d,old,len(C),flush=True)
        if not C:break
        # do not stop until projections identify known-point balls only.
        if any(all(x==known_x and t==0 for c in C for x,t in R[tuple(z%mod for z in c)]) for mod,R in metadata.items()):
            print('ALL ROOTS KNOWN (exact t=0 representative)',s,q,flush=True);break
    print('COMPOSITE RESULT',s,M,'count',len(C),'coeff',sorted(C)[:100],flush=True)
    for d,R in metadata.items():
        surv={tuple(z%d for z in c) for c in C}
        print('ROOT PROJECTION',s,d,{c:R[c] for c in surv},flush=True)
    return C
if __name__=='__main__':
    s=sys.argv[1];specs=[tuple(map(int,a.split(':'))) for a in sys.argv[2].split(',')];aux=tuple(map(int,sys.argv[3].split(','))) if len(sys.argv)>3 and sys.argv[3]!='none' else ()
    B=int(sys.argv[4]) if len(sys.argv)>4 else 2000;known=int(sys.argv[5]) if len(sys.argv)>5 else 0
    combined(s,specs,aux,B,known)
