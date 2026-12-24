"""Exact finite-field rank-three saturation/sieve, plus experimental log constraints."""
from global_heights import *
from qc_roots import allowed
from exact_cantor import ExactJ
from functools import lru_cache
import ast,re
basis={}
for line in open('rank3_cert.log'):
    ss=line.split()[1]
    basis[ss]=[tuple(map(P,D)) for D in ast.literal_eval(line.split('divisors ')[1].split(' matrix ')[0])]
def key(D,p):
    return tuple(tuple(int(P.lift(a.polcoef(i)))%p for i in range((0 if a==0 else deg(a))+1)) for a in D)
@lru_cache(None)
def nJ(s,p):
    return int(eval(P.hyperellcharpoly(P.Mod(make_f(s),p)),1))
@lru_cache(None)
def good(s,p):return int(P.poldisc(make_f(s)))%p!=0
def sieve(s,l,B=400):
    qs=[q for q in map(int,S.primerange(3,B)) if q!=l and good(s,q)]
    tors=next((q for q in qs if nJ(s,q)%l),None)
    if tors is None:return None
    C=set(product(range(l),repeat=3));K=C.copy();cert=[]
    for q in qs:
        N=nJ(s,q)
        if N%l:continue
        J=ExactJ(P.Mod(make_f(s),q));G=[J.times(N//l,tuple(P.Mod(a,q) for a in D)) for D in basis[s]]
        O=key(J.O,q);seq=[[J.times(i,D) for i in range(l)] for D in G]
        vals={c:key(J.add(J.add(seq[0][c[0]],seq[1][c[1]]),seq[2][c[2]]),q) for c in C|K}
        target=set()
        for x in allowed(s,q):
            z=int(eval(make_f(s),x))%q
            for y in range(q):
                if y*y%q==z:
                    target.add(key(J.times(N//l,(P.Mod(X-x,q),P.Mod(y,q))),q))
        C0=len(C);K0=len(K)
        C={c for c in C if vals[c] in target}
        K={c for c in K if vals[c]==O}
        if len(C)!=C0 or len(K)!=K0:cert.append((q,len(K),len(C)))
        if len(K)==1 and len(C)<=2:break
    print('SIEVE',s,l,'torsion prime',tors,'cert',cert,'kernel',sorted(K),'coeff',sorted(C),flush=True)
    if len(K)!=1:return None
    return C
def log_filter(s,p,path,K=12):
    f=make_f(s);pr=75;k=5
    C=sieve(s,p)
    if C is None: return
    a.DEG=7;a.GENUS=3;F,H,_=frobenius_functions(f,p,K,pr)
    # Need good unramified reductions for every support.
    cols=[]
    for U,V in basis[s]:
        if deg(P.gcd(P.Mod(U,p),P.Mod(P.deriv(U)*V,p)))!=0:
            print('BASIS SUPPORT BAD',s,p,U,flush=True);return
        D=target_data(f,U,V,p,pr,24)
        I=trace_integrals(f,p,F,H,D,pr)
        cols.append([I[i] for i in range(3)])
    M=mat(cols).mattranspose();Mi=M**-1
    print('LOG DET',s,p,P.valuation(P.matdet(M),p),flush=True)
    # int roots modulo p^k from QC log, including representatives of multiple lift balls.
    for line in open(path):
        if not line.startswith('LIFTS') or 'level 5 ' not in line:continue
        x=int(line.split()[3]);rs=ast.literal_eval(line.split('values ')[1])
        keep=[]
        for t in rs:
            x1=P(x+p*t);y=P.sqrt(eval(f,x1)+P(f'O({p}^{pr})'))
            I=a.single_integrals(f,p,F,H,[(x1,y)],pr);b=Mi*col([I[i,0] for i in range(3)])
            vs=[P.valuation(b[i],p) for i in range(3)]
            if min(vs)<0:
                print('NONINTEGRAL LOG',s,p,x,t,'vals',vs,flush=True);continue
            r=tuple(intmod(b[i],p,1) for i in range(3));m=tuple(-i%p for i in r)
            print('ROOT LOG',s,p,x,t,'coeff',r,'survives',r in C or m in C,flush=True)
            if r in C or m in C:keep.append(t)
        print('FILTERED ROOTS',s,p,x,keep,flush=True)
if __name__=='__main__':
    import sys
    s=sys.argv[1];p=int(sys.argv[2]);log_filter(s,p,f'qc_{s}_p{p}.log',K=14 if p==5 else 10)
