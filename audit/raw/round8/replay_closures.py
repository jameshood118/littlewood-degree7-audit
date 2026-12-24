"""Replay the five captured finite reduction/saturation/CRT certificates.
The finite-field arithmetic is exact, conditional on input QC coefficients and
previous rank upper bounds. This script does not certify the analytic heights.
"""
from rank3_sieve import *
import ast
from math import gcd
from itertools import product
runs=[
 ('++-+++++','composite_first.log',25,0),
 ('+++---++','composite_second.log',25,0),
 ('+-+-++-+','composite_third.log',49,0),
 ('+---+-++','cross_fifth.log',5,3),
 ('+-+-+---','cross_fourth_triple.log',11,2)]
def projected(s,q,d):
    N=nJ(s,q);assert N%d==0
    J=ExactJ(P.Mod(make_f(s),q));O=key(J.O,q)
    G=[J.times(N//d,tuple(P.Mod(a,q) for a in D)) for D in basis[s]]
    assert all(key(J.times(d,D),q)==O for D in G)
    seq=[[J.times(i,D) for i in range(d)] for D in G]
    def proj(c):return key(J.add(J.add(seq[0][c[0]],seq[1][c[1]]),seq[2][c[2]]),q)
    return J,proj,O
def replay(s,path,d0,x0):
    text=open(path).read().splitlines();M=1;C={(0,0,0)};metadata={};satset=set();F=make_f(s)
    for line in text:
        if line.startswith('SAT '):
            fields=line.split();l=int(fields[2]);tors=int(fields[4]);qs=ast.literal_eval(line.split('witnesses ')[1])
            assert good(s,tors) and nJ(s,tors)%l
            K=set(product(range(l),repeat=3))
            for q in qs:
                assert q!=l and good(s,q)
                J,proj,O=projected(s,q,l);K={c for c in K if proj(c)==O}
            assert K=={(0,0,0)};satset.add(l)
        if line.startswith('QC COEFF '):
            fields=line.split();p,e=map(int,fields[3:5]);d=p**e;assert p in satset
            R=ast.literal_eval(line.split('roots ')[1]);metadata[d]=R
            # Verify p^e coefficient root candidates cover every root representative
            # (nonintegral logs excluded separately in source calculation).
            logfile=f'qc_{s}_p{p}.log'
            roots=[(int(t.split()[3]),z) for t in open(logfile) if t.startswith('LIFTS') and 'level 5 ' in t for z in ast.literal_eval(t.split('values ')[1])]
            assert set(roots)=={xy for v in R.values() for xy in v}
            C={tuple((a[i]+M*((b[i]-a[i])*pow(M,-1,d)%d))%(M*d) for i in range(3)) for a in C for b in R};M*=d
    for l in sorted(satset):
        if gcd(M,l)>1:continue
        C={tuple((a[i]+M*((b[i]-a[i])*pow(M,-1,l)%l))%(M*l) for i in range(3)) for a in C for b in product(range(l),repeat=3)};M*=l
    start=next(l for l in text if l.startswith('COMPOSITE START')).split()
    assert M==int(start[4]) and len(C)==int(start[6])
    for line in text:
        if not line.startswith('COMPOSITE FILTER'):continue
        q,d,before,after=map(int,line.split()[3:]);assert d==gcd(M,nJ(s,q)) and len(C)==before
        J,proj,O=projected(s,q,d)
        # Every finite point satisfying prior necessary square-class tests.
        targets=set()
        for x in allowed(s,q):
            a=int(eval(F,x))%q
            for y in range(q):
                if y*y%q==a:targets.add(key(J.times(nJ(s,q)//d,(P.Mod(X-x,q),P.Mod(y,q))),q))
        V={tuple(c%d for c in v) for v in C};ok={c for c in V if proj(c) in targets}
        C={v for v in C if tuple(c%d for c in v) in ok}
        assert len(C)==after
    assert C
    survive={tuple(z%d0 for z in c) for c in C}
    rs={xy for c in survive for xy in metadata[d0][c]}
    assert all(x==x0 for x,t in rs)
    if s=='+++---++':
        assert all(t%625==0 for x,t in rs)
        # In this disk constant exactly zero at x=0, normalized linear coefficient
        # v_5=1, other coefficients integral; t in 625 Z_5 gives strict domination.
        line=next(l for l in open(f'qc_{s}_p5.log') if l.startswith('QC ROOTS') and 'disk 0 ' in l)
        coeff=ast.literal_eval(line.split(' coeff mod ')[1].split(' roots mod ')[0].split(' ',1)[1])
        assert coeff[0]==0 and coeff[1]%5==0 and coeff[1]%25!=0
    else:
        assert rs=={(x0,0)}
        p=int(next(p for p in S.factorint(d0)))
        line=next(l for l in open(f'qc_{s}_p{p}.log') if l.startswith('QC ROOTS') and f'disk {x0} ' in l)
        simp=ast.literal_eval(line.split(' simple ')[1]);assert 0 in simp
    print('REPLAY PASS',s,'M',M,'coeff survivors',len(C),'target modulus',d0,'root balls',sorted(rs),flush=True)
if __name__=='__main__':
    for run in runs:replay(*run)
