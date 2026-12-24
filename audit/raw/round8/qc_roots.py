"""Experimental QC Taylor expansion in a non-Weierstrass residue disk.
Finite coefficient precision and truncation must be independently certified
before claiming a complete proof. Recompute with another K for stability.
"""
from global_heights import *
from field_filter import allowed as allowed_irred
from reducible_filter import allowed as allowed_reducible
def allowed(s,p):return allowed_reducible(s,p) if s=="+---+-++" else allowed_irred(s,p)
import sys
def root_info(s,p,K=10,pr=75,k=5,shift=0):
    f=make_f(s);o=P(f'O({p}^{pr})')
    A=run(s,p,K,pr,k,shift=shift)
    if A is None:return
    alpha,tags,outputs=A
    engine=a
    if shift:import absolute_tau_shift as engine
    engine.DEG=7;engine.GENUS=3
    F,H,_=engine.frobenius_functions(f,p,K,pr)
    residues=sorted(allowed(s,p))
    pts=[]
    for r in residues:
        q=int(eval(f,r))
        if q%p==0:
            print('BRANCH DISK NOT IMPLEMENTED',r,flush=True);continue
        if not any((y*y-q)%p==0 for y in range(1,p)): continue
        y=P.sqrt(q+o);pts.append((P(r),y))
    if not pts:return
    npts=len(pts)
    if s=="+---+-++":
        assert 34%p
        pts.append((P(3),P(34)+o))
    I=engine.single_integrals(f,p,F,H,pts,pr)
    tau=engine.absolute(f,p,K,pr,k,pts)
    D=dual_general(f,p,pr,k+3,F if p<7 else None)
    U=mat([[int(i==j) for j in range(3)] for i in range(6)])
    E=U*D.mattranspose()
    offset=P(0)
    if s=="+---+-++":
        v=[I[i,npts] for i in range(3)]
        offset=tau[npts]-sum(b*c for b,c in zip(alpha,row_pair(v,v)))
        print("QC OFFSET",s,p,offset,flush=True)
    L=16;t=P('t')
    for j,(x,y) in enumerate(pts[:npts]):
        i0=[I[i,j] for i in range(6)]
        A=a.diff_coeff(f,x,y,L)
        # Integrated Taylor series in x=r+p*t.
        ints=[i0[i]+sum(A[i][m]*p**(m+1)*t**(m+1)/(m+1) for m in range(L-1)) for i in range(6)]
        T=tau[j]
        for i in range(6):
            for l in range(6):
                T-=2*E[i,l]*sum(A[i][m]*ints[l].polcoef(n)*p**(m+1)*t**(m+n+1)/(m+n+1) for m in range(L-1) for n in range(L-1-m))
        q=sum(b*c for b,c in zip(alpha,row_pair(ints[:3],ints[:3])))
        R=T-q-offset
        coeff=[R.polcoef(i) for i in range(L)]
        v=min(P.valuation(z,p) for z in coeff if z!=0)
        # Use low digits only, with global recomputation check in follow-up.
        v=int(v)
        # Taylor tail estimate: coefficients of x^i/(2y) in x-r are integral
        # for an odd good prime and unit y. Each integration contributes p^n/n.
        # For n>=16, n-2*floor(log_p(n)) >= 12 (p>=5).
        # The bound is conditional on the input p-adic heights/logs being certified.
        ev=min(int(P.valuation(E[i,l],p)) for i in range(6) for l in range(6) if E[i,l]!=0)
        av=min(int(P.valuation(z,p)) for z in alpha if z!=0)
        iv=min([0]+[int(P.valuation(z,p)) for z in i0 if z!=0])
        tail=12+min(ev,av)+iv-v
        print('TAYLOR TAIL',s,p,int(x),'E lower',ev,'alpha lower',av,'I lower',iv,'scale',v,'normalized lower valuation',tail,flush=True)
        assert tail>=k
        normalized=[z/p**v if v>=0 else z*p**(-v) for z in coeff]
        if min(P.padicprec(z,p) for z in normalized)<k:print('LOW PRECISION',flush=True);continue
        c=[intmod(z,p,k) for z in normalized]
        def val(c,t):return sum(x*t**i for i,x in enumerate(c))
        d=[i*c[i] for i in range(1,len(c))]
        roots=[r for r in range(p) if val(c,r)%p==0]
        print('QC ROOTS',s,p,'disk',int(x),'scale valuation',v,'coeff mod',p**k,c,'roots mod p',roots,'simple',[r for r in roots if val(d,r)%p],flush=True)
        for h in range(2,k+1):
            roots=[r+i*p**(h-1) for r in roots for i in range(p) if val(c,r+i*p**(h-1))%p**h==0]
            print('LIFTS',s,p,int(x),'level',h,'#',len(roots),'values',roots[:100],flush=True)
if __name__=='__main__':
    root_info(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]) if len(sys.argv)>3 else 10,shift=int(sys.argv[4]) if len(sys.argv)>4 else 0)
