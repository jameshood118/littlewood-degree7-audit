"""Coleman integrals summed over unramified Mumford supports using etale algebra traces."""
import absolute_tau_gen as a
from third_kind import *
from functools import lru_cache
def polyseries(f,x):
    d=deg(f)
    return [sum(f.polcoef(i)*comb(i,j)*x**(i-j) for i in range(j,d+1)) for j in range(d+1)]
def differential_series(f,x,y,L):
    d=deg(f);g=polyseries(f,x);g=[v/(y*y) for v in g];g[0]=P(1)
    B=[P(1)]
    for n in range(1,L):B.append(-sum((2*n-j)*g[j]*B[n-j] for j in range(1,min(n,d)+1))/(2*n))
    return [[sum(comb(i,j)*x**(i-j)*B[n-j] for j in range(min(i,n)+1))/(2*y) for n in range(L)] for i in range(d-1)]
def ratseries(w,u,x,L):
    a=polyseries(w,x);b=polyseries(u,x);q=[]
    for n in range(L):
        q.append(((a[n] if n<len(a) else 0)-sum(b[j]*q[n-j] for j in range(1,min(n,len(b)-1)+1)))/b[0])
    return q
def etale_val(a,p):
    if a.type()=='t_POLMOD':a=a.lift()
    return min((P.valuation(a.polcoef(j),p) for j in range(deg(a)+1) if a.polcoef(j)!=0),default=10**9)
def target_data(f,U,V,p,pr,L,shift=0):
    assert rem(f-V*V,U)==0
    assert deg(P.gcd(P.Mod(U,p),P.Mod(P.deriv(U)*V,p)))==0
    o=P(f'O({p}^{pr})');x=P.Mod(X+o,U);y=eval(V,x)
    xp=x**p+p*shift
    b=x**p
    for _ in range(pr.bit_length()+2):
        b-=eval(U,b)/eval(P.deriv(U),b)
    assert etale_val(eval(U,b),p)>=pr-2
    assert etale_val(xp-b,p)>=1
    v=eval(V,b)
    A=differential_series(f,b,v,L)
    dx=xp-b
    t=[P.trace(sum(A[i][n]*dx**(n+1)/(n+1) for n in range(L))) for i in range(deg(f)-1)]
    return x,y,b,v,dx,A,t
def trace_integrals(f,p,F,H,D,pr,L=24,shift=0):
    x,y,b,v,delta,A,t=D
    hv=[P.trace(y*h) for h in evaluate_h(H,f,x)]
    return (P.matid(deg(f)-1)-F.mattranspose())**-1*col([u-v for u,v in zip(hv,t)])
def trace_tiny_nu(f,u,w,D,L):
    x,y,b,v,delta,A,t=D
    rat=ratseries(w,u,b,L)
    return P.trace(sum(sum(A[0][i]*rat[n-i] for i in range(n+1))*delta**(n+1)/(n+1) for n in range(L)))
def trace_height_source(f,u,v,p,K,pr,k,F0,Dual,targets,shift=0):
    """targets are (target_data, sum of single integrals) and must have u unit."""
    d=deg(f);g=(d-1)//2;a.DEG=d;a.GENUS=g
    w=rem(2*v*P.deriv(u),u);assert rem(f-v*v,u)==0
    C,Hf,Hu=reduce_third(f,u,w,p,K,pr,k+2,shift)
    psi=(F0-p*P.matid(2*g))**-1*C
    low=submat(Dual,range(g,2*g),range(g));cc=low**-1*col([psi[i] for i in range(g,2*g)])
    eta=psi-Dual*cc
    assert all(eta[i]==0 or P.valuation(eta[i],p)>=k for i in range(g,2*g))
    vals=[]
    for D,I in targets:
        x,y,b,v,delta,A,t=D
        assert etale_val(eval(u,x),p)==0
        h=P.trace(y*(sum(eval(z,x)/eval(f,x)**m for m,z in enumerate(Hf))+sum(eval(z,x)/eval(u,x)**m for m,z in enumerate(Hu))))
        J=(h+sum(C[i]*I[i] for i in range(2*g))-trace_tiny_nu(f,u,w,D,18))/(1-p)
        vals.append(2*(J-sum(eta[i]*I[i] for i in range(g))))
    return vals
def test():
    f=X**5-23*X**3+18*X**2+40*X;p=11;pr=65;K=8;k=4
    a.DEG=5;a.GENUS=2
    F,H,_=frobenius_functions(f,p,K,pr);F0=P.hyperellpadicfrobenius(f,p,pr);W=dual_general(f,p,pr,k+3)
    D=target_data(f,X-5,P(30),p,pr,24);I=trace_integrals(f,p,F,H,D,pr)
    v=trace_height_source(f,X+4,P(24),p,K,pr,k,F0,W,[(D,I)])[0]
    expected=P(6)/11+10+7*11+6*11**2+3*11**3+7*11**4
    print('TRACE TEST',v,'valuation of difference',P.valuation(v-expected,p))
    assert P.valuation(v-expected,p)>=5
if __name__=='__main__':test()
