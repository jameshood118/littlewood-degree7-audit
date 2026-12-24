"""Experimental Coleman integrals of six second-kind differentials.
Direct termwise Kedlaya reduction with primitive evaluations.
See Balakrishnan-Bradshaw-Kedlaya, "Explicit Coleman integration for hyperelliptic curves."
"""
from first_order_chabauty import *
from unit_root import mat,modzero,polzero
from math import comb
import json
def vmin(z,p):
    return min([P.valuation(z.polcoef(i),p) for i in range(deg(z)+1) if z.polcoef(i)!=0],default=10**9)
def frob(f,p,K,pr,points):
    o=P(f'O({p}^{pr})')
    # Frobenius lift x->x^p, y->y^p sqrt(1+E/f^p).
    E=eval(f,X**p)-f**p
    assert vmin(E,p)>=1
    fp=P.deriv(f)
    aa,b,c=P.gcdext(fp,f)
    assert deg(c)==0
    invfp=aa/c;assert rem(fp*invfp,f)==1
    # All evaluation points are (x, y) with y a p-adic unit.
    ys=[y for x,y in points]
    yinvpow=[[y**(-j) for j in range(p*(2*K+1)+1)] for y in ys]
    bins=[P(1)]
    for k in range(1,K):bins.append(-bins[-1]*P(2*k-1)/(2*k))
    powers=[P(1)]
    for k in range(1,K):powers.append(powers[-1]*E)
    rows=[];Hs=[]
    for i in range(6):
        R=P(0);Hs_i=[P(0) for a in points]
        for k in reversed(range(K)):
            A=p*bins[k]*X**(p*(i+1)-1)*powers[k]
            # convert to finite-precision coefficients; arithmetic around zeros is checked below.
            A=sum((A.polcoef(j)+o)*X**j for j in range(deg(A)+1))
            m=(p-1)//2+p*k
            while m:
                S0=rem(rem(A,f)*invfp,f)
                # A = f*R0 + f'*S0, and d(S0/y^(2m-1)) = (2f*S0'-(2m-1)f'*S0) dx/(2 y^(2m+1)).
                R0=quo(A-fp*S0,f)
                den=2*m-1
                for j,(x,y) in enumerate(points):Hs_i[j]-=eval(S0,x)/den*yinvpow[j][den]
                A=R0+2*P.deriv(S0)/den
                m-=1
            R+=A
        for k in range(deg(R)-6,-1,-1):
            d=2*k+7
            a=R.polcoef(k+6)/d
            R-=a*((2*k*X**(k-1)*f if k else 0)+X**k*fp)
            assert R.polcoef(k+6)==0
            R=sum(R.polcoef(j)*X**j for j in range(k+6))
            for j,(x,y) in enumerate(points):Hs_i[j]+=a*x**k*y
        rows.append([R.polcoef(i) for i in range(6)]);Hs.append(Hs_i)
    return mat(rows).mattranspose(),mat(Hs)
def tiny(f,p,pr,P0,Q):
    # y branch at P0, target Q in same disc.
    x,y=P0;z,w=Q;δ=z-x
    assert P.valuation(δ,p)>=1
    if δ==0:return [P(0)]*6
    L=pr+12
    # Formal series for 1/sqrt(f(x+t)), binomial Newton in exact ring of p-adics.
    t=P('t')
    u=sum(eval(f.polcoef(j)*P(1),x)*0 for j in []) if False else P(0)
    # integer polynomial f(t+x) from its coefficients
    u=sum(f.polcoef(j)*(x+t)**j for j in range(8))
    # f(x) equals y². Normalize constant exactly.
    u=1+sum(u.polcoef(j)/y**2*t**j for j in range(1,8))
    # coefficients via recurrence for u^(-1/2)
    B=[P(1)]
    for n in range(1,L):
        B.append(-sum((2*n-j)*u.polcoef(j)*B[n-j] for j in range(1,min(n,7)+1))/(2*n))
    out=[]
    for i in range(6):
        a=P(0)
        for n in range(L):
            b=sum(comb(i,j)*x**(i-j)*B[n-j] for j in range(min(i,n)+1))
            a+=b*δ**(n+1)/(n+1)/(2*y)
        out.append(a)
    return out
def points_for(f,p,pr):
    o=P(f'O({p}^{pr})');points=[]
    for r in range(p):
        a=r+p # avoid x=0 by default, though x=0 is allowed
        if pow(int(eval(f,a))%p,(p-1)//2,p)!=1:continue
        y=P.sqrt(eval(f,a)+o);points.append((P(a),y))
    return points
def integrals(f,p,K,pr,points):
    F,H=frob(f,p,K,pr,points)
    o=P(f'O({p}^{pr})')
    T=[]
    for x,y in points:
        xp=x**p
        yp=P.sqrt(eval(f,xp)+o)
        if intmod(yp,p,1)!=intmod(y,p,1):yp=-yp
        T.append(tiny(f,p,min(pr-10,25),(x,y),(xp,yp)))
    I=(P.matid(6)-F.mattranspose())**-1*(H-mat(T).mattranspose())
    return F,I
def run(s,p,K,pr,k):
    f=make_f(s);points=points_for(f,p,pr);assert points
    F,I=integrals(f,p,K,pr,points)
    F0=P.hyperellpadicfrobenius(f,p,pr)
    assert modzero(F-F0,p,k),('F mismatch',F-F0)
    result=[[intmod(I[i,j],p,k) for i in range(6)] for j in range(len(points))]
    print(s,p,'K',K,'prec',pr,'check F',k,'xs',[int(x) for x,y in points], 'I', result,flush=True)
    return points,I
if __name__=='__main__':
    import sys
    s=sys.argv[1] if len(sys.argv)>1 else '++-+++++'
    p=int(sys.argv[2]) if len(sys.argv)>2 else 7
    run(s,p,8,45,4)
