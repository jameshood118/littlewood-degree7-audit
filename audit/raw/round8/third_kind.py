"""Experimental third-kind Coleman integration via direct punctured-curve Frobenius reduction."""
import absolute_tau_gen as a
from absolute_tau_gen import *
def modpow(z,n,m):
    t=P(1); z=rem(z,m)
    while n:
        if n&1:t=rem(t*z,m)
        n//=2
        if n:z=rem(z*z,m)
    return t
def inv_power(u,f,m,p,pr):
    # Base inverse is exact; Newton lift in the f-adic polynomial filtration.
    o=P(f'O({p}^{pr})');b=exact_invmod(u,f);b=sum((b.polcoef(j)+o)*X**j for j in range(deg(b)+1))
    k=1
    while k<m:
        k=min(2*k,m);q=f**k;b=rem(b*(2-u*b),q)
    return b
def decompose(A,f,u,M,J,p,pr,k):
    ff=f**M;uu=u**J;prod=ff*uu
    pol,r=P.divrem(A,prod)
    # r=A_f*uu + A_u*ff, with both proper numerators.
    v=inv_power(u,f,M,p,pr)
    Af=rem(rem(r,ff)*modpow(v,J,ff),ff)
    Au=quo(r-Af*uu,ff)
    assert polzero(r-Af*uu-Au*ff,p,k)
    return pol,Af,Au
def reduce_third(f,u,w,p,K,pr,k,shift=0):
    d=deg(f);o=P(f'O({p}^{pr})');q=X**p+p*shift;qp=P.deriv(q)
    Ef=eval(f,q)-f**p;Eu=eval(u,q)-u**p
    assert vmin(Ef,p)>=1 and vmin(Eu,p)>=1
    M=(p-1)//2+p*(K-1);J=p*K
    B=P(1);Af=P(0);Au=P(0);Ef0=P(1);Eu0=P(1)
    for j in range(K):
        Af+=B*Ef0*f**(p*(K-1-j))
        Au+=(-1)**j*Eu0*u**(p*(K-1-j))
        B=-B*P(2*j+1)/(2*j+2);Ef0*=Ef;Eu0*=Eu
    A=qp*eval(w,q)*Af*Au
    A=sum((A.polcoef(i)+o)*X**i for i in range(deg(A)+1))
    R,A,C=decompose(A,f,u,M,J,p,pr,k)
    # f pole reduction, primitive y*Hf/f^m.
    fp=P.deriv(f);iv=exact_invmod(fp,f)
    Hf=[P(0)]*(M+1);Hu=[P(0)]*(J+1)
    for m in range(M,0,-1):
        Z=rem(rem(A,f)*iv,f);Q=quo(A-fp*Z,f)
        Hf[m]=-Z/(2*m-1);A=Q+2*P.deriv(Z)/(2*m-1)
    R+=A
    # u pole reduction: d(y*S/u^(m-1)).
    up=P.deriv(u);iv2=exact_invmod(-2*f*up,u)
    for m in range(J,1,-1):
        S=rem(rem(C,u)*iv2,u)/(m-1)
        term=(2*f*P.deriv(S)+fp*S)*u-2*(m-1)*f*up*S
        Q,err=P.divrem(C-term,u); assert polzero(err,p,k)
        Hu[m-1]=S;C=Q
    q0,r=P.divrem(C,u);R+=q0
    assert polzero(r-p*w,p,k),('residue mismatch',r-p*w)
    # horizontal part
    for j in range(deg(R)-(d-1),-1,-1):
        b=R.polcoef(j+d-1)/(2*j+d)
        R-=b*((2*j*X**(j-1)*f if j else 0)+X**j*fp)
        assert R.polcoef(j+d-1)==0
        R=chop(R,j+d-2);Hf[0]+=b*X**j
    print('REDUCED THIRD',u,'p',p,'K',K,'precision cohomology',P.padicprec(R,p),'residue OK mod',p**k,flush=True)
    return col([R.polcoef(i) for i in range(d-1)]),Hf,Hu
def tiny_nu(f,u,w,x,y,z,L):
    t=P('t')
    p0=sum(u.polcoef(i)*(x+t)**i for i in range(deg(u)+1))
    n0=sum(w.polcoef(i)*(x+t)**i for i in range(deg(w)+1))
    rat=(n0+P(f'O(t^{L})'))/p0
    A=diff_coeff(f,x,y,L)[0]
    return sum(sum(A[i]*rat.polcoef(j-i) for i in range(j+1))*(z-x)**(j+1)/(j+1) for j in range(L))
def height_anti(f,u,v,p,targets,K=8,pr=65,k=4,shift=0):
    d=deg(f);g=(d-1)//2;a.DEG=d;a.GENUS=g
    w=rem(2*v*P.deriv(u),u)
    assert rem(f-v*v,u)==0
    assert int(P.poldisc(f))%p and (deg(u)==1 or int(P.poldisc(u))%p)
    F,H,_=frobenius_functions(f,p,K,pr)
    D=dual_general(f,p,pr,min(k+3,9))
    C,Hf,Hu=reduce_third(f,u,w,p,K,pr,k+2,shift)
    psi=(P.hyperellpadicfrobenius(f,p,pr)-p*P.matid(2*g))**-1*C
    # project onto holomorphic subspace along unit-root W.
    lower=submat(D,range(g,2*g),range(g))
    cc=lower**-1*col([psi[i] for i in range(g,2*g)])
    eta=psi-D*cc
    assert all(eta[i]==0 or P.valuation(eta[i],p)>=k for i in range(g,2*g))
    if shift:
        import absolute_tau_shift as b
        b.DEG=d;b.GENUS=g; F,H,_=b.frobenius_functions(f,p,K,pr);I=b.single_integrals(f,p,F,H,targets,pr)
    else:I=single_integrals(f,p,F,H,targets,pr)
    vals=[]
    for j,(x,y) in enumerate(targets):
        assert P.valuation(eval(u,x),p)==0 and P.valuation(y,p)==0
        h=y*(sum(eval(z,x)/eval(f,x)**m for m,z in enumerate(Hf))+sum(eval(z,x)/eval(u,x)**m for m,z in enumerate(Hu)))
        J0=(h+sum(C[i]*I[i,j] for i in range(2*g))-tiny_nu(f,u,w,x,y,x**p+p*shift,18))/(1-p)
        h0=2*(J0-sum(eta[i]*I[i,j] for i in range(g)))
        vals.append(h0)
        print('HEIGHT',u,'target',x,'p',p,'value',h0,flush=True)
    return vals
def main():
    f=X**5-23*X**3+18*X**2+40*X;p=11;pr=65;o=P(f'O({p}^{pr})')
    v=height_anti(f,X+4,P(24),p,[(P(5),30+o)],K=8,pr=pr,k=4)[0]
    expected=P(6)/11+10+7*11+6*11**2+3*11**3+7*11**4
    print('EXPECTED',expected,'diff',v-expected,'valuation',P.valuation(v-expected,p),flush=True)
    assert P.valuation(v-expected,p)>=5
if __name__=='__main__':main()
