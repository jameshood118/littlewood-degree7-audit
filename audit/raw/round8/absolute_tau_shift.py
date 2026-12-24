"""Experimental local p-adic self-height from Frobenius and invariant double integration.
References: Balakrishnan-Besser-Mueller arXiv:1302.2944, BBK arXiv:1004.4936;
derivation of the antisymmetric Frobenius identity in README.
"""
from local_integrals import *
from unit_root import mat,submat,modzero,polzero,val
from math import lcm
import json
def chop(A,n):
    return sum(A.polcoef(j)*X**j for j in range(n+1)) if n>=0 else P(0)
def exact_invmod(a,f):
    A,B,c=P.gcdext(a,f); assert deg(c)==0
    q=rem(A/c,f);assert rem(q*a,f)==1
    return q
def polyadd(A,B):return A+B
def frobenius_functions(f,p,K,pr):
    """F^*omega_i=sum_j F[j,i]omega_j+d(y*h_i), h_i=sum S_m/f^m."""
    o=P(f'O({p}^{pr})');fp=P.deriv(f);iv=exact_invmod(fp,f)
    q=X**p+p; qp=P.deriv(q); E=eval(f,q)-f**p; assert vmin(E,p)>=1
    B=[P(1)];powers=[P(1)]
    for k in range(1,K):
        B.append(-B[-1]*P(2*k-1)/(2*k));powers.append(powers[-1]*E)
    M=(p-1)//2+p*(K-1)
    H=[];rows=[]
    for i in range(DEG-1):
        H_i=[P(0) for _ in range(M+1)];R=P(0)
        for k in reversed(range(K)):
            A=qp*B[k]*q**i*powers[k];A=sum((A.polcoef(j)+o)*X**j for j in range(deg(A)+1))
            m=(p-1)//2+p*k
            while m:
                S0=rem(rem(A,f)*iv,f)
                R0=quo(A-fp*S0,f)
                den=2*m-1
                H_i[m]-=S0/den
                A=R0+2*P.deriv(S0)/den
                m-=1
            R+=A
        for k in range(deg(R)-(DEG-1),-1,-1):
            a=R.polcoef(k+DEG-1)/(2*k+DEG)
            R-=a*((2*k*X**(k-1)*f if k else 0)+X**k*fp)
            assert R.polcoef(k+DEG-1)==0
            R=chop(R,k+DEG-2);H_i[0]+=a*X**k
        H.append(H_i);rows.append([R.polcoef(j) for j in range(DEG-1)])
    return mat(rows).mattranspose(),H,M
def evaluate_h(H,f,a):
    z=eval(f,a)
    return [sum(eval(h,a)/z**m for m,h in enumerate(hs)) for hs in H]
def col(v):return P.Col(v)
def Tdot(a,M,b):return (col(a).mattranspose()*M*col(b))[0]
def frob_R(f,F,H,M,T,p,pr):
    """R'= Xvec^T F T h + f h'^T T h. Return rational primitive terms and r/f log remainder."""
    fp=P.deriv(f); iv=exact_invmod(fp,f)
    ns=[]
    for hs in H:
        n=P(0)
        for j,h in enumerate(hs):n=n*f+h
        ns.append(n)
    # h_i=ns_i/f^M. The cross-term h^T T h vanishes since T skew.
    A=P(0);V=F*T
    for i in range(DEG-1):
        for j in range(DEG-1):
            if V[i,j]!=0:A+=V[i,j]*X**i*ns[j]
    A*=f**(M-1)
    for i in range(DEG-1):
        for j in range(i+1,DEG-1):
            if T[i,j]!=0: A+=T[i,j]*(P.deriv(ns[i])*ns[j]-P.deriv(ns[j])*ns[i])
    m=2*M-1
    R=[P(0) for _ in range(m)]
    while m>1:
        S0=rem(rem(A,f)*iv,f)
        R0=quo(A-fp*S0,f)
        R[m-1]=-S0/(m-1)
        A=R0+P.deriv(S0)/(m-1)
        m-=1
    q,r=P.divrem(A,f);R[0]=sum(q.polcoef(j)*X**(j+1)/(j+1) for j in range(deg(q)+1))
    return R,r
def log_trace(f,r,a,p,pr):
    assert int(eval(f,a))%p!=0
    o=P(f'O({p}^{pr})')
    fp=P.deriv(f);iv=exact_invmod(fp,f)
    # Use p-adic coefficients in the etale algebra (unramified at p).
    z=P.Mod(a-X+o,f)
    e=lcm(*[p**deg(q)-1 for q in P.factormod(f,p)[0]])
    w=z**e-1; assert all(int(P.valuation(w.lift().polcoef(i),p))>=1 for i in range(deg(w.lift())+1) if w.lift().polcoef(i)!=0)
    u=P.Mod(0,f);w0=P.Mod(1,f)
    for j in range(1,pr+5):
        w0*=w;u+=(-1)**(j+1)*w0/j
    return P.trace(P.Mod(r*iv,f)*u/e)
def normalize_constant(f,F,H,T):
    """constant term at infinity of H^T T F^T I, t=x^(-1/2), y~t^-7."""
    G=sum(f.polcoef(DEG-j)*X**j for j in range(DEG+1))
    maxdeg=max(deg(hs[0]) for hs in H)
    nmax=maxdeg+20
    sqrtG=(G+P(f'O(x^{nmax})'))**P('1/2')
    invsqrt=(G+P(f'O(x^{nmax})'))**P('-1/2')
    # Only H horizontal and vertical m=1 can contribute const with I, whose min exponent is -5.
    hs=[];ints=[]
    for i in range(DEG-1):
        Hh={}
        for m in range(deg(H[i][0])+1):
            h=H[i][0].polcoef(m)
            for j in range(nmax):
                e=-DEG-2*m+2*j
                if e>2*GENUS-1:break
                Hh[e]=Hh.get(e,P(0))+h*sqrtG.polcoef(j)
        for m in range(deg(H[i][1])+1):
            h=H[i][1].polcoef(m)
            for j in range(nmax):
                e=DEG-2*m+2*j
                if e>2*GENUS-1:break
                Hh[e]=Hh.get(e,P(0))+h*invsqrt.polcoef(j)
        hs.append(Hh)
        Ir={}
        for j in range(nmax):
            e=DEG-2-2*i+2*j
            Ir[e]=-invsqrt.polcoef(j)/e
        ints.append(Ir)
    V=T*F.mattranspose()
    return sum(h*V[i,j]*ints[j].get(-e,P(0)) for i in range(DEG-1) for j in range(DEG-1) for e,h in hs[i].items())
def diff_coeff(f,x,y,L):
    """Coefficients of omega_i in x+t."""
    t=P('t');u=sum(f.polcoef(j)*(x+t)**j for j in range(DEG+1));u=1+sum(u.polcoef(j)/y**2*t**j for j in range(1,8));B=[P(1)]
    for n in range(1,L):
        B.append(-sum((2*n-j)*u.polcoef(j)*B[n-j] for j in range(1,min(n,DEG)+1))/(2*n))
    return [[sum(comb(i,j)*x**(i-j)*B[n-j] for j in range(min(i,n)+1))/(2*y) for n in range(L)] for i in range(DEG-1)]
def tiny_tensor(f,x,y,z,I,V,L):
    """Integral x to z of omega^T V * (I+ integral_x^t omega)."""
    delta=z-x
    A=diff_coeff(f,x,y,L)
    # dot product with I and double term only for total degree < L.
    R=P(0)
    for i in range(DEG-1):
        for j in range(DEG-1):
            if V[i,j]==0:continue
            R+=V[i,j]*I[j]*sum(A[i][m]*delta**(m+1)/(m+1) for m in range(L))
            R+=V[i,j]*sum(A[i][m]*A[j][n]*delta**(m+n+2)/(n+1)/(m+n+2) for m in range(L-1) for n in range(L-1-m))
    return R
def shuffle_constant(f,E):
    d=deg(f);g=(d-1)//2
    G=sum(f.polcoef(d-j)*X**j for j in range(d+1))
    invsqrt=(G+P(f'O(x^{2*d})'))**P('-1/2')
    Is=[{d-2-2*i+2*j:-invsqrt.polcoef(j)/(d-2-2*i+2*j) for j in range(2*d)} for i in range(d-1)]
    # The normalized integrals from infinity have CT=0 individually, but CT(I_i*I_j)
    # may not vanish for meromorphic forms. The shuffle identity requires this constant.
    return sum(E[i,j]*a*Is[j].get(-e,P(0)) for i in range(d-1) for j in range(d-1) for e,a in Is[i].items())
def absolute(f,p,K,pr,k,points):
    global DEG,GENUS
    DEG=deg(f); GENUS=(DEG-1)//2; s=str(f); B=cup_general(f);T=B**-1
    F,H,M=frobenius_functions(f,p,K,pr)
    F0=P.hyperellpadicfrobenius(f,p,pr) if p>=DEG else F
    assert modzero(F-F0,p,k)
    print('FROBENIUS',s,p,K,pr,'M',M,flush=True)
    # Independently calculated single integrals; verify all evaluation primitives agree.
    I=single_integrals(f,p,F,H,points,pr)
    R,r=frob_R(f,F,H,M,T,p,pr)
    c=normalize_constant(f,F,H,T)
    print('RATIONAL PRIMITIVE',s,'p-adic precisions',P.padicprec(r,p),P.padicprec(c,p),flush=True)
    D=dual_general(f,p,max(24,pr),min(k+2,8),F0)
    U=mat([[int(i==j) for j in range(GENUS)] for i in range(DEG-1)])
    E=U*D.mattranspose() # tau = -Z - I^T E I + CT(I^T E I)
    ct=shuffle_constant(f,E);print("SHUFFLE CONSTANT",ct,flush=True)
    out=[]
    for j,(x,y) in enumerate(points):
        i0=[I[i,j] for i in range(DEG-1)]
        h=[y*i for i in evaluate_h(H,f,x)]
        rhs=Tdot(h,T*F.mattranspose(),i0)+sum(eval(a,x)/eval(f,x)**m for m,a in enumerate(R))+log_trace(f,r,x,p,pr)-c
        dz=tiny_tensor(f,x,y,x**p+p,i0,T,16)
        Z=(rhs-dz)/(1-p);tau=-Z-Tdot(i0,E,i0)+ct
        out.append(tau)
        print('TAU',s,p,int(x),'precision',P.padicprec(tau,p),'value',tau,flush=True)
    # Cross-check the changes in tau directly from the defining tiny double integral.
    for a in range(len(points)):
        for b in range(a+1,len(points)):
            x,y=points[a];z,w=points[b]
            if intmod(z-x,p,1) or intmod(w-y,p,1):continue
            i0=[I[i,a] for i in range(DEG-1)]
            d=-2*tiny_tensor(f,x,y,z,i0,E,16)
            assert P.padicprec(out[b]-out[a]-d,p)>=k and intmod(out[b]-out[a]-d,p,k)==0,(out[b]-out[a]-d)
            print('TINY CHECK',int(x),int(z),'mod',p**k,flush=True)
    return out

def cup_general(f):
    t=P('t');d=deg(f);G=sum(f.polcoef(d-j)*t**(2*j) for j in range(d+1))
    A=(G+P(f'O(t^{2*d+1})'))**P('-1/2')
    ws=[{d-3-2*i+j:-A.polcoef(j) for j in range(2*d+1) if A.polcoef(j)!=0} for i in range(d-1)]
    B=mat([[sum(a*b/(k+1) for k,a in wi.items() for l,b in wj.items() if k+l==-2) for wj in ws] for wi in ws])
    assert B.mattranspose()==-B and P.matdet(B)!=0
    return B
def evmat_general(f,M):
    n=int(M.matsize()[0]);Z=P.matid(n)*0;I=P.matid(n)
    for i in range(deg(f),-1,-1): Z=Z*M+f.polcoef(i)*I
    return Z
def dual_general(f,p,N,k,F=None):
    g=(deg(f)-1)//2;n=2*g;B=cup_general(f);F=P.hyperellpadicfrobenius(f,p,N) if F is None else F
    h=P.hyperellcharpoly(P.Mod(f,p));assert polzero(P.charpoly(F)-h,p,k)
    assert modzero(F.mattranspose()*B*F-p*B,p,k)
    U=P(1);V=P(1)
    for a in P.factorpadic(h,p,N)[0]:
        a=monic(a)
        if P.valuation(a.polcoef(0),p)==0:U*=a
        else:V*=a
    assert deg(U)==deg(V)==g and polzero(U*V-h,p,k)
    W=evmat_general(V,F)
    cs=min(combinations(range(n),g),key=lambda c:val(P.matdet(submat(W,range(g,n),c)),p))
    L=submat(W,range(n),cs);L=L*submat(L,range(g,n),range(g))**-1
    assert modzero(evmat_general(U,F)*L,p,k)
    C=submat(L.mattranspose()*B,range(g),range(g))
    D=L*C.mattranspose()**-1
    assert modzero(submat(D.mattranspose()*B,range(g),range(g))-P.matid(g),p,k)
    assert modzero(D.mattranspose()*B*D,p,k)
    return D
def single_integrals(f,p,F,H,points,pr):
    B=[];n=deg(f)-1
    for x,y in points:
        a=[y*h for h in evaluate_h(H,f,x)];D=x**p+p-x
        C=diff_coeff(f,x,y,pr//2)
        tiny=[sum(C[i][j]*D**(j+1)/(j+1) for j in range(pr//2)) for i in range(n)]
        B.append([u-v for u,v in zip(a,tiny)])
    return (P.matid(n)-F.mattranspose())**-1*mat(B).mattranspose()

if __name__=='__main__':
    f=X**3*(X-1)**2+1;p=11;pr=55;k=4;o=P(f'O({p}^{pr})')
    pts=[(P(0),1+o),(P(2),-3+o),(P(13),P.sqrt(eval(f,13)+o))]
    if intmod(pts[-1][1]-pts[1][1],p,1):pts[-1]=(pts[-1][0],-pts[-1][1])
    v=absolute(f,p,8,pr,k,pts);print('SHIFT RESULTS',[intmod(z,p,k) for z in v])
