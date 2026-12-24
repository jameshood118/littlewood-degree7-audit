from first_order_chabauty import *
import json
from math import comb
def mat(A):return P.matrix(len(A),len(A[0]),[x for r in A for x in r])
def submat(M,rs,cs):return mat([[M[r,c] for c in cs] for r in rs])
def val(a,p):return int(P.valuation(a,p)) if a!=0 else 10**9
def modzero(M,p,k):
    return all(P.padicprec(M[i,j],p)>=k and (M[i,j]==0 or P.valuation(M[i,j],p)>=k) for i in range(int(M.matsize()[0])) for j in range(int(M.matsize()[1])))
def polzero(a,p,k):
    return all(P.padicprec(a.polcoef(i),p)>=k and (a.polcoef(i)==0 or P.valuation(a.polcoef(i),p)>=k) for i in range(deg(a)+1))
def cup(f):
    # x=t^-2, y=t^-7 sqrt(1+a6*t²+...).
    # omega_i=-t^(4-2i) (1+a6*t²+...)^-1/2 dt.
    t=P('t');G=sum(int(f.polcoef(7-j))*t**(2*j) for j in range(8))
    A=(G+P('O(t^15)'))**P('-1/2')
    ws=[{4-2*i+j:-A.polcoef(j) for j in range(15) if A.polcoef(j)!=0} for i in range(6)]
    B=mat([[sum(a*b/(k+1) for k,a in wi.items() for l,b in wj.items() if k+l==-2) for wj in ws] for wi in ws])
    assert B.mattranspose()==-B and P.matdet(B)!=0
    return B
def evmat(f,M):
    Z=P.matid(6)*0;I=P.matid(6)
    for i in range(deg(f),-1,-1): Z=Z*M+f.polcoef(i)*I
    return Z
def choose_p(s):
    f=make_f(s)
    for p in map(int,S.primerange(7,50)):
        if int(P.poldisc(f))%p==0:continue
        h=P.hyperellcharpoly(P.Mod(f,p))
        if int(h.polcoef(3))%p: return p
    raise ValueError(s)
def compute(s,p,N,k):
    f=make_f(s);B=cup(f);F=P.hyperellpadicfrobenius(f,p,N)
    h=P.hyperellcharpoly(P.Mod(f,p))
    assert polzero(P.charpoly(F)-h,p,k)
    assert modzero(F.mattranspose()*B*F-p*B,p,k)
    q=P.factorpadic(h,p,N)[0];U=P(1);V=P(1)
    for a in q:
        a=monic(a)
        if P.valuation(a.polcoef(0),p)==0:U*=a
        else:V*=a
    assert deg(U)==deg(V)==3
    assert polzero(U*V-h,p,k)
    W=evmat(V,F) # image is W: generalized unit-root subspace.
    # Pick three columns with invertible bottom block and best determinant valuation.
    cs=min(combinations(range(6),3),key=lambda c:val(P.matdet(submat(W,range(3,6),c)),p))
    L=submat(W,range(6),cs);lower=submat(L,range(3,6),range(3))
    L=L*P.matinverseimage(lower,P.matid(3)) if False else L*lower**-1
    assert modzero(submat(L,range(3,6),range(3))-P.matid(3),p,k)
    assert modzero(evmat(U,F)*L,p,k)
    assert modzero(L.mattranspose()*B*L,p,k)
    C=submat(L.mattranspose()*B,range(3),range(3))
    # dual basis columns D: D^T B holomorphic = identity.
    D=L*(C.mattranspose()**-1)
    assert modzero(submat(D.mattranspose()*B,range(3),range(3))-P.matid(3),p,k)
    assert modzero(D.mattranspose()*B*D,p,k)
    assert modzero(evmat(U,F)*D,p,k)
    return B,F,U,V,D
def encode(M,p,k):
    return [[intmod(M[i,j],p,k) for j in range(int(M.matsize()[1]))] for i in range(int(M.matsize()[0]))]
def main():
    result={}
    for s in json.load(open('round5_final.json'))['remaining']:
        p=choose_p(s)
        B,F,U,V,D=compute(s,p,24,8);B2,F2,U2,V2,D2=compute(s,p,32,8)
        assert B==B2 and modzero(F-F2,p,8) and modzero(D-D2,p,8)
        assert P.padicprec(D,p)>=8
        # p>=7 so these coefficients are integral; check.
        assert all(P.valuation(D[i,j],p)>=0 for i in range(6) for j in range(3))
        result[s]={'p':p,'precision':8,'cup':[[str(B[i,j]) for j in range(6)] for i in range(6)],'frobenius':encode(F,p,8),'dual_differentials':encode(D,p,8),'unit_root_factor':str(U),'nonunit_factor':str(V)}
        print(s,p,'cup verified', 'dual verified','D',result[s]['dual_differentials'],flush=True)
    open('unit_root.json','w').write(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':main()
