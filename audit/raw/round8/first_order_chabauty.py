"""Experimental rank-one first-order Chabauty for odd-degree hyperelliptic curves.
Requires certified rank upper bound 1, a known point with nonzero log, good odd p.
All arithmetic in PARI Q_p; precision checks are explicit. This is a new implementation
requiring independent review, not a library Chabauty implementation."""
from cypari2 import Pari
import sympy as S
from itertools import product,permutations,combinations
from math import isqrt
P=Pari(); P.allocatemem(128_000_000,silent=True);X=P('x')
def deg(a):return -1 if a==0 else int(a.poldegree())
def monic(a):return a/a.pollead()
def rem(a,b):return P.divrem(a,b)[1]
def quo(a,b):return P.divrem(a,b)[0]
# Polynomial inversion over Qp via Bezout, only when gcd is constant.
def det(A):
 n=len(A);s=0
 for perm in permutations(range(n)):
  inversions=sum(perm[i]>perm[j] for i in range(n) for j in range(i+1,n))
  t=(-1)**inversions
  for i in range(n):t*=A[i][perm[i]]
  s+=t
 return s
def inv(a,m):
 # Cramer's rule for the multiplication-by-a matrix mod monic m:
 # avoids approximate Euclidean gcds and uses a verified nonzero determinant.
 n=deg(m)
 cols=[rem(a*X**i,m) for i in range(n)]
 A=[[c.polcoef(j) for c in cols] for j in range(n)]
 D=det(A);assert D!=0
 v=0
 for k in range(n):
  B=[row[:] for row in A]
  for i in range(n):B[i][k]=int(i==0)
  v+=det(B)/D*X**k
 return v
def prec(a,p):
 return min((int(P.padicprec(a.polcoef(i),p)) for i in range(deg(a)+1) if a.polcoef(i).type()=='t_PADIC'),default=10**9)
class J:
 def __init__(self,f,g=3):self.f=f;self.g=g;self.O=(X**0,X*0)
 def reduce(self,u,v):
  u=monic(u);v=rem(v,u)
  while deg(u)>self.g:
   U=quo(self.f-v*v,u); U=monic(U);v=rem(-v,U);u=U
  return u,v
 def double(self,D):
  u,v=D
  if deg(u)==0:return D
  w=rem(quo(self.f-v*v,u)*inv(2*v,u),u)
  return self.reduce(u*u,v+u*w)
 def add(self,D,E):
  a,b=D;c,d=E
  if deg(a)==0:return E
  if deg(c)==0:return D
  assert not (a==c and b==d), "ambiguous equality in addition"
  w=rem((d-b)*inv(a,c),c)
  return self.reduce(a*c,b+a*w)
 def times(self,n,D):
  R=self.O
  while n:
   if n%2:R=self.add(R,D)
   n//=2
   if n:D=self.double(D)
  return R
def liftroot(n,p,pr):return P.sqrt(n+P(f'O({p}^{pr})'))
def intmod(z,p,k):
 assert P.padicprec(z,p)>=k
 return int(P.lift(z))%(p**k)
def eval(a,r):return P.subst(a,X,r)
def modint(z,p):return int(P.lift(z))%p
def rootlift(f,y,r,p,pr): # x root of f(x)=y², derivative a unit
 mod=p;n=r
 F=[int(f.polcoef(i)) for i in range(deg(f)+1)]
 def ev(t,C):
  a=0
  for c in reversed(C):a=a*t+c
  return a
 derivative=ev(n,[i*F[i] for i in range(1,len(F))])%p
 ider=pow(derivative,-1,p)
 for k in range(1,pr):
  n-=(((ev(n,F)-y*y)//mod)*ider%p)*mod
  mod*=p;n%=mod
 return n
def line(w,L,p):return any(all((a-k*b)%p==0 for a,b in zip(w,L)) for k in range(p))
def make_f(s):return sum((1 if a=='+' else -1)*X**(7-i) for i,a in enumerate(s))
def test(s,p,known=(0,1),pr=90,verbose=False,choice=0,basis=None):
 f=make_f(s);disc=int(P.poldisc(f))
 if disc%p==0:return None
 n=int(eval(P.hyperellcharpoly(P.Mod(f,p)),1))
 if n%p==0:return None
 finite=[(r,y) for r in range(p) for y in range(p) if (y*y-int(eval(f,r)))%p==0]
 # D0 split, distinct x and y !=0
 rs=list(dict.fromkeys(r for r,y in finite if y!=0))
 if len(rs)<3:return None
 choices=list(combinations(rs,3));rr=list(choices[choice%len(choices)])
 o=P(f'O({p}^{pr})');j=J(f)
 D=j.O
 for r in rr:
  y=liftroot(eval(f,r),p,pr)
  D=j.add(D,(X-r,y))
 u,v=D
 assert deg(u)==3
 du=P.deriv(u)
 # log(n*[Q-infty])/p mod p from translation D+nQ, in same residue disk in J.
 def log_div(Q):
  A=j.times(n,Q);B=j.add(D,A);U,V=B
  assert deg(U)==3 and prec(U,p)>=2 and prec(V,p)>=2
  for r in rr:
   assert intmod(eval(U-u,r),p,1)==0 and intmod(eval(V-v,r),p,1)==0
  L=[]
  for i in range(3):
   t=0
   for r in rr:
    delta=intmod(eval(U-u,r),p,2)//p
    denom=(2*intmod(eval(v,r),p,1)*intmod(eval(du,r),p,1))%p
    t=(t-r**i*delta*pow(denom,-1,p))%p
   L.append(t)
  return L
 # log of non-torsion P0; if primitive none of the p-adic line can escape the mod-p span.
 L=log_div((X-known[0]-o,known[1]+o) if basis is None else basis)
 if not any(L):return None
 survivors=[]
 for r,y in finite:
  if y:
   a=r+p;xx=a+o;yy=liftroot(eval(f,a),p,pr)
   if intmod(yy,p,1)!=y:yy=-yy
   W=[(r**i*pow(2*y,-1,p))%p for i in range(3)]
  else:
   # simple root, use y as parameter, nonzero lift.
   yy=p+o;xx=rootlift(f,p,r,p,pr)+o
   W=[r**i*pow(int(eval(P.deriv(f),r))%p,-1,p)%p for i in range(3)]
  K=log_div((X-xx,yy))
  ts=[t for t in range(p) if line([(a+n*t*b)%p for a,b in zip(K,W)],L,p)]
  if not ts:continue
  known_disc=(known is not None and r==known[0]%p and y in (known[1]%p,-known[1]%p))
  unique=not line(W,L,p)
  survivors.append((r,y,ts,known_disc,unique))
 success=all(k and u for r,y,t,k,u in survivors)
 if verbose or success: print(s,p,'#J',n,'L',L,'D',rr,'survivors',survivors,'SUCCESS',success,flush=True)
 return success
if __name__=='__main__':
 for s,p in (('++---+++',17),('+-++--++',11),('+-----++',43)):
  for choice in (0,1):
   assert test(s,p,pr=180,choice=choice,verbose=True)
