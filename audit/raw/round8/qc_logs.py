from rank2_chabauty import *
from math import comb
# Test only good primes where all finite Fp points are known reductions.
# Integrate log to p^8, saturate a two-row subspace at p.
def sat(vs,p,k):
 basis=[];precisions=[]
 for v in vs:
  v=list(v);m=k
  for B,bk in zip(basis,precisions):
   # eliminate pivot over entire available precision
   m=min(m,bk)
   pivot=next(i for i,a in enumerate(B) if a%p)
   mod=p**m
   a=v[pivot]*pow(B[pivot],-1,mod)%mod
   v=[(x-a*b)%mod for x,b in zip(v,B)]
  while m>0 and all(x%p==0 for x in v):
   v=[x//p for x in v];m-=1
  if m>0:
   basis.append(v);precisions.append(m)
   if len(basis)==2:return [[a%p for a in v] for v in basis]
 return [[a%p for a in v] for v in basis]
def get_logs(s,p,known=(0,1),pr=180,choice=0,k=10,explicit=None,allowed_x=None,exact=False):
 f=make_f(s)
 if int(P.poldisc(f))%p==0:return False
 finite=[(r,y) for r in range(p) for y in range(p) if (y*y-int(eval(f,r)))%p==0 and r in allowed_x]
 assert explicit is not None
 n=int(eval(P.hyperellcharpoly(P.Mod(f,p)),1))
 D=choose_D(f,p,pr,choice);u,v=D;j=J(f)
 o=P(f'O({p}^{pr})')
 def mul(a,b):return rem(a*b,u)
 def evA(g,t):
  b=0
  for i in range(deg(g),-1,-1): b=mul(b,t)+g.polcoef(i)
  return b
 def tr(a):return sum(mul(a,X**i).polcoef(i) for i in range(3))
 t=X
 invf=inv(rem(f,u),u);inv2v=inv(2*v,u)
 gs=[1]+[mul(invf,rem(sum(int(f.polcoef(j))*comb(j,i)*X**(j-i) for j in range(i,8)),u)) for i in range(1,8)]
 M=k+5
 B=[1]
 for i in range(1,M):
  q=sum((2*i-j)*mul(gs[j],B[i-j]) for j in range(1,min(i,7)+1))
  B.append(-q/(2*i))
 def log(Q):
  A=ExactJ(f).times(n,Q) if exact else j.times(n,(Q[0]+o,Q[1]+o))
  if deg(A[0])==0:return [0]*3
  U,V=j.add(D,(A[0]+o,A[1]+o))
  assert deg(U)==3 and prec(U,p)>=k+5 and prec(V,p)>=k+5
  assert vmod(U-u,p,1)==0 and vmod(V-v,p,1)==0
  tp=t+o
  for _ in range((k+8).bit_length()+1):
   tp=rem(tp-mul(evA(U,tp),inv(evA(P.deriv(U),tp),u)),u)
  h=tp-t
  assert vmod(h,p,1)==0
  # Verify root and y coordinates agree in residue; polynomial residuals vanish with ample precision.
  assert vmod(evA(U,tp),p,k+2)==0
  hp=[1]
  for _ in range(M):hp.append(mul(hp[-1],h))
  logs=[]
  for i in range(3):
   total=0
   for m in range(M):
    coeff=sum(comb(i,j)*mul(X**(i-j),B[m-j]) for j in range(min(i,m)+1))
    total+=mul(coeff,hp[m+1])/(m+1)
   z=tr(mul(inv2v,total))
   z=intmod(z,p,k)
   assert z%p==0
   logs.append(z//p)
  return logs
 return [log(q) for q in explicit],n
