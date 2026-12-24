"""Generic translator and rank<=2 first-order Chabauty, experimental."""
from first_order_chabauty import *
from exact_cantor import ExactJ
def span(v,logs,p):
 return any(all((a-sum(c*L[i] for c,L in zip(cs,logs)))%p==0 for i,a in enumerate(v)) for cs in product(range(p),repeat=len(logs)))
def vmod(a,p,k):
 return sum(intmod(a.polcoef(i),p,k)*X**i for i in range(deg(a)+1)) if deg(a)>=0 else 0
def choose_D(f,p,pr,choice=0):
 # Find a squarefree degree-3 effective divisor over Fp.
 fm=P.Mod(f,p);Dchoices=[]
 for c in product(range(p),repeat=3):
  v0=sum(t*X**i for i,t in enumerate(c))
  v=P.Mod(v0,p);fac=P.factormod(fm-v*v,p)[0]
  for k in (1,2,3):
   for sub in combinations(fac,k):
    if sum(deg(q) for q in sub)!=3:continue
    u0=mathprod(sub)
    if deg(P.gcd(u0,v))>0:continue
    u=P.lift(u0)
    if any(u==old[0] for old in Dchoices):continue
    Dchoices.append((u,v0))
    if len(Dchoices)>choice:
     o=P(f'O({p}^{pr})')
     v=v0+o
     # Newton lift a square root modulo the fixed monic u.
     for _ in range(1+(pr-1).bit_length()):
      v=rem(v+rem(f-v*v,u)*inv(2*v,u),u)
     # Explicitly check v²=f modulo u to precision >=pr/2.
     r=rem(f-v*v,u)
     assert r==0
     return u,v
 raise ValueError('no suitable generic translator')
def mathprod(xs):
 r=1
 for x in xs:r*=x
 return r
def divs(f):
 # Search for rational Mumford divisors; each factor of f-v² is exact.
 for d in range(4):
  for cs in product(range(-2,3),repeat=d+1):
   if d>0 and cs[-1]==0:continue
   if cs[-1]<0:continue
   v=sum(c*X**i for i,c in enumerate(cs))
   for a in P.factor(f-v*v)[0]:
    if 1<=deg(a)<=3:
     u=monic(a);w=rem(v,u)
     assert rem(f-w*w,u)==0
     yield u,w
def test2(s,p,known=(0,1),pr=180,choice=0,verbose=False,exact=False):
 f=make_f(s);disc=int(P.poldisc(f))
 if disc%p==0:return None
 n=int(eval(P.hyperellcharpoly(P.Mod(f,p)),1))
 # n divisible by p not needed for uniqueness of known discs, but skip for simplicity.
 
 finite=[(r,y) for r in range(p) for y in range(p) if (y*y-int(eval(f,r)))%p==0]
 o=P(f'O({p}^{pr})');j=J(f)
 D=choose_D(f,p,pr,choice);u,v=D;assert deg(u)==3
 um=P.Mod(u,p);vm=P.Mod(vmod(v,p,1),p);den=2*vm*P.deriv(um)
 invden=inv(den,um)
 def trace(a):
  return sum(rem(a*P.Mod(X**i,p),um).polcoef(i) for i in range(3))
 def log(Q,exactQ=False):
  if exactQ:
   A=ExactJ(f).times(n,Q); A=(A[0]+o,A[1]+o) if deg(A[0]) else A
  else:A=j.times(n,Q)
  U,V=j.add(D,A)
  assert deg(U)==3 and prec(U,p)>=2 and prec(V,p)>=2
  coeff=[intmod((U-u).polcoef(i),p,2) for i in range(3)]
  assert all(t%p==0 for t in coeff)
  assert vmod(V-v,p,1)==0
  A=P.Mod(sum(t//p*X**i for i,t in enumerate(coeff)),p)
  return [modint(-trace(P.Mod(X**i,p)*A*invden),p) for i in range(3)]
 L=[];basis=[]
 for qi,q in enumerate(divs(f)):
  if qi>300:break
  try:l=log(q,exactQ=True) if exact else log((q[0]+o,q[1]+o))
  except Exception:continue
  if not span(l,L,p):
   L.append(l);basis.append(tuple(map(str,q)))
   if len(L)==2:break
 if len(L)<2:return None
 survivors=[]
 for r,y in finite:
  W=[r**i*pow(2*y if y else int(eval(P.deriv(f),r)), -1,p)%p for i in range(3)]
  known_disc=known is not None and r==known[0]%p and y in [known[1]%p,-known[1]%p]
  unique=not span(W,L,p)
  if known_disc:
   survivors.append((r,y,'known',True,unique));continue
  if y:
   a=r+p;xx=a+o;yy=liftroot(eval(f,a),p,pr)
   if intmod(yy,p,1)!=y:yy=-yy
  else:yy=p+o;xx=rootlift(f,p,r,p,pr)+o
  K=log((X-xx,yy))
  ts=[t for t in range(p) if span([(a+n*t*b)%p for a,b in zip(K,W)],L,p)]
  if ts:survivors.append((r,y,ts,False,unique))
 success=all(k and z for r,y,t,k,z in survivors)
 if verbose or success:print(s,p,'#J',n,'basis',basis,'L',L,'D',str(u),'survivors',survivors,'SUCCESS',success,flush=True)
 return success
if __name__=='__main__':
 for l in open('magma_genus3_ranks.txt'):
  s,r=l.split()
  if r!='2':continue
  f=make_f(s);known=(0,1) if s[-1]=='+' else (2,isqrt(int(eval(f,2)))) if int(eval(f,2))>=0 and isqrt(int(eval(f,2)))**2==int(eval(f,2)) else None
  for p in [3,5,7,11]:
   try:
    if test2(s,p,known=known,verbose=True):
     assert test2(s,p,known=known,pr=220,choice=1,verbose=True);break
   except Exception as e:print('SKIP',s,p,repr(e),flush=True)
