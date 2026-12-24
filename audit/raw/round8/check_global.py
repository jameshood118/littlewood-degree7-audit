from global_heights import *
from field_filter import allowed
import sys
s=sys.argv[1] if len(sys.argv)>1 else '++-+++++'
p=int(sys.argv[2]) if len(sys.argv)>2 else 7
K=int(sys.argv[3]) if len(sys.argv)>3 else 10
pr=75;k=5
f=make_f(s);o=P(f'O({p}^{pr})')
alpha,tags,outputs=run(s,p,K,pr,k)
a.DEG=7;a.GENUS=3;F,H,_=frobenius_functions(f,p,K,pr)
points=[(P(x),P(y)+o) for x in range(3) for y in range(1,100) if int(eval(f,x))==y*y and y%p]
print('KNOWN POINTS',points,'allowed',allowed(s,p),flush=True)
I=a.single_integrals(f,p,F,H,points,pr)
tau=a.absolute(f,p,K,pr,k,points)
for j,(x,y) in enumerate(points):
    v=[I[i,j] for i in range(3)];q=sum(b*c for b,c in zip(alpha,row_pair(v,v)))
    print('SELF TEST',s,p,int(x),'tau mod',p**k,intmod(tau[j],p,k),'diff valuation',P.valuation(tau[j]-q,p),flush=True)
