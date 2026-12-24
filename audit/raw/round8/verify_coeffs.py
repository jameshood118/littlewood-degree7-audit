"""Cross-check QC coefficient vectors using independent Jacobian formal logarithms.
This tests finite p-adic arithmetic (not a rigorous Frobenius-tail certificate).
"""
from composite_rank3 import *
from qc_logs import get_logs
import sys
def verify(s,p,e,choice=0):
    R=qc_coeff(s,p,e);mod=p**e
    pts={xy for v in R.values() for xy in v}
    # Reduce repeated lift-ball representatives; keep all to test stability.
    f=make_f(s);o=P(f'O({p}^260)')
    pts=sorted(pts);Ds=list(basis[s])
    for x,t in pts:
        xx=P(x+p*t);y=P.sqrt(eval(f,xx)+o);Ds.append((X-xx,y))
    logs,n=get_logs(s,p,pr=260,choice=choice,k=9,explicit=Ds,allowed_x=set(range(p)))
    oo=P(f'O({p}^8)')
    L=mat([[z+oo for z in v] for v in logs[:3]]).mattranspose()
    Mi=L**-1
    print('INDEPENDENT LOG DET',s,p,'choice',choice,P.valuation(P.matdet(L),p),flush=True)
    for (x,t),v in zip(pts,logs[3:]):
        c=Mi*col([z+oo for z in v])
        assert all(P.valuation(z,p)>=0 for z in c)
        b=tuple(intmod(z,p,e) for z in c);bn=tuple(-z%mod for z in b)
        assert (x,t) in R.get(b,[]) or (x,t) in R.get(bn,[]),(x,t,b)
    print('INDEPENDENT COEFF CHECK PASS',s,p,e,'root representatives',len(pts),flush=True)
if __name__=='__main__':
    verify(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]) if len(sys.argv)>4 else 0)
