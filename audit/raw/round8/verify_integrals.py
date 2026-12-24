from local_integrals import *
from qc_logs import get_logs
from unit_root import compute,encode
def get_points(s,p,pr):
    f=make_f(s);base=points_for(f,p,pr);o=P(f'O({p}^{pr})')
    P0=(3,34) if s=='+---+-++' else ((2,9) if s=='+-+-+---' else ((2,1) if s=='+-------' else (0,1)))
    assert int(eval(f,P0[0]))==P0[1]**2 and P0[1]%p
    return [(P(P0[0]),P0[1]+o) if int(x)%p==P0[0]%p else (x,y) for x,y in base],P0
def compute_all(s,p,K,pr,k):
    f=make_f(s);points,P0=get_points(s,p,pr)
    F,I=integrals(f,p,K,pr,points)
    F0=P.hyperellpadicfrobenius(f,p,pr)
    assert modzero(F-F0,p,k),('F mismatch',F-F0)
    idx=next(j for j,(x,y) in enumerate(points) if int(x)==P0[0])
    for choice in range(4):
        try:
            v,N=get_logs(s,p,pr=240,choice=choice,k=k+4,explicit=[(X-P0[0],P(P0[1]))],allowed_x=set(range(p)))
            # get_logs returns log(ND)/p; verify that N*I agrees at the requested precision.
            assert all(intmod(N*I[i,idx]-p*v[0][i],p,k)==0 for i in range(3))
            print(s,p,'Kedlaya-vs-Jacobian known point verified',P0,'translator',choice,flush=True)
            break
        except Exception as e:print('Jacobian retry',s,p,choice,repr(e),flush=True)
    else:raise ValueError('Jacobian cross check failed')
    return points, I
def main():
    data=json.load(open('unit_root.json'));out={}
    for s,row in data.items():
        p=row['p']
        try:
            points,I=compute_all(s,p,8,42,4)
            points2,I2=compute_all(s,p,10,58,4)
            # sqrt branch can differ across precision? stabilize if needed.
            for j,(x,y) in enumerate(points):
                assert x==points2[j][0]
                if intmod(y-points2[j][1],p,1)!=0:
                    I2[j]=-I2[j]
            assert modzero(I-I2,p,4)
            _,_,_,_,D=compute(s,p,24,8)
            rowout=[]
            for j,(x,y) in enumerate(points):
                if any(P.valuation(I[i,j],p)<0 for i in range(6)):
                    print('negative valuation',s,p,int(x),flush=True);continue
                A=(D.mattranspose()*I)[j]
                # d tau / dx = -2 sum omega_i/dx * integral(dual_i), at P.
                dh=-sum(x**i*A[i] for i in range(3))/y
                rowout.append({'x':int(x),'y_mod_p4':intmod(y,p,4),'I_mod_p4':[intmod(I[i,j],p,4) for i in range(6)],'tau_dx_mod_p4':intmod(dh,p,4)})
            out[s]={'p':p,'precision':4,'disks_positive_branch':rowout}
            print('INTEGRALS VERIFIED',s,p,len(rowout),'disk pairs',flush=True)
        except Exception as e:
            print('FAILED',s,p,repr(e),flush=True)
        open('local_integrals.json','w').write(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
