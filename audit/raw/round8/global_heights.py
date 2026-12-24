"""Global Coleman-Gross pairings on monic regular models with irreducible special fibers.
The only remaining analytic ingredient is certified series precision; computations are experimental.
"""
from trace_heights import *
from candidates import rational_divs
from sympy.matrices.normalforms import hermite_normal_form
from itertools import combinations_with_replacement
import json
def regular_model(f):
    # Monic odd degree model incl. infinity; finite bad singular points all rational and
    # local equation has a nonzero constant term modulo q^2 at the singular lift.
    for p in map(int,P.factor(abs(P.poldisc(f)))[0]):
        Q=P.factormod(f,p)
        bad=[q for q,e in zip(*Q) if e>1]
        assert all(deg(q)==1 for q in bad)
        for q in bad:
            r=int(P.lift(-q.polcoef(0)))%p
            assert int(eval(f,r))%p==0 and int(eval(f,r))%(p*p)!=0
        if p==2: assert int(eval(f,1))%4==2
    assert deg(f)%2==1 and f.pollead()==1
def inter_index(u,v,U,V):
    """Index for scheme-theoretic intersection of horizontal affine sections.
    Z[x]/(u,U,v-V), computed by integer HNF."""
    n=deg(u);cols=[]
    for h in [U,v-V]:
        for j in range(n):
            r=rem(h*X**j,u);cols.append([int(r.polcoef(i)) for i in range(n)])
    L=S.Matrix(cols).T;H=hermite_normal_form(L);assert H.shape==(n,n)
    return abs(int(H.det()))
def row_pair(I,J,g=3):
    return [I[i]*J[j]+I[j]*J[i] if i<j else I[i]*J[j] for i in range(g) for j in range(i,g)]
def rank_select(records,p,k):
    # Row candidates indexed by divisor pairs; choose independent low-loss pivots.
    chosen=[];B=[];piv=[]
    pool=[(tag,list(row),list(row)) for tag,row in records]
    while pool and len(chosen)<6:
        options=[]
        for idx,(tag,orig,row) in enumerate(pool):
            for j in range(6):
                if j in piv or row[j]==0:continue
                v=int(P.valuation(row[j],p));m=P.padicprec(row[j],p)
                if m>v and m>=k:options.append((v,idx,j))
        if not options:break
        v,idx,j=min(options); tag,orig,row=pool.pop(idx);chosen.append((tag,orig));piv.append(j)
        Bk=[z/row[j] for z in row];B.append(Bk)
        pool=[(t,o,[a-r[j]*b for a,b in zip(r,Bk)]) for t,o,r in pool]
    return chosen
def find_data(s,p,K,pr,k,shift=0):
    f=make_f(s)
    special=s=="+---+-++"
    if not special:regular_model(f)
    else:
        assert list(map(int,P.factor(abs(P.poldisc(f)))[0]))==[2,3,7,229]
        for l,r in [(7,5),(229,63)]:assert int(eval(f,r))%l==0 and int(eval(f,r))%(l*l)!=0
    a.DEG=7;a.GENUS=3
    if shift:
        import absolute_tau_shift as b
        b.DEG=7;b.GENUS=3;F,H,_=b.frobenius_functions(f,p,K,pr)
    else:F,H,_=frobenius_functions(f,p,K,pr)
    F0=P.hyperellpadicfrobenius(f,p,pr) if p>=7 else F;assert modzero(F-F0,p,k+2)
    D=dual_general(f,p,pr,k+3,F0)
    all_ds=rational_divs(s)
    if s=="+-+-+---" and p==5:
        from expand_divs import expanded
        all_ds=expanded(s,p)
    ds=[];targets=[];Is=[]
    for u,v in all_ds:
        if deg(P.gcd(P.Mod(u,p),P.Mod(P.deriv(u)*v,p)))!=0:continue
        T=target_data(f,u,v,p,pr,24,shift=shift)
        I=trace_integrals(f,p,F,H,T,pr,shift=shift)
        ds.append((u,v));targets.append(T);Is.append(I)
    records=[]
    for i,j in combinations(range(len(ds)),2):
        if deg(P.gcd(P.Mod(ds[i][0],p),P.Mod(ds[j][0],p)))!=0:continue
        if special and any(int(eval(ds[i][0],1))%l==0 and int(eval(ds[j][0],1))%l==0 for l in [2,3]):continue
        records.append(((i,j),row_pair(Is[i],Is[j])))
    # Additional known-point self-height if basis includes rational point.
    for i,(u,v) in enumerate(ds):
        if deg(u)==1:
            x=-u.polcoef(0);y=v.polcoef(0)
            if int(x) in (0,1,2,3):
                records.append(((i,i),row_pair(Is[i],Is[i])))
    chosen=rank_select(records,p,k)
    return f,F,H,F0,D,ds,targets,Is,records,chosen
def run(s,p,K=8,pr=60,k=4,shift=0,chosen_tags=None):
    f,F,H,F0,D,ds,targets,Is,records,chosen=find_data(s,p,K,pr,k,shift)
    print('CANDIDATES',s,p,'#divisors',len(ds),'#pairings',len(records),'rank',len(chosen), 'chosen',[tag for tag,r in chosen],flush=True)
    if chosen_tags is not None:
        rec=dict(records);chosen=[(tag,rec[tag]) for tag in chosen_tags]
    if len(chosen)<6:return None
    outputs={}
    for i in sorted({i for (i,j),r in chosen}):
        js=[j for (a,j),r in chosen if a==i and j!=i]
        if js:
            vs=trace_height_source(f,*ds[i],p,K,pr,k,F0,D,[(targets[j],Is[j]) for j in js],shift=shift)
            for j,hp0 in zip(js,vs):
                u,v=ds[i];U,V=ds[j]
                A=inter_index(u,v,U,V);B=inter_index(u,v,U,-V)
                assert A%p and B%p
                o=P(f'O({p}^{pr})')
                h=(hp0-2*P.log(P(A)/B+o))/4
                outputs[i,j]=h
                print('GLOBAL PAIR',s,p,i,j,tuple(map(str,ds[i])),tuple(map(str,ds[j])),'intersection indexes',A,B,'height',h,flush=True)
        if (i,i) in [tag for tag,r in chosen]:
            u,v=ds[i];assert deg(u)==1
            x=-u.polcoef(0);y=v.polcoef(0)
            o=P(f'O({p}^{pr})')
            if shift:
                import absolute_tau_shift as b
                h=b.absolute(f,p,K,pr,k,[(x,y+o)])[0]
            else:h=absolute(f,p,K,pr,k,[(x,y+o)])[0]
            outputs[i,i]=h
            print('GLOBAL DIAGONAL',s,p,i,(str(x),str(y)),'height',h,flush=True)
    rows=[r for tag,r in chosen];values=[outputs[tag] for tag,r in chosen];A=mat(rows);det=P.matdet(A)
    alpha=A**-1*col(values)
    # Our row_pair includes factor 2 on off diagonals of the symmetric height matrix.
    # On a point, h = sum diag alpha_ii I_i² + 2 sum alpha_ij I_i I_j.
    print('HEIGHT SYSTEM',s,p,'det valuation',P.valuation(det,p),'alpha',alpha,'prec',P.padicprec(alpha,p),flush=True)
    return alpha,[(tag,tuple(map(str,ds[tag[0]])),tuple(map(str,ds[tag[1]]))) for tag,r in chosen],outputs
if __name__=='__main__':
    import sys
    s=sys.argv[1] if len(sys.argv)>1 else '++-+++++'
    p=int(sys.argv[2]) if len(sys.argv)>2 else 7
    k=int(sys.argv[3]) if len(sys.argv)>3 else 4
    run(s,p,K=8,pr=65,k=k)
