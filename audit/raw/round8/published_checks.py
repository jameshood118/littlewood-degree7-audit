"""Independent published examples. The separately printed local number in
BBM 2013 Sec 7.2 is inconsistent with its global-height relation; retain both.
"""
from absolute_tau_gen import *
f=X**3-3024*X+70416;p=7;pr=75;k=7;o=P(f'O({p}^{pr})')
v=absolute(f,p,12,pr,k,[(P(60),-324+o)])[0]
expect=769888
print('ELLIPTIC published local',expect,'computed',intmod(v,p,k),flush=True)
assert intmod(v,p,k)==expect
f=X**3*(X-1)**2+1;p=11;o=P(f'O({p}^{pr})')
v=absolute(f,p,12,pr,k,[(P(2),-3+o)])[0]
global_pub=4798453
via_global=global_pub+P(2)/3*P.log(2+o)
print('GENUS TWO printed local 1432508; computed',intmod(v,p,k),'via published global relation',intmod(via_global,p,k),flush=True)
assert intmod(v,p,k)==intmod(via_global,p,k)
