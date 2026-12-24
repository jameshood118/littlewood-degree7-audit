from first_order_chabauty import *
class ExactJ(J):
 def add(self,D,E):
  u1,v1=D;u2,v2=E
  if deg(u1)==0:return E
  if deg(u2)==0:return D
  a,b,d0=P.gcdext(u1,u2)
  c,e,d=P.gcdext(d0,v1+v2)
  e1=c*a;e2=c*b;e3=e
  assert e1*u1+e2*u2+e3*(v1+v2)==d
  u=quo(u1*u2,d*d)
  v=quo(e1*u1*v2+e2*u2*v1+e3*(v1*v2+self.f),d)
  v=rem(v,u)
  assert rem(self.f-v*v,u)==0
  return self.reduce(u,v)
 def double(self,D):return self.add(D,D)
