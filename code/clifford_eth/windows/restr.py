import os,pickle,time
exec(open('/tmp/cl/linpump.py').read().split("DP=mpow")[0])
s_=(1<<P)-1
ct0=1<<pos[(0,0)]
def dual_digits(f,nn,nd):
  ds=[(nn>>i)&1 for i in range(nd)]
  for dgt in reversed(ds): f=dual(f,D0 if dgt==0 else D1)
  return f
restrict=lambda f: sum(par(f&b)<<i for i,b in enumerate(Vinv))
def rankf(fs):
  piv={}
  for f in fs:
    v=f
    while v:
      h=v.bit_length()-1
      if h in piv: v^=piv[h]
      else: piv[h]=v;break
  return piv
def ell(n):  # CT(R^x_n) as functional on V_inv
  nd=max(n.bit_length(),1)+P
  return restrict(dual_digits(ct0,n,nd))
R=[ell(k*s_) for k in range(1,1<<P)]
F=R+[ell(k*s_) for k in range(1<<P,int(os.environ.get('KF','512')))]
pr,pf=rankf(R),rankf(F)
print(os.environ['CIRC'],'P',P,'d',d,'| rank restricted (k<2^P):',len(pr),' rank full (k<KF):',len(pf),'=> restricted implies full:',len(pr)==len(pf))
