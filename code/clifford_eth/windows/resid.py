exec(open('/tmp/cl/glide4.py').read().split('s=y**2')[0])
def Bs(p,ns):
  v=vecp(p);vb=v.subs(y,1/y);out=[];W=v;cur=0
  for n in range(max(ns)+1):
    if n in ns: out.append(lp(sp.expand((vb.T*J*W)[0])))
    W=(A*W).applyfunc(sp.expand)
  return out
for p in ('IXIYYZY','IYXIYYZ','IXXZXIX','XYZXY'):
  for P in (4,8):
    B=Bs(p,[0,P,2*P,3*P])
    print(p,'p=',P,'residue-0 exps of B_0,B_p,B_2p,B_3p:',[sorted(e for e in b if e%P==0) for b in B],flush=True)
