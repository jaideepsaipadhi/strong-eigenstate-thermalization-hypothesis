import os
exec(open('/tmp/cl/restr.py').read().split("R=[ell(")[0])
s=s_
def span_add(piv,v):
  while v:
    h=v.bit_length()-1
    if h in piv: v^=piv[h]
    else: piv[h]=v;return True
  return False
Z=[dict() for _ in range(s)]
# seeds: l_kappa for kappa<s
for kap in range(s):
  nd=max(kap.bit_length(),1)+P
  span_add(Z[kap],dual_digits(ct0,kap,nd))
changed=True;it=0
while changed:
  changed=False;it+=1
  for kap in range(s):
    for b in (0,1):
      t=s*b+kap;kp=t//2;e=t%2
      for f in list(Z[kp].values()):
        g=dual(f,D0 if e==0 else D1)
        if span_add(Z[kap],g): changed=True
full=[restrict(f) for f in Z[0].values()]
R=[ell(k*s) for k in range(1,1<<P)]
rc=restrict(ct0)
print(os.environ['CIRC'],'rank(full+ct0)=',len(rankf(full+[rc])),'rank(restricted+ct0)=',len(rankf(R+[rc])),'=> on physical states restricted vanishing implies vanishing for ALL k:',len(rankf(full+[rc]))==len(rankf(R+[rc])))
print(os.environ['CIRC'],'exact span of {l_{s k}: all k>=0} on V_inv: rank',len(rankf(full+[restrict(ct0)])),'| with k=0 term; restricted (1<=k<2^P) rank',len(rankf(R)),'| ct0 restricted is',restrict(ct0)!=0,'| iterations',it)
