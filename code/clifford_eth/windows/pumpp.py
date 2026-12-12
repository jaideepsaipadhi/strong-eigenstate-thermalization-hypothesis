exec(open('/tmp/cl/quotp.py').read())
import itertools
# V_inv basis vectors in V coords
Vb=[];piv={}
for row in Vrows.astype(np.uint8):
  v=int(''.join(map(str,row)),2)
  while v:
    h=v.bit_length()-1
    if h in piv: v^=piv[h]
    else: piv[h]=v;Vb.append(row.copy());break
print('V_inv basis',len(Vb))
def ctval(x,nn):  # CT(R^x_nn) via digit reading
  st=x
  while nn:
    st=D(st,nn&1);nn>>=1
  return 1 if 0 in st[0] else 0
def inQ(x): return all(0 not in S for S in ext([set(c) for c in x],120))
stats={'orbit hits Q':0,'pumping found':0,'no pumping':0};nop=[]
for mask in range(1,1<<len(Vb)):
  vec=np.zeros(n,dtype=np.uint8)
  for i in range(len(Vb)):
    if mask>>i&1: vec^=Vb[i]
  x=tup(vec);orb=[x]
  for _ in range(4): orb.append(D(orb[-1],0))
  if any(inQ(z) for z in orb): stats['orbit hits Q']+=1;continue
  found=False
  for Lp in (4,8):
    for k in range(1,64):
      if all(ctval(x,k*((1<<(m*Lp))-1)) for m in range(1,13)): found=(k,Lp);break
    if found: break
  if found: stats['pumping found']+=1
  else: stats['no pumping']+=1;nop.append(mask)
print(stats,'examples without pumping:',nop[:5])
