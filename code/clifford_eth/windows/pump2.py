exec(open('/tmp/cl/pump.py').read().split("stats={")[0])
for mask in (258,459):
  vec=np.zeros(n,dtype=np.uint8)
  for i in range(len(Vb)):
    if mask>>i&1: vec^=Vb[i]
  x=tup(vec)
  found=None
  for Lp in (4,8,12,16):
    for k in range(1,600):
      if all(ctval(x,k*((1<<(m*Lp))-1)) for m in range(1,10)): found=(k,Lp);break
    if found: break
  # chain values pattern of x: CT(R_n) n<64
  print(mask,'pumping',found,'| CT(R^x_n) n<48:',''.join(str(ctval(x,nn)) for nn in range(48)))
