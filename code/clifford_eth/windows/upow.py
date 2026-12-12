exec(open('/tmp/cl/epsform.py').read().split("def test")[0])
for q in (4,8,16,32,64):
  L=2*q;Ui=build(L,2,lay4)
  res=None
  for N in [2**k for k in range(1,12)]:
    ok=True;signs=set()
    for j in (0,1):
      for P in ('X','Z'):
        O=stim.PauliString(L);O[j]=P;c=O
        for _ in range(N): c=Ui(c)
        if c==O: signs.add(+1)
        elif c==-O: signs.add(-1)
        else: ok=False
    if ok: res=(N,signs);break
  print(q,'cells: smallest 2^k with U^N fixing single-site X,Z (up to sign):',res,'| 4q=',4*q,flush=True)
