exec(open('/tmp/th/gen.py').read().split("if __name__")[0])
import time
def find_clique2(T,O,cmax=1024,bs=(2,4,8,16,32,64)):
  Qn=len(O)
  for b in bs:
    r=b.bit_length()-1;Z=[0];q=0
    while True:
      q=ev_from(T,O,q,[0]*r)
      if q in Z: break
      Z.append(q)
    for c in range(1,cmax+1):
      Lc=c.bit_length();ok=True
      for k in range(1,Lc+2*Qn+4):
        w=bits_of(c*(b**k-1))
        if any(O[ev_from(T,O,z,w)]!=1 for z in Z): ok=False;break
      if ok: return b,c
  return None
t0=time.time()
for k in (4,5):
  fails=[];tot=0
  for s0 in (0,1):
    for ps in itertools.product('XYZ',repeat=k):
      sp={s0+i:p for i,p in enumerate(ps)};T,O=certified(sp);tot+=1
      if not find_clique(T,O): fails.append(sp)
  print(f'k={k}: exhaustive {tot}, fails with c<=64: {len(fails)} [{time.time()-t0:.0f}s]',flush=True)
  for sp in fails:
    T,O=certified(sp);f=find_clique2(T,O)
    print('   ',''.join(f'{p}{s}' for s,p in sp.items()),'states',len(O),'extended search:',f,flush=True)
