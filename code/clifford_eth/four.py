import sys;sys.path.insert(0,'/tmp/th');from fast import *;import time
t0=time.time()
for nm,v0 in [('Z0Z1',(0,B,0,B)),('X0',(B,0,0,0)),('Z0',(0,B,0,0)),('Z0Z1Z2',(0,B,0,B<<0))]:
  if nm=='Z0Z1Z2': continue
  a=seq(v0,1<<15);s=1-2*a.astype(float)
  out=[]
  for n in range(8,16):
    N=1<<n;F=np.abs(np.fft.fft(s[:N],8*N))/N;k=np.argmax(F)
    out.append(f"N=2^{n}: sup={F.max():.3f}@θ={k/(8*N):.4f}")
  print(nm,'\n  '+'\n  '.join(out),flush=True)
print(f'{time.time()-t0:.0f}s')
