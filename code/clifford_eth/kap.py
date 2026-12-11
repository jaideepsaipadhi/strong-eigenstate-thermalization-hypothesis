import sys;sys.path.insert(0,'/tmp/th');from fast import *
for nm,v0 in [('Z0Z1',(0,B,0,B)),('X0',(B,0,0,0)),('Z0',(0,B,0,0))]:
  a=seq(v0,1<<15).astype(float);out=[]
  for n in range(8,16):
    N=1<<n;best=(np.inf,0)
    for k in np.linspace(0.0,1.6,65):
      h=1-(1+k)*a[:N];h[0]=1
      sym=np.concatenate([h[::-1],h[1:]])
      F=np.abs(np.fft.fft(sym,4*len(sym))).max()
      best=min(best,(F,k))
    F,k=best;out.append(f"2^{n}: κ={k:.2f} sup/N={F/N:.3f} ε≤{np.sqrt(F/N):.3f}")
  print(nm,'\n  '+'\n  '.join(out),flush=True)
