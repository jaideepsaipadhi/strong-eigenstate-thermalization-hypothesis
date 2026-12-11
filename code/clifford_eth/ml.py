import sys;sys.path.insert(0,'/tmp/cl');import drive;from drive import *
import random,time
def Mmat_layers(layers,L=24):
  # layers: list of (tableau, offset 0 or 1); period = all layers
  T=stim.Tableau(L)
  for t,off in layers:
    for j in range(off,L,2): T.append(t,[j,(j+1)%L])
  Ui=T.inverse();c0=L//4;M=[[[] for _ in range(4)] for _ in range(4)]
  for c,(sub,kind) in enumerate([(0,'X'),(0,'Z'),(1,'X'),(1,'Z')]):
    p=stim.PauliString(L);p[2*c0+sub]=kind;q=Ui(p);xs,zs=q.to_numpy()
    for site in range(L):
      cell,s=divmod(site,2);off=cell-c0
      if xs[site]: M[2*s][c].append(off)
      if zs[site]: M[2*s+1][c].append(off)
  return M
def thr(M,kmax,N=500):
  drive.STR=strings(kmax)
  inp=' '.join(f"{len(M[r][c])} "+' '.join(map(str,M[r][c])) for r in range(4) for c in range(4))
  inp+=f"\n{N} {len(drive.STR)}\n"+'\n'.join(f"{len(v)} "+' '.join(str(b) for cell in v for b in cell) for _,_,_,v in drive.STR)
  fl=[int(x) for x in subprocess.run(['/tmp/cl/qca2'],input=inp,capture_output=True,text=True).stdout.split()]
  bad=[k for (k,_,_,_),f in zip(drive.STR,fl) if f]
  return min(bad) if bad else None
random.seed(11);t0=time.time();cnt=collections.Counter();best=[]
while time.time()-t0<100:
  nl=random.choice([2,3,4])
  layers=[(stim.Tableau.random(2),i%2) for i in range(nl if nl%2==0 else nl+1)]
  M=Mmat_layers(layers)
  if max(abs(o) for r in M for c in r for o in c)>3: continue
  k=thr(M,5);key=(len(layers),k if k else '>5');cnt[key]+=1
  if not k:
    k7=thr(M,7);best.append((len(layers),k7 if k7 else '>7'))
print(sorted(cnt.items(),key=str));print('passing k<=5 -> threshold at k<=7:',best,f'[{time.time()-t0:.0f}s]')
