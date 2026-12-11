exec(open('/tmp/cl/lazy2.py').read())
src=open('/tmp/cl/climb.py').read();exec(src[:src.index("STRC={}")])
import subprocess,sys,pickle,collections
P4={'I':(0,0),'X':(1,0),'Y':(1,1),'Z':(0,1)}
def window_strings(m,w):
  out=[]
  for s0 in range(m):
    if w==1: words=['X','Y','Z']
    else: words=[a+''.join(mid)+b for a in 'XYZ' for b in 'XYZ' for mid in itertools.product('IXYZ',repeat=w-2)]
    for word in words:
      nc=(s0+w-1)//m+1;v=[[0]*(2*m) for _ in range(nc)]
      for i,p in enumerate(word):
        cell,sub=divmod(s0+i,m);x,z=P4[p];v[cell][2*sub]=x;v[cell][2*sub+1]=z
      out.append((w,s0,word,v))
  return out
WS={w:window_strings(2,w) for w in range(1,8)}
def scan_window(lay,wmax,N=230):
  M=Mmat_gen(2,lay);n=4
  if max(abs(o) for r in M for c in r for o in c)>3: return 0
  S=[x for w in range(1,wmax+1) for x in WS[w]]
  inp=f"{n}\n"+' '.join(f"{len(M[r][c])} "+' '.join(map(str,sorted(M[r][c]))) for r in range(n) for c in range(n))
  inp+=f"\n{N} {len(S)}\n"+'\n'.join(f"{len(v)} "+' '.join(str(b) for cell in v for b in cell) for *_,v in S)
  out=subprocess.run(['/tmp/cl/qcan'],input=inp,capture_output=True,text=True).stdout.split()
  bad=[w for (w,*_),f in zip(S,out) if f!='0']
  return min(bad) if bad else wmax+1
def certify(lay,wmax,t0,budget):
  C=Circuit(2,lay)
  for w in range(1,wmax+1):
    for _,s0,word,v in WS[w]:
      if time.time()-t0>budget: return w-1,'timeout'
      Lz=Lazy(C,v)
      if not (any_clique(Lz,cmax=32) or any_clique(Lz,cmax=160)): return w-1,f'no clique {word}@{s0}'
  return wmax,'all'
tag=sys.argv[1];depth=int(sys.argv[2]);T0=time.time();tries=0;best=0
while time.time()-T0<100:
  lay=[(stim.Tableau.random(2),i%2) for i in range(depth)];tries+=1
  ks=scan_window(lay,6)
  if ks<6: continue
  t1=time.time();rng,why=certify(lay,6,T0,108)
  print(f'[{time.time()-T0:.0f}s,{tries} tries] depth {depth}: scanner window>= {ks} -> certified window {rng} ({why}, {time.time()-t1:.0f}s)',flush=True)
  if rng>=5: pickle.dump([([str(t.x_output(k)) for k in range(2)],[str(t.z_output(k)) for k in range(2)],o) for t,o in lay],open(f'/tmp/cl/w_{tag}_{depth}_{rng}_{tries}.pkl','wb'))
print(tag,'tries',tries)
