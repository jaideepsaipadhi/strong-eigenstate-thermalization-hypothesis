exec(open('/tmp/cl/genC.py').read().split("random.seed(4);T0")[0])
import subprocess
def strings_m(m,kmax):
  P={'X':(1,0),'Y':(1,1),'Z':(0,1)};out=[]
  for k in range(1,kmax+1):
    for s0 in range(m):
      for ps in itertools.product('XYZ',repeat=k):
        nc=(s0+k-1)//m+1;v=[[0]*(2*m) for _ in range(nc)]
        for i,p in enumerate(ps):
          cell,sub=divmod(s0+i,m);x,z=P[p];v[cell][2*sub]=x;v[cell][2*sub+1]=z
        out.append((k,v))
  return out
STRC={}
def kstar(m,layers,kmax,N=400):
  M=Mmat_gen(m,layers);n=2*m
  if max(abs(o) for r in M for c in r for o in c)>10: return 0
  key=(m,kmax)
  if key not in STRC: STRC[key]=strings_m(m,kmax)
  S=STRC[key]
  inp=f"{n}\n"+' '.join(f"{len(M[r][c])} "+' '.join(map(str,sorted(M[r][c]))) for r in range(n) for c in range(n))
  inp+=f"\n{N} {len(S)}\n"+'\n'.join(f"{len(v)} "+' '.join(str(b) for cell in v for b in cell) for _,v in S)
  out=subprocess.run(['/tmp/cl/qcan'],input=inp,capture_output=True,text=True).stdout.split()
  ks=[k for (k,_),f in zip(S,out) if f!='0']
  return min(ks) if ks else kmax+1
import sys
m=int(sys.argv[1]);depth=int(sys.argv[2]);kmax=int(sys.argv[3]);budget=float(sys.argv[4])
random.seed(depth*10+m)
best=0;bestlay=None;T0=time.time();hist=[]
lay=[(stim.Tableau.random(2),i%m) for i in range(depth)];cur=kstar(m,lay,kmax)
while time.time()-T0<budget:
  i=random.randrange(depth);new=list(lay);new[i]=(stim.Tableau.random(2),new[i][1])
  k=kstar(m,new,kmax)
  if k>=cur: lay,cur=new,k
  if cur>best: best=cur;bestlay=lay;hist.append((round(time.time()-T0),best))
  if best>kmax: break
import pickle;pickle.dump([([str(t.x_output(k)) for k in range(2)],[str(t.z_output(k)) for k in range(2)],o) for t,o in bestlay],open(f"/tmp/cl/best_{m}_{depth}.pkl","wb"))
print(f'm={m} depth={depth}: best k* found = {best}  (kmax={kmax}) progress {hist}')
