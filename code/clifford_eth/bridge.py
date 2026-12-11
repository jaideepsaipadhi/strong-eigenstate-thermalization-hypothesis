import sys;sys.path.insert(0,'/tmp/cl')
exec(open('/tmp/cl/certr.py').read())
import subprocess
def components(C,v):
  n=C.n;vpoly=[{} for _ in range(n)]
  for e,cellv in enumerate(v):
    for j in range(n):
      if cellv[j]: vpoly[j]=padd(vpoly[j],{0:1<<e})
  sw=lambda u:[u[i^1] for i in range(n)];comps=[]
  for e,cellv in enumerate(v):
    if not any(cellv): continue
    w=sw(cellv);P={}
    for i in range(n):
      if not w[i]: continue
      for j in range(n):
        if vpoly[j]: P=padd(P,pmul(C.adj[i][j],vpoly[j]))
    comps.append((e,P))
  return comps
def c_automaton(C,v,nz=6):
  comps=components(C,v)
  assert max(C.Q)<nz and all(max(P) < nz for e,P in comps if P)
  assert max(C.Q.values()).bit_length()<=40
  inp=f"{C.r} {nz} "+' '.join(f"{C.Q.get(i,0):x}" for i in range(nz))+f" {len(comps)} "
  for e,P in comps: inp+=f"{e} "+' '.join(f"{P.get(i,0):x}" for i in range(nz))+' '
  res=subprocess.run(['/tmp/cc/cart'],input=inp,capture_output=True,text=True)
  if res.returncode: raise RuntimeError(res.stderr)
  lines=res.stdout.split('\n');ns=int(lines[0]);T=np.zeros((ns,2),int);O=np.zeros(ns,int)
  for i in range(ns):
    a,b,o=map(int,lines[1+i].split());T[i]=[a,b];O[i]=o
  return T,O,res.stderr.strip().replace('\n','; ')
