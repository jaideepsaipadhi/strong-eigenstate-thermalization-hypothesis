import stim,numpy as np,subprocess,itertools,sys,collections,time
H=np.array([[1,1],[1,-1]])/np.sqrt(2);S=np.diag([1,1j]);SW=np.eye(4)[[0,2,1,3]];I2=np.eye(2)
iSW=SW@np.diag([1,1j,1j,1])
def Mmat(tA,tB,L=24):
  T=stim.Tableau(L)
  for j in range(0,L,2): T.append(tA,[j,j+1])
  for j in range(1,L,2): T.append(tB,[j,(j+1)%L])
  Ui=T.inverse();c0=L//4;M=[[[] for _ in range(4)] for _ in range(4)]
  for c,(sub,kind) in enumerate([(0,'X'),(0,'Z'),(1,'X'),(1,'Z')]):
    p=stim.PauliString(L);p[2*c0+sub]=kind;q=Ui(p);xs,zs=q.to_numpy()
    for site in range(L):
      cell,s=divmod(site,2);off=cell-c0
      if xs[site]: M[2*s][c].append(off)
      if zs[site]: M[2*s+1][c].append(off)
  return M
def strings(kmax):
  P={'X':(1,0),'Y':(1,1),'Z':(0,1)};out=[]
  for k in range(1,kmax+1):
    for s0 in (0,1):
      for ps in itertools.product('XYZ',repeat=k):
        nc=(s0+k-1)//2+1;v=[[0]*4 for _ in range(nc)]
        for i,p in enumerate(ps):
          cell,sub=divmod(s0+i,2);x,z=P[p];v[cell][2*sub]=x;v[cell][2*sub+1]=z
        out.append((k,s0,''.join(ps),v))
  return out
STR=strings(5)
def threshold(M,N=1024):
  inp=' '.join(f"{len(M[r][c])} "+' '.join(map(str,M[r][c])) for r in range(4) for c in range(4))
  inp+=f"\n{N} {len(STR)}\n"+'\n'.join(f"{len(v)} "+' '.join(str(b) for cell in v for b in cell) for _,_,_,v in STR)
  res=subprocess.run(['/tmp/cl/qca'],input=inp,capture_output=True,text=True).stdout.split()
  flags=[int(x) for x in res]
  bad=[(k,s0,n,f) for (k,s0,n,_),f in zip(STR,flags) if f]
  return (min(b[0] for b in bad) if bad else None),bad
if __name__=='__main__':
  Va=np.kron(I2,S@H)@iSW;Vb=np.kron(S@H,S@H)@iSW
  tA=stim.Tableau.from_unitary_matrix(Va,endian='big');tB=stim.Tableau.from_unitary_matrix(Vb,endian='big')
  M=Mmat(tA,tB);print('VaVb M:',M)
  t0=time.time();k,bad=threshold(M);print('VaVb threshold k*=',k,'#flagged',len(bad),'examples',bad[:5],f'[{time.time()-t0:.1f}s]')
