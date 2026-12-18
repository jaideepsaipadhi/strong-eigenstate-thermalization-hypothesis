import numpy as np, itertools
L=600
def gate(a,b,i,j):
    A=a[i]^a[j]; ai,aj,bi,bj=a[i],a[j],b[i],b[j]
    a[i]=bj^A; a[j]=bi^A; b[i]=aj; b[j]=ai
def step(a,b):
    for q in range(0,L,2): gate(a,b,q,q+1)
    for q in range(1,L,2): gate(a,b,q,(q+1)%L)
res=[]
for sep in range(1,7):
  for p,q in itertools.product(range(1,4),repeat=2):
    for off in (0,1):
      a=np.zeros(L,int); b=np.zeros(L,int); s=300+off
      a[s]=p&1;b[s]=p>>1;a[s+sep]=q&1;b[s+sep]=q>>1
      a0,b0=a.copy(),b.copy(); c=[]
      for t in range(1,121):
          step(a,b); c.append(int((a0@b+b0@a)%2))
      dens=sum(c)/len(c)
      res.append((dens,sep,p,q,off,''.join(map(str,c[:24]))))
res.sort()
for r in res[:6]: print(r)
