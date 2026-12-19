import numpy as np
L=1000
def gate(a,b,i,j):
    A=a[i]^a[j]; ai,aj,bi,bj=a[i],a[j],b[i],b[j]
    a[i]=bj^A; a[j]=bi^A; b[i]=aj; b[j]=ai
def step(a,b):
    for q in range(0,L,2): gate(a,b,q,q+1)
    for q in range(1,L,2): gate(a,b,q,(q+1)%L)
def omega(a,b,a2,b2): return int((np.dot(a,b2)+np.dot(b,a2))%2)
for site in [L//2, L//2+1]:
  for P,(x,z) in {'X':(1,0),'Z':(0,1),'Y':(1,1)}.items():
    a=np.zeros(L,int); b=np.zeros(L,int); a[site]=x; b[site]=z
    a0,b0=a.copy(),b.copy(); c=[]
    for t in range(1,121):
        step(a,b); c.append(omega(a0,b0,a,b))
    ev=[c[t-1] for t in range(2,121,2)]
    print("site parity",site%2,P,"c at even t:",''.join(map(str,ev[:40])),"all1:",all(ev))
