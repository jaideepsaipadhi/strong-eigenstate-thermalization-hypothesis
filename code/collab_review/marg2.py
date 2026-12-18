import numpy as np, itertools
L=80
corners=list(itertools.product([0,1],repeat=2))
def layer(a,b,off):
    for qx in range(0,L,2):
        for qy in range(0,L,2):
            idx=[((qx+off+s[0])%L,(qy+off+s[1])%L) for s in corners]
            A=0
            for p in idx: A^=a[p]
            na={};nb={}
            for s,p in zip(corners,idx):
                pb=((qx+off+1-s[0])%L,(qy+off+1-s[1])%L)
                na[p]=b[pb]^A; nb[p]=a[pb]
            for p in idx: a[p]=na[p]; b[p]=nb[p]
def om(a,b,a2,b2): return int(((a*b2).sum()+(b*a2).sum())%2)
for site in [(40,40),(41,40),(41,41)]:
  for P,(x,z) in {'X':(1,0),'Z':(0,1),'Y':(1,1)}.items():
    a=np.zeros((L,L),int); b=np.zeros((L,L),int); a[site]=x; b[site]=z
    a0,b0=a.copy(),b.copy(); ev=[]
    for t in range(1,31):
        layer(a,b,0); layer(a,b,1)
        if t%2==0: ev.append(om(a0,b0,a,b))
    print(site,P,''.join(map(str,ev)))
