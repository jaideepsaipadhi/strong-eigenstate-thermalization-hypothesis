import numpy as np,itertools,sys
g={};exec(open('/tmp/g/grid.py').read().split('s0=')[0].replace('h=1.1','h=%s'%sys.argv[1]),g)
mul,op,add,tau1=g['mul'],g['op'],g['add'],g['tau1']
def tauA(A,inv=False):
    R={}
    for k,v in A.items():
        t={():v}
        for s,p in k:t=mul(t,tauinv1(s,p) if inv else tau1(s,p))
        R=add(R,t)
    return R
c,s=g['c'],g['s']
def tauinv1(j,p):
    if p=='Z':return op(j,'Y',-1)
    YY=mul(op(j-1,'Y'),op(j+1,'Y'))
    if p=='Y':return mul(add(op(j,'Z',-c),op(j,'X',s)),YY)
    return mul(add(op(j,'X',-c),op(j,'Z',-s)),YY)
def canon(k):
    if not k:return ()
    m=min(st for st,_ in k);return tuple((st-m,p) for st,p in k)
var={};rows=[]
def vid(k):
    k=canon(k)
    if k not in var:var[k]=len(var)
    return var[k]
def addrel(A,B):  # omega(A)=omega(B)
    r={}
    for k,v in A.items():
        if k:r[vid(k)]=r.get(vid(k),0)+v
    for k,v in B.items():
        if k:r[vid(k)]=r.get(vid(k),0)-v
    # constants: identity terms
    cst=A.get((),0)-B.get((),0)
    rows.append((r,cst))
W=int(sys.argv[2])
base=[]
for w in range(1,W+1):
    for mid in itertools.product('IXYZ',repeat=w-2) if w>=2 else [()]:
        for a in 'XYZ':
            for b in ('XYZ' if w>=2 else ['']):
                st=[a]+list(mid)+([b] if w>=2 else [])
                k=tuple((i,p) for i,p in enumerate(st) if p!='I');base.append(k)
for k in base:
    A={k:1};vid(k)
    addrel(A,tauA(A));addrel(A,tauA(A,True))
def killed(k):
    d=dict(k);xs=sorted(d);st=[d.get(i,'I') for i in range(xs[0],xs[-1]+1)]
    f,l=st[0],st[-1];w=len(st)
    f2=st[1] if w>1 else 'I';l2=st[-2] if w>1 else 'I'
    if w==1: return f in 'XY'   # X, Y single (Y via phi: Y0 then B=T^0? keep conservative)
    a= f in 'XY' and (l in 'XZ' or (l=='Y' and l2 in 'IY'))
    b= l in 'XY' and (f in 'XZ' or (f=='Y' and f2 in 'IY'))
    return a or b
for k in list(var.keys()):
    if killed(k):rows.append(({var[k]:1},0))
zeros=[((0,'Z'),(1,'Z'))]
for k in zeros:rows.append(({vid(k):1},0))
n=len(var);Mx=np.zeros((len(rows),n),complex);b=np.zeros(len(rows),complex)
for i,(r,cst) in enumerate(rows):
    for j,v in r.items():Mx[i,j]+=v
    b[i]=-cst
# nullspace: free directions; check which small-width vars are determined
u,sv,vh=np.linalg.svd(Mx,full_matrices=True);rk=(sv>1e-9).sum();N=vh[rk:].conj().T
print('vars',n,'rank',rk,'free',n-rk)
small=[k for k in var if (max(st for st,_ in k)+1)<=W]
det=[k for k in small if np.linalg.norm(N[var[k]])<1e-8]
und=[k for k in small if np.linalg.norm(N[var[k]])>=1e-8]
f=lambda k:''.join(dict(k).get(i,'I') for i in range(max(st for st,_ in k)+1))
print('width<=3 determined (=0):',len(det),' undetermined:',len(und))
# rank of undetermined projected
Nu=N[[var[k] for k in und]];print('dim of span of undetermined width<=3:',np.linalg.matrix_rank(Nu,1e-8))
print('undetermined:',sorted(f(k) for k in und))
