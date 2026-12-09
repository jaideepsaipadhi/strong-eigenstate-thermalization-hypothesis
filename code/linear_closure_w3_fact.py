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
zeros=[((0,'X'),),((0,'Z'),(1,'Z')),((0,'Y'),(1,'Y')),((0,'Y'),(2,'Z')),((0,'Z'),(2,'Y'))]
for k in zeros:rows.append(({vid(k):1},0))
Phi=g['Phi']
def Phip(A):
    R={}
    for k,v in A.items():
        t={():v}
        for st,p in k:t=mul(t,tau1(st,p))
        t={tuple((x+1,pp) for x,pp in kk):vv for kk,vv in t.items()};R=add(R,t)
    return R
if len(sys.argv)>3:
    for side in ['m','p']:
        C0=[mul(op(-1,'Z'),op(0,'X')),mul(op(-1,'Z'),op(0,'Y')),op(0,'Z')] if side=='m' else [mul(op(1,'Z'),op(0,'X')),mul(op(1,'Z'),op(0,'Y')),op(0,'Z')]
        F=Phi if side=='m' else Phip
        C1=[F(x) for x in C0]
        lab=['X','Y','Z']
        for i in range(4):
            for j in range(4):
                P0=C0[i-1] if i else {():1};P1=C1[j-1] if j else {():1}
                nxz=(i in(1,3))+(j in(1,3))
                if nxz%2==1:
                    A=mul(P0,P1);r={}
                    for k,v in A.items():
                        if k:r[vid(k)]=r.get(vid(k),0)+v
                    rows.append((r,0))
n=len(var);Mx=np.zeros((len(rows),n),complex);b=np.zeros(len(rows),complex)
for i,(r,cst) in enumerate(rows):
    for j,v in r.items():Mx[i,j]+=v
    b[i]=-cst
# nullspace: free directions; check which small-width vars are determined
u,sv,vh=np.linalg.svd(Mx,full_matrices=True);rk=(sv>1e-9).sum();N=vh[rk:].conj().T
print('vars',n,'rank',rk,'free',n-rk)
small=[k for k in var if (max(st for st,_ in k)+1)<=3]
det=[k for k in small if np.linalg.norm(N[var[k]])<1e-8]
und=[k for k in small if np.linalg.norm(N[var[k]])>=1e-8]
f=lambda k:''.join(dict(k).get(i,'I') for i in range(max(st for st,_ in k)+1))
print('width<=3 determined (=0):',len(det),' undetermined:',len(und))
# rank of undetermined projected
Nu=N[[var[k] for k in und]];print('dim of span of undetermined width<=3:',np.linalg.matrix_rank(Nu,1e-8))
print('undetermined:',sorted(f(k) for k in und))
