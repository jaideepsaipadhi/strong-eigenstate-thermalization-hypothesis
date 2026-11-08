# Lie closure of translation-invariant Pauli sums on the infinite chain:
# generators sum X, sum Y, sum Z, sum Z X Z (= -Q (sum X) Q^dag). Is sum ZZ (or sum Heisenberg) in the Lie algebra?
import numpy as np, itertools
mul={('I','I'):(1,'I')}
P='IXYZ'; tab={}
for a in P:
    for b in P:
        if a=='I': tab[a,b]=(1,b)
        elif b=='I': tab[a,b]=(1,a)
        elif a==b: tab[a,b]=(1,'I')
        else:
            c=({'X','Y','Z'}-{a,b}).pop(); s=1j if (a,b) in [('X','Y'),('Y','Z'),('Z','X')] else -1j; tab[a,b]=(s,c)
def canon(s):  # s: dict site->pauli ; return tuple string starting at min site
    s={k:v for k,v in s.items() if v!='I'}
    if not s: return ''
    m=min(s); M=max(s); return ''.join(s.get(i,'I') for i in range(m,M+1))
def comm(A,B,maxw):
    out={}
    for a,ca in A.items():
        for b,cb in B.items():
            for sh in range(-len(b)+1,len(a)):
                sa={i:a[i] for i in range(len(a))}; sb={i+sh:b[i] for i in range(len(b))}
                ph=1; res={}; anti=0
                for i in set(sa)|set(sb):
                    x,y=sa.get(i,'I'),sb.get(i,'I'); f,z=tab[x,y]; ph*=f; res[i]=z
                    if x!='I' and y!='I' and x!=y: anti+=1
                if anti%2==0: continue
                c=canon(res)
                if c and len(c)<=maxw: out[c]=out.get(c,0)+2*ph*ca*cb
    return {k:v for k,v in out.items() if abs(v)>1e-12}
gens=[{'X':1},{'Y':1},{'Z':1},{'ZXZ':1}]
maxw=99
basis=[]; keys={}
def vec(A):
    for k in A:
        if k not in keys: keys[k]=len(keys)
    v=np.zeros(len(keys),complex)
    for k,c in A.items(): v[keys[k]]=c
    return v
def add(A,M):
    v=vec(A)[:len(keys)]
    if M is None: return np.array([v]),True
    Mp=np.zeros((M.shape[0],len(keys)),complex); Mp[:,:M.shape[1]]=M
    N=np.vstack([Mp,v])
    if np.linalg.matrix_rank(N,1e-8)>np.linalg.matrix_rank(Mp,1e-8): return N,True
    return Mp,False
M=None; elems=[]
for g in gens:
    M,new=add(g,M); elems.append(g)
for it in range(3):
    cur=list(elems)
    for A in cur:
        for B in cur:
            C=comm(A,B,maxw)
            if C:
                M,new=add(C,M)
                if new: elems.append(C)
    print("round",it,"dim",len(elems),flush=True)
def inspan(A):
    v=vec(A); Mp=np.zeros((M.shape[0],len(keys)),complex); Mp[:,:M.shape[1]]=M
    return np.linalg.matrix_rank(np.vstack([Mp,v]),1e-8)==np.linalg.matrix_rank(Mp,1e-8)
print("sum ZZ in Lie alg:",inspan({'ZZ':1}))
print("sum (XX+YY+ZZ):",inspan({'XX':1,'YY':1,'ZZ':1}))
print("sum ZIZ:",inspan({'ZIZ':1}))
