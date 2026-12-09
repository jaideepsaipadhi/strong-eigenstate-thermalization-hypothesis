import math,itertools
h=1.1;c=math.cos(2*h);s=math.sin(2*h)
# pauli product table: (a,b)->(phase,c)
M={('I','I'):(1,'I')}
P='IXYZ'
def mul1(a,b):
    if a=='I':return 1,b
    if b=='I':return 1,a
    if a==b:return 1,'I'
    cyc={'XY':(1j,'Z'),'YZ':(1j,'X'),'ZX':(1j,'Y'),'YX':(-1j,'Z'),'ZY':(-1j,'X'),'XZ':(-1j,'Y')}
    return cyc[a+b]
def mul(A,B):
    R={}
    for ka,va in A.items():
        for kb,vb in B.items():
            d=dict(ka);ph=va*vb
            for site,p in kb:
                q=d.get(site,'I');f,r=mul1(q,p);ph*=f
                if r=='I':d.pop(site,None)
                else:d[site]=r
            k=tuple(sorted(d.items()));R[k]=R.get(k,0)+ph
    return {k:v for k,v in R.items() if abs(v)>1e-12}
def add(A,B,sg=1):
    R=dict(A)
    for k,v in B.items():R[k]=R.get(k,0)+sg*v
    return {k:v for k,v in R.items() if abs(v)>1e-12}
def op(site,p,coef=1):return {((site,p),):coef}
def tau1(site,p):
    if p=='Y':return op(site,'Z',-1)
    ZZ=mul(op(site-1,'Z'),op(site+1,'Z'))
    if p=='Z':return mul(add(op(site,'Y',-c),op(site,'X',-s)),ZZ)
    return mul(add(op(site,'X',-c),op(site,'Y',s)),ZZ)
def Phi(A):
    R={}
    for k,v in A.items():
        t={():v}
        for site,p in k:t=mul(t,tau1(site,p))
        t={tuple((st-1,pp) for st,pp in kk):vv for kk,vv in t.items()}
        R=add(R,t)
    return R
def T(A,n):return {tuple((st+n,pp) for st,pp in k):v for k,v in A.items()}
s0=mul(op(-1,'Z'),add(op(0,'X',c),op(0,'Y',-s)))
def sign(A,B):
    ac=add(mul(A,B),mul(B,A));cm=add(mul(A,B),mul(B,A),-1)
    na=sum(abs(v)**2 for v in ac.values());nc=sum(abs(v)**2 for v in cm.values())
    return '+' if na<1e-9 else ('-' if nc<1e-9 else '?')
Pk=[s0]
for j in range(3):Pk.append(Phi(Pk[-1]))
for j in range(4):
    print(j,len(Pk[j]),''.join(sign(s0,T(Pk[j],n)) for n in range(-8,9)))
