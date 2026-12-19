exec(open('pdepth.py').read().split("def rf(")[0])
import sys
def nu_p(T):
    P=[GF(np.eye(T.shape[0],dtype=int))]
    for _ in range(400): P.append(P[-1]@T)
    for a in range(200):
        for p in range(1,200):
            if np.array_equal(P[a+p],P[a]): return a,p
Aexp=eval(sys.argv[1])
T0,T1,lam,n=build(Aexp)
(n0,p0),(n1,p1)=nu_p(T0),nu_p(T1)
import math
p=math.lcm(p0,p1); mod=2**p-1
print(Aexp,"nu,p T0",(n0,p0),"T1",(n1,p1),"p",p,"mod",mod,flush=True)
N2=2*n
def tomask(v): return sum(int(b)<<i for i,b in enumerate(v))
def matcols(T):  # f@T : new bit j = parity(f & col_j)
    A=np.array(T,dtype=int); return [tomask(A[:,j]) for j in range(N2)]
C0,C1=matcols(T0),matcols(T1)
def app(f,C): return sum(((bin(f&c).count('1'))&1)<<j for j,c in enumerate(C))
def ins(basis,v):
    for b in basis:
        v=min(v,v^b)
    if v: basis.append(v); return True
    return False
# state (r, l mod p)
S={}; from collections import deque
q=deque([(tomask(np.array(lam,dtype=int)),0,0)])
S[(0,0)]=[q[0][0]]
while q:
    f,r,l=q.popleft()
    for x,C in ((0,C0),(1,C1)):
        g=app(f,C); r2=(r+x*pow(2,l,mod))%mod; l2=(l+1)%p
        key=(r2,l2); B=S.setdefault(key,[])
        if ins(B,g): q.append((g,r2,l2))
tot=[]
for l in range(p):
    for v in S.get((0,l),[]): ins(tot,v)
B0=list(S.get((0,0),[]))
print("span over residue 0 (any length):",len(tot),"| residue 0, length≡0 mod p:",len(B0),"target",N2-2)
