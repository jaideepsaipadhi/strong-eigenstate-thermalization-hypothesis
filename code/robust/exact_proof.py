# Exact (automaton-free) proof that c(n) := [y^n] p_{2n} = 1 for all n != 0 with balanced base-4 digits in {-1,0,1}.
# d(k,j) = [y^j] p_k over F2 obeys (from p_{2m} = t p_m(y^2), p_{2m+1} = p_{m+1}(y^2) + p_m(y^2)):
#   d(2M,2I)=d(M,I); d(2M,2I+1)=d(M,I)+d(M,I+1); d(2M+1,2I+1)=0; d(2M+1,2I)=d(M+1,I)+d(M,I).
# A state is an F2-combination of d(k+a, j+b); we read the low bits of (k,j) and recurse. Then run it on (k,j)=(2n,n).
import numpy as np
# --- sanity: verify the four recursions and c(n) on a table
K=300; off=K
p=[np.zeros(2*K+1,np.uint8) for _ in range(K+1)]; p[1][off]=1
for k in range(2,K+1): p[k]=(np.convolve(p[k-1],np.ones(3,np.uint8))[1:-1]+p[k-2])%2
d=lambda k,j: int(p[k][off+j]) if abs(j)<=k else 0
for M in range(0,K//2-1):
    for I in range(0,M+2):
        assert d(2*M,2*I)==d(M,I) and d(2*M,2*I+1)==(d(M,I)+d(M,I+1))%2
        assert d(2*M+1,2*I+1)==0 and d(2*M+1,2*I)==(d(M+1,I)+d(M,I))%2
print("recursions verified on table")
def step(state,k0,j0):
    new={}
    for (a,b) in state:
        Kk=k0+a; Jj=j0+b; M=Kk//2; I=Jj//2; kp=Kk%2; jp=Jj%2
        if kp==0 and jp==0: terms=[(M,I)]
        elif kp==0 and jp==1: terms=[(M,I),(M,I+1)]
        elif kp==1 and jp==1: terms=[]
        else: terms=[(M+1,I),(M,I)]
        for t in terms: new[t]=new.get(t,0)^1
    return frozenset(t for t,v in new.items() if v)
def value(state):  # remaining (k,j)=(0,0)
    return sum(d(a,b) for a,b in state)%2
# --- cross-check the machine against the table: c(n)=d(2n,n)
def c_machine(n):
    k,j=2*n,n; s=frozenset({(0,0)})
    while k or j:
        s=step(s,k&1,j&1); k>>=1; j>>=1
    return value(s)
assert all(c_machine(n)==d(2*n,n) for n in range(1,K//2)); print("machine == table for n <",K//2)
# --- product with the balanced base-4 digit generator. Bits of n come out 2 per digit; k=2n's bit t is n's bit t-1.
start=(0,0,frozenset({(0,0)}),False)   # carry, previous n-bit, d-state, nonzero
seen={start}; stack=[start]; bad=[]; maxoff=0
while stack:
    carry,prev,s,nz=stack.pop()
    maxoff=max([maxoff]+[max(a,b) for a,b in s])
    if carry==0 and nz:   # n finished (all higher digits 0): flush k's top bit, then (k,j)=(0,0)
        s2=step(s,prev,0) if prev else s
        if value(s2)!=1: bad.append((prev,s))
    for e in (-1,0,1):
        x=e+carry; dd=x%4; co=(x-dd)//4; s2=s; pv=prev
        for b in (dd&1,(dd>>1)&1):
            s2=step(s2,pv,b); pv=b
        st=(co,pv,s2,nz or e!=0)
        if st not in seen: seen.add(st); stack.append(st)
print("reachable product states:",len(seen),"max offset",maxoff,"violations:",len(bad))
for st in seen: print("state:",st)
