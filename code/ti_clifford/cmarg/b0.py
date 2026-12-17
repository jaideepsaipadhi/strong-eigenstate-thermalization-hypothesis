import sys
exec(open('charpoly.py').read().split("for f in sys.argv")[0])
def mm(A,B): return [[ (lambda i,j: __import__('functools').reduce(add,[mul(A[i][k],B[k][j]) for k in range(4)],Z))(i,j) for j in range(4)] for i in range(4)]
def rank2(R):
    R=[int("".join(map(str,r)),2) for r in R];rk=0
    for b in range(3,-1,-1):
        piv=[r for r in R if r>>b&1]
        if piv:
            p=piv[0];R=[r^p if (r>>b&1 and r!=p) else r for r in R if r!=p];rk+=1
    return rk
for f,e in [(a.split(':')[0],int(a.split(':')[1])) for a in sys.argv[1:]]:
    M=loadM(f);P=M
    for _ in range(e-1): P=mm(P,M)
    at1=[[ev1(P[i][j]) for j in range(4)] for i in range(4)]
    d1=[[dev1(P[i][j]) for j in range(4)] for i in range(4)]
    print(f,"M^%d(1)="%e,at1," B0=",d1," rank B0=",rank2(d1))
def hasse(p,k):
    from math import comb
    x,s=p;c=0;i=0
    while x:
        if x&1:
            e=i-s
            # binom(e,k) for negative e: (-1)^k binom(k-e-1,k)
            b=comb(e,k) if e>=0 else comb(k-e-1,k)
            c^=b&1
        x>>=1;i+=1
    return c
M=loadM('/tmp/lay_24_101.txt');P=M
for _ in range(4): P=mm(P,M)
C=[[hasse(P[i][j],2) for j in range(4)] for i in range(4)]
print("depth24 z^2 coeff C(1)=",C,"rank",rank2(C))
