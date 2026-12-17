import sys
exec(open('/tmp/hw2.py').read().split("def analyse")[0])
pts=allpts;idx={u:i for i,u in enumerate(pts)};n=len(pts)
rows=[]
for u in pts:
    r=0
    for v in pts:
        m=(2*v[0]-u[0],2*v[1]-u[1])
        if m in mono: r|=1<<idx[v]
    rows.append(r)
def rank(vs):
    basis={}
    for r in vs:
        while r:
            p=r.bit_length()-1
            if p in basis: r^=basis[p]
            else: basis[p]=r;break
    return len(basis)
def matmul(A,B):
    out=[]
    for r in A:
        acc=0;j=0;x=r
        while x:
            if x&1: acc^=B[j]
            x>>=1;j+=1
        out.append(acc)
    return out
Mx=rows[:]
for _ in range(9): Mx=matmul(Mx,Mx)
print(f"|Delta|={n} rankA={rank(rows)} stable={rank(Mx)} corank={n-rank(Mx)}")
