import sys
exec(open('/tmp/hw.py').read().split("# Cartier-Manin")[0])
def onboundary(q):
    n=len(H)
    for i in range(n):
        if cross(H[i],H[(i+1)%n],q)<0: return False
    return True
allpts=[(x,y) for x in range(min(xs),max(xs)+1) for y in range(min(ys),max(ys)+1) if onboundary((x,y))]
verts=set(H)
def analyse(I,label):
    idx={u:i for i,u in enumerate(I)};n=len(I)
    rows=[]
    for u in I:
        r=0
        for v in I:
            m=(2*v[0]-u[0],2*v[1]-u[1])
            if m in mono: r|=1<<idx[v]
        rows.append(r)
    def matmul(A,B):
        out=[]
        for r in A:
            acc=0;j=0;x=r
            while x:
                if x&1: acc^=B[j]
                x>>=1;j+=1
            out.append(acc)
        return out
    M=rows[:]
    for _ in range(8): M=matmul(M,M)
    def span(vs):
        basis={}
        for r in vs:
            while r:
                p=r.bit_length()-1
                if p in basis: r^=basis[p]
                else: basis[p]=r;break
        return list(basis.values())
    V=span(M)
    io={idx[u]:idx.get((4-u[0],-u[1]),-1) for u in I}
    if min(io.values())<0: print(label,"iota not a permutation");return
    def act(x):
        r=0;j=0
        while x:
            if x&1: r|=1<<io[j]
            x>>=1;j+=1
        return r
    img=span([act(v)^v for v in V])
    print(f"  {label}: points {n}, dim V {len(V)}, dim V^iota {len(V)-len(img)}")
print(lines[0].strip())
analyse(allpts,"all lattice points")
analyse([p for p in allpts if p not in verts],"all minus vertices")
