import sys
exec(open('tableau.py').read().split("for code in codes:")[0])
def rank_and_symrank(vecs,L):
    n=2*L
    basis=[]
    for x,z in vecs:
        v=(z<<n)|x
        for b in basis:
            if v^b<v: v^=b
        if v: basis.append(v); basis.sort(reverse=True)
    d=len(basis)
    # gram matrix of symplectic form
    def om(a,b):
        ax,az=a&((1<<n)-1),a>>n;bx,bz=b&((1<<n)-1),b>>n
        return (bin(ax&bz).count('1')+bin(az&bx).count('1'))&1
    G=[sum(om(a,b)<<j for j,b in enumerate(basis)) for a in basis]
    r=0;rows=G[:]
    for col in range(d):
        piv=next((i for i in range(r,d) if rows[i]>>col&1),None)
        if piv is None: continue
        rows[r],rows[piv]=rows[piv],rows[r]
        for i in range(d):
            if i!=r and rows[i]>>col&1: rows[i]^=rows[r]
        r+=1
    return d,r
for code in codes:
  for L in Ls:
    cv=int(code,16);cells=[0]*L;w=0
    while cv>>(4*w): cells[w]=(cv>>(4*w))&15;w+=1
    cur,sg=cells,1;vecs=[]
    while True:
        vecs.append(to_int(cur));cur,sg=apply(cur,sg,L)
        if to_int(cur)==to_int(cells): break
    d,r=rank_and_symrank(vecs,L)
    print(code,"L",L,"T",len(vecs),"dim W",d,"/",4*L,"rank omega",r,"g",r//2,"rad",d-r)
