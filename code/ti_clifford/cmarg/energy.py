import sys,numpy as np
exec(open('tableau.py').read().split("for code in codes:")[0])
def wht(a):
    h=1;n=len(a)
    while h<n:
        a=a.reshape(-1,2,h);x=a[:,0,:]+a[:,1,:];y=a[:,0,:]-a[:,1,:];a=np.stack([x,y],1).reshape(n);h*=2
    return a
for code in codes:
  for L in Ls:
    cv=int(code,16);cells=[0]*L;w=0
    while cv>>(4*w): cells[w]=(cv>>(4*w))&15;w+=1
    cur,sg=cells,1;vecs=[]
    while True:
        x,z=to_int(cur);vecs.append((z<<(2*L))|x);cur,sg=apply(cur,sg,L)
        if to_int(cur)==to_int(cells): break
    # coordinates in basis of span (reduced echelon)
    basis=[];
    for v in vecs:
        for b in basis:
            if v^b<v: v^=b
        if v: basis.append(v);basis.sort(reverse=True)
    piv=[b.bit_length()-1 for b in basis];d=len(basis)
    def coord(v):
        c=0
        for i,b in enumerate(basis):
            if v>>piv[i]&1: v^=b;c|=1<<i
        return c
    T=len(vecs)
    a=np.zeros(1<<d);
    for v in vecs: a[coord(v)]+=1
    S=wht(a)
    Sm=np.abs(S[1:]).max();print(f"L={L} T={T} d={d} max_chi!=0 |S|={Sm:.0f}  ratio={Sm/T:.3f}")
    for k in ():
        E=(S**(2*k)).sum()/(1<<d)
        print(f"L={L} T={T} d={d}  E_{k}={E:.4g}  E_k/T^k={E/T**k:.3f}  random part T^2k/2^d={T**(2*k)/2**d:.3g}  bound ||O||<=({4**L}*E/T^2k)^(1/2k)={(4**L*E/T**(2*k))**(1/(2*k)):.3f}")
