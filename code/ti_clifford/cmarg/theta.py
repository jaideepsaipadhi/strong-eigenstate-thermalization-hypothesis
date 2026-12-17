import sys,numpy as np
exec(open('tableau.py').read().split("for code in codes:")[0])
for code in codes:
  for L in Ls:
    cv=int(code,16);cells=[0]*L;w=0
    while cv>>(4*w): cells[w]=(cv>>(4*w))&15;w+=1
    cur,sg=cells,1;vecs=[]
    while True:
        vecs.append(to_int(cur));cur,sg=apply(cur,sg,L)
        if to_int(cur)==to_int(cells): break
    T=len(vecs);x0,z0=vecs[0]
    a=np.array([ (bin(x0&z).count('1')+bin(z0&x).count('1'))&1 for x,z in vecs],float)
    lam=np.real(np.fft.fft(a))   # circulant eigenvalues (a symmetric)
    lmax,lmin=lam[0],lam.min()
    hoff=T*(-lmin)/(lmax-lmin)
    print(f"{code} L={L} T={T} anticomm frac={a.mean():.3f} lmin/T={lmin/T:.4f}  Hoffman theta<={hoff:.1f}  => ||Obar||<= {np.sqrt(hoff/T):.3f}")
