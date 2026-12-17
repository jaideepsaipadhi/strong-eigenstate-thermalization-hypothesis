import sys,numpy as np,random
exec(open('tableau.py').read().split("for code in codes:")[0])
random.seed(0)
for code in codes:
  for L in Ls:
    cv=int(code,16);cells=[0]*L;w=0
    while cv>>(4*w): cells[w]=(cv>>(4*w))&15;w+=1
    cur,sg=cells,1;vecs=[]
    while True:
        vecs.append(to_int(cur));cur,sg=apply(cur,sg,L)
        if to_int(cur)==to_int(cells): break
    T=len(vecs);x0,z0=vecs[0]
    a=[(bin(x0&z).count('1')+bin(z0&x).count('1'))&1 for x,z in vecs]
    best=0
    for trial in range(300):
        C=[0];cand=[d for d in range(1,T) if a[d]]
        random.shuffle(cand)
        for d in cand:
            if all(a[(d-e)%T] for e in C): C.append(d)
        best=max(best,len(C))
    print(f"{code} L={L} T={T} greedy clique={best}  => ||Obar||<= {1/np.sqrt(best):.3f}")
