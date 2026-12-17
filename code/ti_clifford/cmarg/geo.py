import sys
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
    a=[(bin(x0&z).count('1')+bin(z0&x).count('1'))&1 for x,z in vecs]
    for r in [2,4,-1,3]:
      best=(0,0)
      for s in range(1,T):
        C=[0];cur=s;m=1
        # geometric: times s*(r^j -1)/(r-1)? use set {s*r^j}
        S=[]
        x=s
        for j in range(60):
            if x in S: break
            if all(a[(x-e)%T] for e in S): S.append(x)
            else: break
            x=(x*r)%T
        if len(S)>best[0]: best=(len(S),s)
      print(f"L={L} T={T} r={r}: longest prefix {{s r^j}} pairwise anticommuting = {best[0]} (s={best[1]})")
