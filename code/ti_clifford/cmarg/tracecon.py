import galois,numpy as np
for k in range(3,10):
    F=galois.GF(2**k); els=[F(i) for i in range(1,2**k)]
    hits=[]
    for j in range(1,2**k-1):
        for beta in [F(1)]+[F(2)]:
            for c in (0,1):
                C=[r for r in els if int(np.trace(beta*r**j) if False else ( (beta*r**j) + sum([(beta*r**j)**(2**i) for i in range(1,k)],F(0)) ))==c]
                T=[r for r in els if r not in C]
                if len(T)<3 or len(C)==0: continue
                ok=True
                for r in T:
                    q=F(1)
                    for s in C: q*=r+s
                    if q*r**3!=1: ok=False;break
                if ok: hits.append((j,int(beta),c,len(T)))
    print("k",k,"trace-set constructions (j,beta,c,degP):",hits[:8],flush=True)
