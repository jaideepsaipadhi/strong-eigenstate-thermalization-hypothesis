# For every Pauli string (range<=3) at the Clifford KIM: (A) Riesz family (base 4, depth J) in S_P? (B) commuting sub-lattice?
import numpy as np, itertools, sys
exec(open('riesz_search.py').read().split('for name in names:')[0].replace("J=int(sys.argv[1]); b=int(sys.argv[2]); names=sys.argv[3:]","J=4; b=4"))
K=700
out=[]
for L in (1,2,3):
  for s in itertools.product(range(4),repeat=L):
    if s[0]==0 or s[-1]==0: continue
    name="".join("IXYZ"[p] for p in s); TAB,OFF=S_table(s,K)
    def inS(k,a):
        if k<0: k,a=-k,-a
        if k==0 and a<0: a=-a
        return abs(a)<OFF-4 and TAB[k][OFF+a]==1
    rf=None
    for q in range(0,9):
        for r in range(-8,9):
            if (q,r)==(0,0) or (q==0 and r<0): continue
            if q*85>K: continue
            if all(inS(q*n,r*n) for eps in itertools.product((-1,0,1),repeat=J) for n in [sum(e*b**i for i,e in enumerate(eps))] if n!=0):
                rf=(q,r); break
        if rf: break
    sub=None
    for qq in range(1,9):
        for pp in range(1,9):
            if all(not inS(k,a) for k in range(0,81,qq) for a in range(-k-3,k+4) if a%pp==0 and (k,a)!=(0,0)):
                sub=(qq,pp); break
        if sub: break
    tag="OK" if (rf is None)!=(sub is None) else "??"
    print(f"{name:4s} Riesz:{str(rf):9s} commuting-sublattice:{str(sub):8s} {tag}",flush=True)
