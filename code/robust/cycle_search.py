import itertools, sys, time
import spectral_cycles as sc
from collections import Counter
N=int(sys.argv[1]); Dmax=int(sys.argv[2])
sc.N=N; sc.vals=[(0,n) for n in range(-N,N+1)]
sc.OPTS=[o for o in sc.blocks_options() if all(v[0]==0 for v in (o[1] if o[0]=='A' else (o[1],)) ) and all(v[0]==0 for v in (o[2] if o[0]=='A' else (o[2],)))]
A=[o for o in sc.OPTS if o[0]=='A']; B=[o for o in sc.OPTS if o[0]!='A']
def closes_any(b): return len(sc.closes(b))>0
def decomposable(b0):
    idx=list(range(len(b0)))
    for k in range(1,len(b0)):
        for sub in itertools.combinations(idx,k):
            s=tuple(b0[i] for i in sub); c=tuple(b0[i] for i in idx if i not in sub)
            if closes_any(s) and closes_any(c): return True
    return False
t=time.time(); found={}
for D in range(1,Dmax+1):
    cnt=0
    for a in range(0,D//2+1):
        for As in itertools.combinations_with_replacement(A,a):
            for Bs in itertools.combinations_with_replacement(B,D-2*a):
                b0=As+Bs
                if closes_any(b0) and not decomposable(b0):
                    cnt+=1; found.setdefault(D,[]).append(b0)
    print(f"D={D}: indecomposable closing step-0 configurations: {cnt}  ({time.time()-t:.0f}s)",flush=True)
    for b0 in found.get(D,[])[:6]:
        print("   ",[(o[0],o[1],o[2]) for o in b0])
