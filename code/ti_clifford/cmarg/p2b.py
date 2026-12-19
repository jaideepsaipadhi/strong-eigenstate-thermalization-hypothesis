exec(open('/tmp/p2.py').read().split("res={}")[0])
# find words whose readout column equals a trace functional Tr(k*Phi) (in script coordinates)
import collections
trcols={}
for kint in range(0,2**T.degree):
    k=Gf(kint);vals=[]
    for p in Phis:
        s=Gf(0);x=k*p
        for _ in range(T.degree): s+=x;x=x**2
        vals.append(int(s))
    trcols[tuple(vals)]=kint
words=[w for Lw in range(0,10) for w in itertools.product((0,1),repeat=Lw)]
hits=[]
for w,col in zip(words,cols):
    t=tuple(col)
    if t in trcols: hits.append((''.join(map(str,w)),trcols[t]))
print("words whose readout factors through Phi:",len(hits),"of",len(words))
print(hits[:20])
from collections import Counter
hs=set(h for h,_ in hits)
c=Counter()
for w in words:
    s=''.join(map(str,w));c[(s.count('1'), s in hs)]+=1
print(sorted(c.items()))
ks=[k for _,k in hits]
B=G2(np.array([[ (k>>i)&1 for i in range(T.degree)] for k in ks]))
print("span dim of kappa_w over factoring words:",np.linalg.matrix_rank(B))
