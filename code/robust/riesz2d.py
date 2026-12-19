# Search 2D Riesz families: generators B^i u (i<J) and B^i v (i<J), all signed sums in S (numerical, depth J).
import numpy as np, itertools, sys
exec(open('probe_t.py').read().split('def run')[0])
t=set(eval(sys.argv[1])); g=eval(sys.argv[2]); B=int(sys.argv[3]); J=int(sys.argv[4]); D=max(t)
U=int(sys.argv[5]) if len(sys.argv)>5 else 4
Kmax=2*U*(B**J)//(B-1)+2
tab,off=Stab(g,[],t,Kmax)
def inS(k,a):
    if k<0: k,a=-k,-a
    if k==0: return False
    i=off+a
    return 0<=i<len(tab[k]) and tab[k][i]==1
gens=lambda u: [(B**i*u[0],B**i*u[1]) for i in range(J)]
cands=[(k,a) for k in range(0,U+1) for a in range(-D*k-U,D*k+U+1) if (k,a)>(0,0)]
best=None
for u in cands:
    if not all(inS(*x) for x in gens(u)): continue
    for v in cands:
        if v<=u: continue
        G=gens(u)+gens(v); ok=True
        for eps in itertools.product((-1,0,1),repeat=len(G)):
            if not any(eps): continue
            k=sum(e*x[0] for e,x in zip(eps,G)); a=sum(e*x[1] for e,x in zip(eps,G))
            if (k,a)==(0,0): ok=False; break
            if not inS(k,a): ok=False; break
        if ok: print("2D family:",u,v,"base",B,"depth",J,flush=True); best=(u,v); break
    if best: break
print("done",best)
