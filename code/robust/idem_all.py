# 2D idempotent-clique criterion for every base cycle of every primitive non-glider trace up to degree Dmax.
import gen_t as G, itertools, numpy as np, sys
def graph(C,gam):
    start=frozenset((0,-j) for j in gam); idx={start:0}; order=[start]; i=0; tr=[]
    while i<len(order):
        s=order[i]; i+=1; row=[]
        for l in ((0,0),(0,1),(1,0),(1,1)):
            s2=C.step(s,*l)
            if s2 not in idx: idx[s2]=len(order); order.append(s2)
            row.append(idx[s2])
        tr.append(row)
        if len(order)>60000: return None
    val=np.array([C.value(s) for s in order]); tr=np.array(tr)
    return tr,val
def clique(tr,val,L):
    N=len(val); Z=tr[:,0]
    for n in range(1,L+1):
        for w in itertools.product(range(4),repeat=n):
            if all(l==0 for l in w): continue
            f=np.arange(N)
            for l in w: f=tr[f,l]
            e=f.copy(); m=1
            while not np.array_equal(e[e],e) and m<200: e=f[e]; m+=1
            zf=np.arange(N)
            for _ in range(m*n): zf=Z[zf]
            z=0; orb=[]
            while z not in orb: orb.append(z); z=zf[z]
            if all(val[e[q]]==1 for q in orb): return (w,m)
    return None
def prim(t):
    D=max(t); return not any(all(e%m==0 for e in t) for m in range(2,D+1))
if __name__=="__main__":
    if len(sys.argv)<3: sys.exit("Usage: python3 idem_all.py DMAX LMAX [DMIN]   (Paper C, Thm 4.1: python3 idem_all.py 5 5; output in idem_all.out and idem_D5.out)")
    Dmax=int(sys.argv[1]); L=int(sys.argv[2])
    for D in range(int(sys.argv[3]) if len(sys.argv)>3 else 1,Dmax+1):
        for bits in itertools.product((0,1),repeat=D):
            if not bits[-1]: continue
            for c0 in (0,1):
                t=frozenset(([0] if c0 else [])+[e for i,b in enumerate(bits,1) if b for e in (i,-i)])
                if not prim(t) or t==frozenset({D,-D}): continue
                C=G.Circuit(t); out=[]
                for cyc in G.base_cycles(t):
                    res=None
                    for g in cyc:
                        gr=graph(C,sorted(g))
                        if gr is None: continue
                        r=clique(*gr,L)
                        if r: res=(sorted(g),r); break
                    out.append(res if res else ('NONE',[sorted(x) for x in cyc]))
                print(sorted(t),'ALL' if all(o[0]!='NONE' for o in out) else 'OPEN',[o if o[0]=='NONE' else (o[0],o[1]) for o in out],flush=True)
