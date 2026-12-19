# Spectral-cycle search for factorized-form (class D) period-2 scars.
# Eigenvalues of r~=e^{2ih}u_R and l~=e^{2ih}u_L are (-1)^s e^{2ih n}, stored as (s,n).
# One step, per block type (Theorem A of the D4 note):
#   A : r-pair and l-pair conjugate, n!=0;        r: n->n+1, l: n->n+1
#   B1: r=(1,0), l free;                          r->(1,1),  l: n->n+1
#   B2: r=(0,0), l free;                          r->(0,1),  l: n->1-n
#   B3: l=(1,0), r free;                          r: n->n+1, l->(1,1)
#   B4: l=(0,0), r free;                          r: n->1-n, l->(0,1)
import itertools, sys
from collections import Counter
N=int(sys.argv[1]) if len(sys.argv)>1 else 4
Dmax=int(sys.argv[2]) if len(sys.argv)>2 else 6
vals=[(s,n) for s in (0,1) for n in range(-N,N+1)]
def blocks_options():
    opts=[]
    for v in vals:
        opts.append(('B1',(1,0),v)); opts.append(('B2',(0,0),v)); opts.append(('B3',v,(1,0))); opts.append(('B4',v,(0,0)))
    for s in (0,1):
        for a in range(1,N+1):
            for t in (0,1):
                for b in range(1,N+1):
                    opts.append(('A',((s,a),(s,-a)),((t,b),(t,-b))))
    return opts
OPTS=blocks_options()
def dim(o): return 2 if o[0]=='A' else 1
def spectra(blocks):
    R=Counter();L=Counter()
    for o in blocks:
        if o[0]=='A': R.update(o[1]); L.update(o[2])
        else: R[o[1]]+=1; L[o[2]]+=1
    return R,L
def step(blocks):
    R=Counter();L=Counter()
    for o in blocks:
        t=o[0]
        if t=='A':
            for (s,n) in o[1]: R[(s,n+1)]+=1
            for (s,n) in o[2]: L[(s,n+1)]+=1
        elif t=='B1': R[(1,1)]+=1; s,n=o[2]; L[(s,n+1)]+=1
        elif t=='B2': R[(0,1)]+=1; s,n=o[2]; L[(s,1-n)]+=1
        elif t=='B3': s,n=o[1]; R[(s,n+1)]+=1; L[(1,1)]+=1
        elif t=='B4': s,n=o[1]; R[(s,1-n)]+=1; L[(0,1)]+=1
    return R,L
def decompositions(R,L,D):
    """all block multisets with spectra exactly (R,L)"""
    out=[]
    def rec(R,L,start,cur):
        if sum(R.values())==0: out.append(tuple(cur)); return
        for i in range(start,len(OPTS)):
            o=OPTS[i]
            need_r=[o[1][0],o[1][1]] if o[0]=='A' else [o[1]]
            need_l=[o[2][0],o[2][1]] if o[0]=='A' else [o[2]]
            cr=Counter(need_r);cl=Counter(need_l)
            if all(R[k]>=v for k,v in cr.items()) and all(L[k]>=v for k,v in cl.items()):
                rec(R-cr,L-cl,i,cur+[o])
    rec(Counter(R),Counter(L),0,[])
    return out
def closes(b0):
    R0,L0=spectra(b0); R1,L1=step(b0); res=[]
    D=sum(dim(o) for o in b0)
    for b1 in decompositions(R1,L1,D):
        R2,L2=step(b1)
        if R2==R0 and L2==L0: res.append(b1)
    return res
if __name__=='__main__':
    # sanity: the known D0=4 cycle (A,B2,B2) <-> (A,B4,B4)
    b0=(('A',((0,2),(0,-2)),((0,1),(0,-1))),('B2',(0,0),(0,1)),('B2',(0,0),(0,3)))
    print("known D4 cycle closes:",len(closes(b0))>0)
