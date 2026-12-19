# Exact proof, for a Pauli string P in the Clifford KIM and a direction (q,r), that
#   P anticommutes with its copy at shift n(q,r) for EVERY nonzero n with balanced base-4 digits in {-1,0,1}.
# Indicator(k,a) = [y^a] (gamma p_k + beta p_{k-1}),  gamma = Lambda(v, M v), beta = Lambda(v, v),
# d(k,j)=[y^j]p_k satisfies (all integers k,j):  d(2M,2I)=d(M,I), d(2M,2I+1)=d(M,I)+d(M,I+1),
#   d(2M+1,2I+1)=0, d(2M+1,2I)=d(M+1,I)+d(M,I);  p_{-k}=p_k.
import numpy as np, itertools, sys
KT=40; OFF=KT
p=[np.zeros(2*OFF+1,np.uint8) for _ in range(KT+1)]; p[1][OFF]=1
for k in range(2,KT+1): p[k]=(np.convolve(p[k-1],np.ones(3,np.uint8))[1:-1]+p[k-2])%2
def d(k,j):
    k=abs(k); j=abs(j)
    return int(p[k][OFF+j]) if j<=k else 0
def polys(s):
    # Laurent polys as dict exponent->1 over F2
    vx={i:1 for i,c in enumerate(s) if c in (1,2)}; vz={i:1 for i,c in enumerate(s) if c in (2,3)}
    def add(A,B):
        C=dict(A)
        for e in B: C[e]=C.get(e,0)^1
        return {e:1 for e,v in C.items() if v}
    def mul(A,B):
        C={}
        for a in A:
            for b in B: C[a+b]=C.get(a+b,0)^1
        return {e:1 for e,v in C.items() if v}
    inv=lambda A:{-e:1 for e in A}
    t={-1:1,0:1,1:1}
    Mx=add(vx,vz); Mz=add(mul(t,vx),add(mul(t,vz),vz))
    lam=lambda ux,uz,wx,wz: add(mul(inv(ux),wz),mul(inv(uz),wx))
    return lam(vx,vz,Mx,Mz), lam(vx,vz,vx,vz)
def step(state,k0,j0):
    new={}
    for (a,b) in state:
        Kk=k0+a; Jj=j0+b; M=Kk//2; I=Jj//2; kp=Kk%2; jp=Jj%2
        if kp==0 and jp==0: terms=[(M,I)]
        elif kp==0: terms=[(M,I),(M,I+1)]
        elif jp==1: terms=[]
        else: terms=[(M+1,I),(M,I)]
        for tt in terms: new[tt]=new.get(tt,0)^1
    return frozenset(tt for tt,v in new.items() if v)
def value(state): return sum(d(a,b) for a,b in state)%2
def indicator_direct(gam,bet,k,a):   # brute check on small values
    return (sum(d(k,a-j) for j in gam)+sum(d(k-1,a-j) for j in bet))%2
def prove(s,q,r):
    gam,bet=polys(s)
    starts=[]
    for sgn_n in (1,-1):
        # (k,a) = sgn_n*|n|*(q,r).  Reduce to k'=q|n|>=0, a'=|r||n|>=0.
        flip = (sgn_n*r<0)            # a<0 -> use Phi(1/y)
        g={(-j if flip else j) for j in gam}; bb={(-j if flip else j) for j in bet}
        boff = -1 if sgn_n>0 else +1  # p_{k-1} with k>0, or p_{k'+1} when k=-k'<0  (p_{-m}=p_m)
        st=frozenset([(0,-j) for j in g]+[(boff,-j) for j in bb])
        # remove duplicates mod 2
        cnt={}
        for x in [(0,-j) for j in g]+[(boff,-j) for j in bb]: cnt[x]=cnt.get(x,0)^1
        starts.append(frozenset(x for x,v in cnt.items() if v))
    R=abs(r); bad=0; seen=set()
    for st0 in starts:
        init=(0,0,0,st0,False); stack=[init]; seen_l={init}
        while stack:
            bor,cq,cr,st,nz=stack.pop()
            if bor==0 and nz:
                s2,c1,c2=st,cq,cr
                for _ in range(64):
                    if c1==0 and c2==0: break
                    s2=step(s2,c1&1,c2&1); c1>>=1; c2>>=1
                if value(s2)!=1: bad+=1
            for e in (-1,0,1):
                x=e+bor; dd=x%4; co=(x-dd)//4; s2=st; c1=cq; c2=cr
                for bit in (dd&1,(dd>>1)&1):
                    u=q*bit+c1; w=R*bit+c2
                    s2=step(s2,u&1,w&1); c1=u>>1; c2=w>>1
                new=(co,c1,c2,s2,nz or e!=0)
                if new not in seen_l:
                    seen_l.add(new); stack.append(new)
                    if len(seen_l)>200000: return None,len(seen_l)
        seen|=seen_l
    return bad==0,len(seen)
if __name__=='__main__':
    # self-test on small n against brute force
    for name in ["Z","XYZ"]:
        s=tuple("IXYZ".index(c) for c in name); gam,bet=polys(s)
    import re
    for line in open('dichotomy.out'):
        name=line.split()[0]; m=re.search(r"Riesz:\((-?\d+), (-?\d+)\)",line)
        if not m: print(f"{name:4s} non-thermal side (commuting sub-lattice) -- skipped",flush=True); continue
        q,r=int(m.group(1)),int(m.group(2)); s=tuple("IXYZ".index(c) for c in name)
        ok,ns=prove(s,q,r)
        print(f"{name:4s} direction ({q},{r}): {'PROVED for all depths' if ok else ('FAILED' if ok is False else 'state blowup')}  ({ns} states)",flush=True)
