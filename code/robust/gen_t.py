# General single-qubit TI Clifford circuit with trace t(y) (symmetric Laurent poly over F2, det M = 1).
# Anticommutation of P with its copy at (k,a): [y^a](gamma p_k + beta p_{k-1}), p_k Chebyshev in t.
import numpy as np, itertools, sys
class Circuit:
    def __init__(self,t):
        self.t=frozenset(t); self.D=max(abs(e) for e in t) if t else 0
        KT=60; self.OFF=KT*max(self.D,1)+5
        W=2*self.OFF+1; p=[np.zeros(W,np.uint8) for _ in range(KT+1)]; p[1][self.OFF]=1
        tv=np.zeros(2*self.D+1,np.uint8)
        for e in t: tv[e+self.D]=1
        for k in range(2,KT+1): p[k]=(np.convolve(p[k-1],tv)[self.D:self.D+W]+p[k-2])%2
        self.p=p; self.KT=KT
    def d(self,k,j):
        k=abs(k)
        if k>self.KT: raise ValueError
        j2=j+self.OFF
        return int(self.p[k][j2]) if 0<=j2<len(self.p[k]) else 0
    def step(self,state,k0,j0):
        new={}
        for (a,b) in state:
            Kk=k0+a; Jj=j0+b; M=Kk//2; kp=Kk%2
            if kp==0:   # d(2M,J) = sum_{i in t, i = J mod 2} d(M,(J-i)/2)
                terms=[(M,(Jj-i)//2) for i in self.t if (Jj-i)%2==0]
            else:       # d(2M+1,J) = [J even](d(M+1,J/2)+d(M,J/2))
                terms=[(M+1,Jj//2),(M,Jj//2)] if Jj%2==0 else []
            for tt in terms: new[tt]=new.get(tt,0)^1
        return frozenset(tt for tt,v in new.items() if v)
    def value(self,state): return sum(self.d(a,b) for a,b in state)%2
    def prove(self,gam,bet,q,r,base_exp=2,cap=300000):
        # Riesz family {sum eps_i (2^base_exp)^i (q,r)}: borrow machine in base B=2^base_exp
        B=2**base_exp; R=abs(r); starts=[]
        for sgn in (1,-1):
            flip=(sgn*r<0); g=[(-j if flip else j) for j in gam]; bb=[(-j if flip else j) for j in bet]
            boff=-1 if sgn>0 else 1; cnt={}
            for x in [(0,-j) for j in g]+[(boff,-j) for j in bb]: cnt[x]=cnt.get(x,0)^1
            starts.append(frozenset(x for x,v in cnt.items() if v))
        tot=0
        for st0 in starts:
            init=(0,0,0,st0,False); stack=[init]; seen={init}
            while stack:
                bor,cq,cr,st,nz=stack.pop()
                if bor==0 and nz:
                    s2,c1,c2=st,cq,cr
                    while c1 or c2:
                        s2=self.step(s2,c1&1,c2&1); c1>>=1; c2>>=1
                    try:
                        if self.value(s2)!=1: return False,tot+len(seen)
                    except ValueError: return None,0
                for e in (-1,0,1):
                    x=e+bor; dd=x%B; co=(x-dd)//B; s2=st; c1=cq; c2=cr
                    for i in range(base_exp):
                        bit=(dd>>i)&1; u=q*bit+c1; w=R*bit+c2
                        s2=self.step(s2,u&1,w&1); c1=u>>1; c2=w>>1
                    new=(co,c1,c2,s2,nz or e!=0)
                    if new not in seen:
                        seen.add(new); stack.append(new)
                        if len(seen)>cap: return None,len(seen)
            tot+=len(seen)
        return True,tot
def mul(A,B):
    C={}
    for a in A:
        for b in B: C[a+b]=C.get(a+b,0)^1
    return frozenset(e for e,v in C.items() if v)
def ev(A): return frozenset(e//2 for e in A if e%2==0)
def R(g,b,t): return ev(mul(g,t)^b), ev(b)
def base_cycles(t):
    # beta=0, gamma symmetric with support in [-D,D]; map gamma -> (gamma t)_even. Return the cycles (nonzero).
    D=max(abs(e) for e in t); res=set()
    for bits in itertools.product((0,1),repeat=D+1):
        g=frozenset([e for i,e in enumerate(range(0,D+1)) if bits[i] for e in ({e,-e})])
        if not g: continue
        seen=[]; x=g
        while x not in seen: seen.append(x); x=R(x,frozenset(),frozenset(t))[0]
        cyc=seen[seen.index(x):]
        if x: res.add(min(cyc,key=lambda s:(len(s),sorted(s))) if False else frozenset(cyc))
    return res
