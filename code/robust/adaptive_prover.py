# Riesz families with level-dependent generators: g_i = B^i * h_{i mod p}; all nonzero signed sums must lie in S_gamma
# (beta = 0, gamma symmetric, so S is invariant under k -> -k and a -> -a separately). Signed 2-adic machine.
import gen_t as G, itertools, sys
def prove(C,gam,hs,s,cap=20000):
    ss=list(s) if isinstance(s,(list,tuple)) else [s]*len(hs); p=len(hs)
    st0=frozenset((0,-j) for j in gam)
    init=(0,0,0,st0,False); stack=[init]; seen={init}
    def final_value(ck,ca,st):
        # flush with zero digits until carries in {0,-1}
        guard=0
        while ck not in (0,-1) or ca not in (0,-1):
            st=C.step(st,ck&1,ca&1); ck>>=1; ca>>=1
            guard+=1
            if guard>64: raise RuntimeError
        return sum(C.d(u+ck,w+ca) for u,w in st)%2
    while stack:
        i,ck,ca,st,nz=stack.pop()
        if nz:
            try:
                if final_value(ck,ca,st)!=1: return False,len(seen)
            except ValueError: return None,len(seen)
        q,r=hs[i]
        for e in (-1,0,1):
            xk=e*q+ck; xa=e*r+ca; s2=st
            for b in range(ss[i]):
                s2=C.step(s2,(xk>>b)&1,(xa>>b)&1)
            new=((i+1)%p,xk>>ss[i],xa>>ss[i],s2,nz or e!=0)
            if new not in seen:
                seen.add(new); stack.append(new)
                if len(seen)>cap: return None,len(seen)
    return True,len(seen)
if __name__=='__main__':
    C=G.Circuit(frozenset({-1,0,1}))
    print("KIM gamma=1, (2,1), base 4:",prove(C,[0],[(2,1)],2))
    print("KIM gamma=1, (1,1), base 4 (should fail):",prove(C,[0],[(1,1)],2))
    print("KIM gamma=y+1/y, (1,1), base 4:",prove(C,[-1,1],[(1,1)],2))
