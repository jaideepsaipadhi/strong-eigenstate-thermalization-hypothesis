# Exact dichotomy sweep for longer Pauli strings: Riesz family (exact prover) vs commuting 2^j-sublattice (Frobenius criterion).
import exact_general as E, itertools, sys
def mul(A,B):
    C={}
    for a in A:
        for b in B: C[a+b]=C.get(a+b,0)^1
    return {e for e,v in C.items() if v}
def tj(j): return {-(2**j),0,2**j}
def sublattice_level(g,b,jmax=4):
    # copies on 2^j Z x 2^j Z commute iff the 0 mod 2^j parts of A_j and beta vanish, where
    # gamma p_{2^j c} + beta p_{2^j c - 1} = A_j p_c(y^{2^j}) + beta p_{c-1}(y^{2^j})   (B_j = beta always)
    A=set(g); B=set(b)
    for j in range(1,jmax+1):
        # one more doubling: p_{2m} = t(y) p_m(y^2) with y -> y^{2^{j-1}};  p_{2m-1} = p_m(y^2)+p_{m-1}(y^2)
        T=tj(j-1)
        A=mul(A,T)^B ; # coefficient of p_c(...) : A*t_{j-1} + B ; coefficient of p_{c-1}: B
        if not {e for e in A if e%(2**j)==0} and not {e for e in B if e%(2**j)==0}: return j
    return None
dirs=[(1,-1),(2,-1),(2,1),(1,1),(2,2),(2,-2),(4,-4),(4,4),(8,-4),(8,4),(4,-2),(4,2),(8,-8),(8,8),(4,0),(2,0),(8,-6),(8,6),(16,-8),(16,8)]
L=int(sys.argv[1]); bad=[]; cnt={'thermal':0,'sub':0,'both':0,'neither':0}
for s in itertools.product(range(4),repeat=L):
    if s[0]==0 or s[-1]==0: continue
    g,b=E.polys(s); sub=sublattice_level(g,b)
    rf=None
    for q,r in dirs:
        ok,_=E.prove(s,q,r)
        if ok: rf=(q,r); break
    key='both' if rf and sub else 'thermal' if rf else 'sub' if sub else 'neither'
    cnt[key]+=1
    if key in ('both','neither'): bad.append(("".join("IXYZ"[p] for p in s),rf,sub)); print(bad[-1],flush=True)
print(L,cnt,flush=True)
