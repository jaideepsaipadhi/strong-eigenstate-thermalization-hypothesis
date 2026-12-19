# Renormalization chain (gamma,beta) -> ((gamma t + beta)_even, beta_even). P thermal iff the chain never reaches (0,0).
import exact_general as E, itertools, sys
def mul(A,B):
    C={}
    for a in A:
        for b in B: C[a+b]=C.get(a+b,0)^1
    return frozenset(e for e,v in C.items() if v)
T=frozenset({-1,0,1})
def ev(A): return frozenset(e//2 for e in A if e%2==0)
def chain(g,b):
    g,b=frozenset(g),frozenset(b); seen=[]
    for j in range(64):
        if not g and not b: return ('nonthermal',j)
        if not b and g in (frozenset({0}),frozenset({-1,1}),frozenset({-1,0,1})): return ('thermal',j,tuple(sorted(g)))
        assert g==frozenset(-e for e in (g ^ (mul(T,b) if b else frozenset()))) , "symmetry invariant violated"
        g,b=ev(mul(g,T)^b),ev(b)
    return ('undecided',)
if __name__=='__main__':
    mism=0; tot=0
    for L in range(1,8):
        for s in itertools.product(range(4),repeat=L):
            if s[0]==0 or s[-1]==0: continue
            g,b=E.polys(s); r=chain(g,b); tot+=1
            if r[0]=='undecided': print("UNDECIDED",s); mism+=1
    print("strings",tot,"undecided",mism)
