# Odd time steps: restrict to k in qZ. p_{qc} = p_q * P_c(T_q), p_{qc-1} = p_{q-1} P_c(T_q) + P_{c-1}(T_q)  (char 2),
# where T_q = tr M^q = p_{q+1}+p_{q-1} and P_c is the Chebyshev sequence of T_q. So the restricted pair is
# (gamma p_q + beta p_{q-1}, beta) with trace T_q. Then run the 2-power renormalization with trace T_q.
import gen_t as G, sys
def mul(A,B):
    C={}
    for a in A:
        for b in B: C[a+b]=C.get(a+b,0)^1
    return frozenset(e for e,v in C.items() if v)
def cheb(t,n):
    p=[frozenset(),frozenset({0})]
    for k in range(2,n+2): p.append(mul(p[-1],t)^p[-2])
    return p
def ev(A): return frozenset(e//2 for e in A if e%2==0)
def chain(g,b,T,steps=40):
    for j in range(steps):
        if not g and not b: return j
        g,b=ev(mul(g,T)^b),ev(b)
    return None
t=frozenset(eval(sys.argv[1])); g=frozenset(eval(sys.argv[2])); b=frozenset(eval(sys.argv[3]) if len(sys.argv)>3 else [])
p=cheb(t,70)
for q in range(1,64,2):
    Tq=p[q+1]^p[q-1]; gq=mul(g,p[q])^mul(b,p[q-1])
    # check identity p_{qc} = p_q P_c(T_q) for c=2,3
    P=cheb(Tq,4)
    if 3*q<=70: assert p[2*q]==mul(p[q],P[2]) and p[3*q]==mul(p[q],P[3]) and p[2*q-1]==(mul(P[2],p[q-1])^P[1])
    j=chain(gq,b,Tq)
    if j is not None: print(f"q={q}: commuting sublattice qZ x 2^{j}Z  (T_q span {min(Tq)}..{max(Tq)})")
print("space-only restrictions:")
def v2(T):
    s=0
    while all(e%(2**(s+1))==0 for e in T) and s<10: s+=1
    return s
for q in range(1,64,2):
    Tq=p[q+1]^p[q-1]; s=v2(Tq)
    if s>0:
        gq=mul(g,p[q])^mul(b,p[q-1]); m=2**s
        free=[r for r in range(m) if not any(e%m==r for e in gq) and not any(e%m==r for e in b)]
        print(f"q={q}: T_q in F2[y^(+-{m})], residues r mod {m} where gamma_q,beta vanish: {free}")
