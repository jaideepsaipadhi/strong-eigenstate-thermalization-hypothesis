import sys
exec(open('/tmp/obs3.py').read().split("agree=dis=0")[0].replace("A=set(map(int,sys.argv[1].split(',')))","A=set(map(int,sys.argv[1].split(',')))"))
Lam=lambda S:{e//2 for e in S if e%2==0}
def T0p(f,g): return (Lam(f), Lam(f^lp(tau,g)))
def T1p(f,g): return (Lam(lp(tau,f)^g), Lam(g))
def chain_kry(c1,c0,J=12,K=200,word=None):
    f,g=c1,c0
    for _ in range(J): f,g=T0p(f,g)
    for k in range(K):
        if 0 in f: return False
        f,g=word(f,g)
    return True
for name,wd in (("T1 only",T1p),("T1T0 alternating",lambda f,g:T0p(*T1p(f,g)))):
    agree=dis=0
    for bits in range(1,1<<(2*W)):
        v1={k for k in range(W) if bits>>(2*k)&1};w2={k for k in range(W) if bits>>(2*k+1)&1}
        c1,c0=cc(v1,w2);r=R(v1,w2);ch=(not r) or (ap(r)%T==0)
        kc=chain_kry(c1,c0,word=wd)
        agree+=(kc==ch);dis+=(kc!=ch)
    print(sorted(A),W,name,"agree",agree,"disagree",dis)
