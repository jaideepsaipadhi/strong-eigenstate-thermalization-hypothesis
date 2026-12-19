# find exponents m_1<...<m_j with c(sum eps_i 2^{m_i}) = 1 for every nonzero eps in {-1,0,1}^j  (Riesz product certificate)
import pickle, itertools
trans,out=pickle.load(open("auto.pkl","rb"))
def C(n):
    n=abs(n); s=0
    while n: s=trans[s][n&1]; n>>=1
    return out[s]
def ok(ms):
    for eps in itertools.product((-1,0,1),repeat=len(ms)):
        if any(eps) and not C(sum(e*2**m for e,m in zip(eps,ms))): return False
    return True
sols=[[0]]
for depth in range(2,9):
    new=[]
    for ms in sols:
        for g in range(1,13):
            m2=ms+[ms[-1]+g]
            if ok(m2): new.append(m2)
    sols=new[:200]
    print(f"depth {depth}: {len(new)} extensions; e.g. gaps {[b-a for a,b in zip(sols[0],sols[0][1:])] if sols else None}",flush=True)
    if not sols: break
