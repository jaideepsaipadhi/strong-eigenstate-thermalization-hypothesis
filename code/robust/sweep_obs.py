# For each Pauli string A (range<=3), find exact anticommutation {A, T^a tau^k A}=0 at generic h; report interior zeros.
import sys, itertools
exec(open('pauli_evolve.py').read().split('O={((0,3),):1.0}')[0])
def anti_str(Akey,Okey):
    dA=dict(Akey); dO=dict(Okey); n=0
    for s,p in dA.items():
        q=dO.get(s,0)
        if q and q!=p: n+=1
    return n%2==1
res=[]
for L in (1,2,3):
    for s in itertools.product(range(4),repeat=L):
        if s[0]==0 or s[-1]==0: continue
        A=tuple((i,p) for i,p in enumerate(s) if p)
        O={A:1.0}; zeros=[]
        for k in range(1,kmax+1):
            O=tau(O)
            for a in range(-k-L,k+L+1):
                if all(anti_str(A,tuple((i+a,p) for i,p in key)) for key in O): zeros.append((k,a))
        name="".join("IXYZ"[p] for p in s)
        # interior: |a| < k-1 roughly (not on the light-cone lines)
        inter=[(k,a) for k,a in zeros if abs(a)<k-1-(L-1)]
        res.append((name,zeros,inter))
        print(name, "zeros:",zeros, " interior:",inter,flush=True)
