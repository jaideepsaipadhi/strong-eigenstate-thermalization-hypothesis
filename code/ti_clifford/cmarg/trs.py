import random,subprocess,sys
import numpy as np
sys.argv=['x'];exec(open('frobfam.py').read().split("for seed in")[0])
J=np.array([[0,0,1,0],[0,0,0,1],[1,0,0,0],[0,1,0,0]])
def randsp(rng):
    A=np.eye(4,dtype=int)
    for _ in range(30):
        h=np.array([rng.randrange(2) for _ in range(4)])
        if not h.any(): continue
        for j in range(4):
            col=A[:,j]
            if (h@J@col)%2: A[:,j]=(A[:,j]+h)%2
    return A
def inv2(A):
    # inverse over F2 by brute: A^-1 = J A^T J for symplectic
    return (J@A.T@J)%2
def randinvol(rng):
    while True:
        A=randsp(rng)
        if ((A@A)%2==np.eye(4,dtype=int)).all() and not (A==np.eye(4,dtype=int)).all(): return A
def layline(A,s0,s1): return "".join(str(int(x)) for x in A.flatten())+f" {s0} {s1}"
def build(seed,d):
    rng=random.Random(seed);out=[]
    for part in range(2):
        V=[(randsp(rng),rng.choice([-1,0,1]),rng.choice([-1,0,1])) for _ in range(d)]
        for A,s0,s1 in V: out.append(layline(A,s0,s1))
        out.append(layline(randinvol(rng),0,0))
        # inverse of layer (gate then shift): undo shift then inverse gate. Encode shift layer as identity gate with -shift, then inverse gate with 0 shift
        I=np.eye(4,dtype=int)
        for A,s0,s1 in reversed(V):
            out.append(layline(I,-s0,-s1)); out.append(layline(inv2(A),0,0))
    return f"D {len(out)}\n"+"\n".join(out)+"\n"
for seed in [1,2,3]:
    for d in [2,4,6,8]:
        lay=build(seed,d);open(f"/tmp/trs_{seed}_{d}.txt","w").write(lay)
        M=(open('/tmp/fl.txt','w').write(lay),loadM('/tmp/fl.txt'))[1]
        mon=chi_monos(M);ms=set(mon)
        pal=all((4-a,b) in ms for a,b in mon)
        run(lay,f"trs seed{seed} d={d} pal_in_t={pal}")
