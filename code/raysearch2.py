import itertools
g={};exec(open('/tmp/g/grid.py').read().split('Pk=[s0]')[0],g)
mul,op,add,tau1,sign,T=g['mul'],g['op'],g['add'],g['tau1'],g['sign'],g['T']
def tau(A):
    R={}
    for k,v in A.items():
        t={():v}
        for s,p in k:t=mul(t,tau1(s,p))
        R=add(R,t)
    return R
res=['XX','XIX','XIY','XIZ','XXX','XXY','XXZ','XYX','XYY','XYZ','XZX','XZY','XZZ','YIX','YIY','YXX','YYX','YYY','YZX','ZIX','ZIZ','ZXX','ZYX','ZZX','ZZZ']
def P(s):
    A={():1}
    for i,c in enumerate(s):
        if c!='I':A=mul(A,op(i,c))
    return A
found=[]
for s in res:
    A=P(s)
    for b in (1,2):
        imgs=[A]
        for n in range(1,4 if b==1 else 3):
            B=imgs[-1]
            for _ in range(b):B=tau(B)
            imgs.append(B)
        for a in range(-b-2,b+3):
            sg=[sign(A,T(imgs[n],a*n)) for n in range(1,len(imgs))]
            if all(x=='+' for x in sg):found.append((s,a,b,''.join(sg)))
    print(s,[f for f in found if f[0]==s],flush=True)
