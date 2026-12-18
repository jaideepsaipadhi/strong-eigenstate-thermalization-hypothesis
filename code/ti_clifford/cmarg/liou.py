exec(open('/tmp/theta.py').read().split("G=None")[0])
import random
u=sinv(Th)
def ordS(S): return min(S) if S else 999
random.seed(4);mx=0;cnt=0;D=6
for _ in range(3000):
    C0={e for e in range(-D,D+1) if random.random()<.3};C1={e for e in range(-D,D+1) if random.random()<.3}
    if not C0 and not C1: continue
    s=smul(C0,u)^set(C1)
    o=ordS({e for e in s if e<=150})
    mx=max(mx,o);cnt+=1
print("N=deg tau span",max(tau)-min(tau),"D",D,"max ord_y(C0 u + C1) over",cnt,"samples:",mx,"| bound 3D+N+2 =",3*D+(max(tau)-min(tau))+2)
