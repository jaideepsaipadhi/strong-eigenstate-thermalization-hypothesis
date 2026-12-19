# (FW) check: dim{eta in A_N : C eta in A_M} vs generic max(0,|A_N|+|A_M|-g), toric model
import sys,subprocess
sys.argv=['x'];exec(open('frobfam.py').read().split("def run")[0])
from fractions import Fraction
def hull(P):
    def cross(o,a,b):return (a[0]-o[0])*(b[1]-o[1])-(a[1]-o[1])*(b[0]-o[0])
    P=sorted(P);lo=[];up=[]
    for p in P:
        while len(lo)>=2 and cross(lo[-2],lo[-1],p)<=0: lo.pop()
        lo.append(p)
    for p in reversed(P):
        while len(up)>=2 and cross(up[-2],up[-1],p)<=0: up.pop()
        up.append(p)
    return lo[:-1]+up[:-1],cross
def analyze(mono,label):
    mono=set(mono);H,cross=hull(mono)
    xs=[p[0] for p in mono];ys=[p[1] for p in mono]
    ins=lambda q:all(cross(H[i],H[(i+1)%len(H)],q)>0 for i in range(len(H)))
    I=[(x,y) for x in range(min(xs),max(xs)+1) for y in range(min(ys),max(ys)+1) if ins((x,y))]
    g=len(I);idx={u:i for i,u in enumerate(I)}
    col={}
    for (a,b) in I: col.setdefault(a,[]).append(b)
    h={u:min(max(col[u[0]])-u[1],u[1]-min(col[u[0]])) for u in I}  # vertical depth (0-based)
    C=[]
    for u in I:
        r=0
        for v in I:
            if (2*v[0]-u[0],2*v[1]-u[1]) in mono: r|=1<<idx[v]
        C.append(r)
    def rank(rows):
        basis={};rk=0
        for r in rows:
            while r:
                p=r.bit_length()-1
                if p in basis: r^=basis[p]
                else: basis[p]=r;rk+=1;break
        return rk
    hmax=max(h.values());print(label,"g",g,"max depth",hmax)
    for N in range(0,hmax+1):
        AN=[u for u in I if h[u]>=N]
        row=[]
        for M in range(0,hmax+1):
            notM=sum(1<<idx[v] for v in I if h[v]<M)
            # eta = sum_{u in AN} x_u w_u ; constraint: (C eta) restricted to notM coords = 0
            imgs=[C[idx[u]]&notM for u in AN]
            d=len(AN)-rank(imgs)
            AM=sum(1 for v in I if h[v]>=M)
            row.append(f"{d}/{max(0,len(AN)+AM-g)}")
        print(f" N={N} |A_N|={len(AN)}:"," ".join(row))
base=subprocess.run(['./layers','8','101','0'],capture_output=True,text=True).stdout.split('\n')
D=int(base[0].split()[1]);L0=[l.split() for l in base[1:1+D]]
for k in [1,2,3]:
    lines=[f"{b} {int(s0)*2**j} {int(s1)*2**j}" for j in range(k) for b,s0,s1 in L0]
    open('/tmp/fl.txt','w').write(f"D {len(lines)}\n"+"\n".join(lines)+"\n")
    analyze(chi_monos(loadM('/tmp/fl.txt')),f"k={k}")
