import galois
GF=galois.GF(2)
def facs(Aexp):
    d=max(Aexp)//2;c=[0]*(2*d+4)
    for e in Aexp: c[e+2]^=1
    c[3]^=1;c[0]^=1
    p=galois.Poly(c[::-1],field=GF);f,m=p.factors();return [q.degree for q in f]
import itertools
exec(open('cyc2.py').read().split("for A in")[0].replace('print(Aexp,"dim W",n,"K-cyclic span of a0 on W:",rk,"deficiency",n-rk)','return n-rk'))
seen=0
for d in range(2,8):
  for mid in itertools.combinations(range(1,d),2):
    A=[0]+[2*m for m in mid]+[2*d]
    fs=facs(A); df=run(A)
    print(A,"factor degs",fs,"r",len(fs),"deficiency",df,"r+1?",df==len(fs)+1, "allodd" if all(x%2 for x in fs) else "")
