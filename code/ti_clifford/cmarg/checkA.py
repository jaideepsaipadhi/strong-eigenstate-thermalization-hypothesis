import sys,subprocess
sys.argv=['x']
exec(open('b0.py').read().split("for f,e in")[0])
from math import comb
def hasse(p,k):
    x,s=p;c=0;i=0
    while x:
        if x&1:
            e=i-s;b=comb(e,k) if e>=0 else comb(k-e-1,k);c^=b&1
        x>>=1;i+=1
    return c
I4=[[int(i==j) for j in range(4)] for i in range(4)]
import collections
stats=collections.Counter()
for D in [8,12,16,24,32]:
  for seed in range(1,21):
    out=subprocess.run(['./layers',str(D),str(seed),'0'],capture_output=True,text=True).stdout
    open('/tmp/lc.txt','w').write(out);M=loadM('/tmp/lc.txt')
    M1=[[hasse(M[i][j],0) for j in range(4)] for i in range(4)]
    # eigenvalue 1?  rank(M1+I)
    if rank2([[M1[i][j]^I4[i][j] for j in range(4)] for i in range(4)])<4: stats[(D,'eig1')]+=1;continue
    P=M;l=1
    while [[hasse(P[i][j],0) for j in range(4)] for i in range(4)]!=I4: P=mm(P,M);l+=1
    s=None
    for k in range(1,12):
        C=[[hasse(P[i][j],k) for j in range(4)] for i in range(4)]
        if any(any(r) for r in C): s=(k,rank2(C));break
    ok= s is not None and s[1]==4
    stats[(D,'A' if ok else 'notA')]+=1
    stats[(D,'l=%d'%l)]+=1
for k in sorted(stats): print(k,stats[k])
