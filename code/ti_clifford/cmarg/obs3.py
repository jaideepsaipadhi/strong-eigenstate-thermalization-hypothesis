import sys
exec(open('/tmp/obs2.py').read().split("# direct")[0].replace("A={0,2,8}","A=set(map(int,sys.argv[1].split(',')))"))
import galois
GF=galois.GF(2)
def ap(S,M=60):
    S={e+M for e in S};m=max(S)
    return galois.Poly([1 if (m-i) in S else 0 for i in range(m+1)],field=GF)
T=ap(tau,-min(tau))
W=int(sys.argv[2])
cache={}
def word(m):
    if m not in cache: cache[m]=obs_word(m,'rev')
    return cache[m]
def thermal(c1,c0,J=6):
    for L in range(1,25):
        for s in range(0,4):
            for a in range(1,33):
                t=[a<<(j*L+s) for j in range(J)]
                if all(val(*word(t[j]-t[i]),c1,c0) for i in range(J) for j in range(i+1,J)): return True
    return False
agree=dis=0;ex=[]
for bits in range(1,1<<(2*W)):
    v1={k for k in range(W) if bits>>(2*k)&1};w2={k for k in range(W) if bits>>(2*k+1)&1}
    c1,c0=cc(v1,w2);th=thermal(c1,c0)
    r=R(v1,w2);ch=(not r) or (ap(r)%T==0)
    if th!=(not ch): dis+=1;ex.append((hex(bits),th,ch))
    else: agree+=1
print("A",sorted(A),"W",W,"agree",agree,"disagree",dis,ex[:5])
