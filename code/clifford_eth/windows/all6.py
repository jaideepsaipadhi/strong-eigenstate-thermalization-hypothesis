from fastc import cseq
import random,itertools,time
random.seed(7); t0=time.time()
strs=[''.join(s) for s in itertools.product('IXYZ',repeat=6) if s[0]!='I' and s[-1]!='I']
random.shuffle(strs)
res=[]
def greedy(c,W,tries):
    best=0
    for _ in range(tries):
        order=list(range(W)); random.shuffle(order); S=[]
        for s in order:
            if all(c[abs(s-x)] for x in S): S.append(s)
        best=max(best,len(S))
    return best
for p in strs:
    if time.time()-t0>240: break
    c=cseq(p,512); res.append((greedy(c,512,15),p))
res.sort()
print("checked",len(res),"of",len(strs)," smallest cliques:",res[:8]," median",res[len(res)//2][0])
