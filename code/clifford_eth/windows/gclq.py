from fastc import cseq
import random
def greedy(c,W,tries=200):
    best=[]
    for _ in range(tries):
        order=list(range(W)); random.shuffle(order); S=[]
        for s in order:
            if all(c[abs(s-x)] for x in S): S.append(s)
        if len(S)>len(best): best=S
    return len(best)
if __name__=="__main__":
  random.seed(1)
  c={p:cseq(p,4096) for p in ["XIYYZY","YXIYYZ","XXZXIX","XYZXY"]}
  for p in c:
      print(p,[ (W,greedy(c[p],W,60 if W>1000 else 200)) for W in [64,256,1024,4096]],flush=True)
