import numpy as np, itertools
c=np.load("cline.npy"); c[0]=0; R=len(c)-1; L=120
def seq(e,r): return tuple(int(c[(2**e)*n+r]) for n in range(L))
states={}; trans={}; q=[(0,0)]; rep={}
while q:
    e,r=q.pop(0); s=seq(e,r)
    if s not in states: states[s]=len(states); rep[states[s]]=(e,r)
    i=states[s]
    if i in trans: continue
    trans[i]={}
    for b in (0,1):
        e2,r2=e+1,r+b*2**e; s2=seq(e2,r2)
        if s2 not in states: states[s2]=len(states); rep[states[s2]]=(e2,r2); q.append((e2,r2))
        trans[i][b]=states[s2]
out={i:int(s[0]) for s,i in states.items()}
def C(n):
    n=abs(n); s=0
    while n: s=trans[s][n&1]; n>>=1
    return out[s]
assert all(C(n)==c[n] for n in range(1,R+1)), "automaton mismatch"
print("automaton states",len(states),"verified on n<=",R)
print("trans",trans,"out",out)
import pickle; pickle.dump((trans,out),open("auto.pkl","wb"))
