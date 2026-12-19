# Claim: c(n)=1 for every n != 0 of the form sum eps_i 4^i, eps_i in {-1,0,1}.
# Proof by exploring the product of (borrow carry) x (automaton state), assuming the 7-state automaton for c.
import pickle
trans,out=pickle.load(open("auto.pkl","rb"))
assert all(out[trans[s][0]]==out[s] for s in out)   # high zero bits do not change the value
start=(0,0,False); seen={start}; stack=[start]; bad=[]
while stack:
    carry,s,nz=stack.pop()
    if carry==0 and nz and out[s]!=1: bad.append((carry,s))
    for e in (-1,0,1):
        x=e+carry; d=x%4; co=(x-d)//4
        s2=s
        for b in (d&1,(d>>1)&1):
            if b or s2!=0 or True: s2=trans[s2][b]
        st=(co,s2,nz or e!=0)
        if st not in seen: seen.add(st); stack.append(st)
print("reachable",len(seen),"violations",bad)
