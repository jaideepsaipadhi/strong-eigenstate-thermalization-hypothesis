# Unsigned 2-adic state graph for a base pair (gamma, 0): states = F2-offset sets of the d-recursion; letters = bit pairs.
import gen_t as G, sys
t=frozenset(eval(sys.argv[1])); gam=sorted(eval(sys.argv[2])); C=G.Circuit(t)
start=frozenset((0,-j) for j in gam)
states={start:0}; order=[start]; trans={}
i=0
while i<len(order):
    s=order[i]; i+=1
    for kb in (0,1):
        for ab in (0,1):
            s2=C.step(s,kb,ab)
            if s2 not in states: states[s2]=len(order); order.append(s2)
            trans[(states[s],kb,ab)]=states[s2]
    if len(order)>200000: print("blowup"); break
val=[C.value(s) for s in order]
print("states",len(order),"accepting",sum(val))
import pickle; pickle.dump((order,trans,val),open("cgraph.pkl","wb"))
