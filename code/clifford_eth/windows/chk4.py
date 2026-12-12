exec(open('hf.py').read().split("def ratio")[0])
import numpy as np
def seqc(pstr,cells):
    N=2*cells; Tb=full(N); O=stim.PauliString(N)
    for i,ch in enumerate(pstr):
        if ch!='I': O[i]="_XYZ".index(ch)
    P=O; seq=[0]
    for t in range(1,8*cells+1):
        P=Tb(P)
        if P==O or P==-O: break
        seq.append(0 if P.commutes(O) else 1)
    return np.array(seq)
for p in ["XIYYZY","XYZXY"]:
    for cells in [16,64,256]:
        c=seqc(p,cells); T=len(c)
        print(p,cells,"T",T,"anticommuting density",round(c.mean(),3),{q: c[::q].sum() for q in [2,4,8,16]})
