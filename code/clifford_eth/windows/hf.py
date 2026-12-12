import stim,pickle,numpy as np
L=pickle.load(open('four_layer_window5_circuit.pkl','rb'))
def full(N):
    T=stim.Tableau(N)
    for xs,zs,off in L:
        t=stim.Tableau.from_conjugated_generators(xs=[stim.PauliString(s.replace('_','I')) for s in xs],zs=[stim.PauliString(s.replace('_','I')) for s in zs])
        for c in range(0,N,2): T.append(t,[(c+off)%N,(c+off+1)%N])
    return T
def ratio(pstr,cells):
    N=2*cells; Tb=full(N)
    O=stim.PauliString(N)
    for i,ch in enumerate(pstr):
        if ch!='I': O[i]="_XYZ".index(ch)
    P=O; seq=[]; 
    for t in range(1,8*cells+1):
        P=Tb(P); seq.append(0 if P.commutes(O) else 1)
        if P==O or P==-O: break
    T=len(seq); c=np.array(seq[-1:]+seq[:-1]) # c(delta) for delta=0..T-1 (delta=0 -> commutes)
    c=np.array([0]+seq[:-1]) if seq[-1]==0 else np.array([0]+seq[:-1])
    lam=np.fft.fft(c).real  # eigenvalues of Cayley graph
    lmax=lam[0]; lmin=lam.min()
    return T, (-lmin/(lmax-lmin))**0.5 if lmax>lmin else 1.0
for p in []:#,"XIYYZY","YXIYYZ","XXZXIX"]:
    out=[ratio(p,c) for c in [32,64,128,256]]
    print(p, [(T,round(r,3)) for T,r in out],flush=True)
print("--- atoms: max_{j!=0}|lam_j|/lam_0 and argmax j/T")
def atoms(pstr,cells):
    N=2*cells; Tb=full(N); O=stim.PauliString(N)
    for i,ch in enumerate(pstr):
        if ch!='I': O[i]="_XYZ".index(ch)
    P=O; seq=[]
    for t in range(1,8*cells+1):
        P=Tb(P); seq.append(0 if P.commutes(O) else 1)
        if P==O or P==-O: break
    c=np.array([0]+seq[:-1]); lam=np.fft.fft(c); T=len(c)
    a=np.abs(lam[1:]); j=np.argmax(a)+1
    return T, round(a.max()/abs(lam[0]),3), f"{j}/{T}"
for p in ["XYZXY","XIYYZY","YXIYYZ","XXZXIX"]:
    print(p,[atoms(p,c) for c in [32,64,128,256,512]],flush=True)
