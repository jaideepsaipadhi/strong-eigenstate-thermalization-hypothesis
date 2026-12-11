import numpy as np
exec(open('phase.py').read().split("k=5;")[0])
k=6;Q,F,z,U,ps,coords=build(k)
w,V=np.linalg.eig(U); V,_=np.linalg.qr(V); ang=np.angle(w)
# eigenvalues are phase*character; index characters by w; coset of subgroup of order o1 among eigenvalue ratios
o3=Q+1
worst=0
for o1 in [5,13]:
    Hs=o3//o1
    for vi in [1,3,7,11]:
        P=ps(coords(F(vi))).to_unitary_matrix(endian='little'); A=np.abs(V.conj().T@P@V)**2
        for i in range(Q):
            # coset: eigenvalues w_j with (w_j/w_i)^{o1}... S = {j: (w_j/w0)^{o1} == (w_i'/w0)^{o1}} choose arbitrary target class
            r=(w/w[i])**o1
            classes={}
            for j in range(Q): classes.setdefault(np.round(r[j],5),[]).append(j)
            for cls in classes.values(): worst=max(worst,A[i,cls].sum())
    print(f"o1={o1}: max coset row sum={worst:.4f}  bound 1/|H|+(2sqrtQ+1)/(Q+1)={1/Hs+(2*np.sqrt(Q)+1)/(Q+1):.4f}")
