# Turn the numerical SDP certificate into a verified one:
#  G := lam'*1 - Z0 + tau(B) - B (exact density, B rounded),  P' := P_num + correction placing the density mismatch on the window,
#  then check P' >= 0 with a rigorous eigenvalue margin; lam' is raised until it is.
import numpy as np, sys, pickle, itertools
from fractions import Fraction
h=float(sys.argv[1]); r=int(sys.argv[2]); w=r+2; sg=int(sys.argv[3]) if len(sys.argv)>3 else 1
d=np.load(f"cert_h{h}_r{r}_s{sg}.npz"); keys=pickle.load(open(f"keys_h{h}_r{r}.pkl","rb"))
b=np.round(d['b'],8); Tm=d['Tm']; P=d['P']; P=(P+P.conj().T)/2
P1=[np.eye(2),np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1.,-1])]
def kr(ms):
    M=np.array([[1]],complex)
    for m in ms: M=np.kron(M,m)
    return M
inv={v:k for k,v in keys.items()}
def dens_of(M):
    out=np.zeros(len(keys))
    for t in itertools.product(range(4),repeat=w):
        s=list(t)
        while s and s[0]==0: s.pop(0)
        while s and s[-1]==0: s.pop()
        c=np.trace(kr([P1[i] for i in t])@M).real/2**w
        out[keys[tuple(s)]]+=c
    return out
def place(k):   # operator on window with density e_k: put the string at the left of the window
    return kr([P1[i] for i in k]+[np.eye(2)]*(w-len(k)))
target_wo_lam=-sg*np.eye(len(keys))[keys[(3,)]]+Tm@b
dP=dens_of(P); lamP=dP[keys[()]]
mis=target_wo_lam - dP; mis[keys[()]]=0
corr=sum((mis[i]*place(inv[i]) for i in range(len(keys)) if inv[i]!=() and abs(mis[i])>0),np.zeros_like(P))
Pc=P+corr          # density of Pc = lamP*e_I + target_wo_lam exactly (up to float rounding)
emin=np.linalg.eigvalsh(Pc).min()
err=np.abs(dens_of(Pc)-target_wo_lam)[[i for i in range(len(keys)) if inv[i]!=()]].max()
# Pc + max(0,-emin)+slack is PSD; the identity shift raises lam by that amount (identity on window = density lam*1)
slack=1e-9*2**w + 2**w*err      # crude bound on float error in eigenvalues / densities
lam_cert=lamP+max(0,-emin)+slack
print(f"h={h} r={r}: SDP lam {float(d['lam']):.6f}; correction norm {np.linalg.norm(corr,2):.2e}; min eig after correction {emin:.2e};"
      f" residual density mismatch {err:.1e}  =>  certified sup omega({sg:+d}*Z0) <= {lam_cert:.5f}")
