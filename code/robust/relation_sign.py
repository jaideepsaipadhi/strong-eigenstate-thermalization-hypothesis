# Sign of the Cayley-Hamilton relation  tau^4(P) * tau^2(T^-2 P) * tau^2(P) * tau^2(T^2 P) * P  = +-1  at h=pi/4
import sys
exec(open('pauli_evolve.py').read().split('O={((0,3),):1.0}')[0].replace("h=float(sys.argv[1]); kmax=int(sys.argv[2])","h=0.7853981634; kmax=0"))
def shift(A,a): return {tuple((s+a,p) for s,p in k):v for k,v in A.items()}
def tpow(A,n):
    for _ in range(n): A=tau(A)
    return A
for name in sys.argv[1:]:
    s=[("IXYZ".index(c)) for c in name]
    P={tuple((i,p) for i,p in enumerate(s) if p):1.0}
    R=smul(tpow(P,4),tpow(shift(P,-2),2)); R=smul(R,tpow(P,2)); R=smul(R,tpow(shift(P,2),2)); R=smul(R,P)
    print(name,"relation product =",{k:round(complex(v).real,6)+1j*round(complex(v).imag,6) for k,v in R.items()})
