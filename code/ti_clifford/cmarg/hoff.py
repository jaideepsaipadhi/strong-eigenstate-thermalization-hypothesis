import numpy as np,sys
a=np.fromfile(sys.argv[1],np.uint8).astype(float);T=len(a)
lam=np.real(np.fft.rfft(a));lmin=lam.min();lmax=lam[0]
th=T*(-lmin)/(lmax-lmin)
print(f"T={T} frac={a.mean():.4f} lmin/T={lmin/T:.5f} theta<={th:.0f} ||Obar||<={np.sqrt(th/T):.4f} (twisted x sqrt2: {np.sqrt(2*th/T):.4f})")
