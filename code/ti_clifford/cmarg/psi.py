exec(open('/tmp/phisolve.py').read().split("# unknowns")[0])
sig=lambda f,g:(lp(tau,f)^g, set(f))
random.seed(5);c1=c2=c3=0;N=100
for _ in range(N):
    f={random.randint(-8,8) for _ in range(5)};g={random.randint(-8,8) for _ in range(5)}
    # test Phi(tau*w)=0
    c1+=not rv(Phi(lp(tau,f),lp(tau,g))).any()
    # Phi∘sigma∘T0 == rho∘Phi ?
    c2+=np.array_equal(rv(Phi(*sig(*T0(f,g)))), (Rm@rv(Phi(f,g))%2).astype(np.uint8))
    # Phi∘sigma∘T1 == rho∘Phi∘sigma ?
    c3+=np.array_equal(rv(Phi(*sig(*T1(f,g)))), (Rm@rv(Phi(*sig(f,g)))%2).astype(np.uint8))
print("Phi(tau w)=0:",c1,"/",N," PhiσT0=ρΦ:",c2," PhiσT1=ρΦσ:",c3)
