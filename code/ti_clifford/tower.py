import numpy as np, sys
L=int(sys.argv[1]); fexp=[int(a) for a in sys.argv[2].split(',')]; b=int(sys.argv[3])
# state: a (X part), z (Z part) arrays length L ; M = x^b [[0,1],[1,f]]: (a,z) -> x^b (z, a + f z)
def step(a,z):
    fz=np.zeros(L,int)
    for e in fexp: fz^=np.roll(z,e)
    na=np.roll(z,b); nz=np.roll(a^fz,b)
    return na,nz
a0=np.zeros(L,int); z0=np.zeros(L,int); a0[0]=1
a,z=a0.copy(),z0.copy(); c=[]
for t in range(1,20_000_000):
    a,z=step(a,z)
    c.append(int((a0@z+z0@a)%2))
    if (a==a0).all() and (z==z0).all(): P=t; break
c=np.array(c[-P:][::-1][::-1]); c=np.roll(np.array(c),1)  # c[0]=t=P≡0
s=1-2*c; F=np.fft.fft(s)
print("L",L,"P",P,"mean",s.mean().round(4),"max|F(k≠0)|/P",(np.abs(F[1:]).max()/P).round(4),"/sqrt(P):",(np.abs(F[1:]).max()/np.sqrt(P)).round(2))
