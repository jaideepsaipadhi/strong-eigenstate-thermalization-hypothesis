import numpy as np
L=16
def mul(a,b):  # 2D cyclic convolution over F2
    r=np.zeros((L,L),int)
    for i,j in zip(*np.nonzero(a)): r^=np.roll(np.roll(b,i,0),j,1)
    return r
t=np.zeros((L,L),int);t[1,0]=t[-1,0]=t[0,1]=t[0,-1]=1
one=np.zeros((L,L),int);one[0,0]=1
def step(v):
    x,z=v;return (x^z, mul(t,x)^mul(t,z)^z)
def conj(a): return np.roll(np.roll(a[::-1,::-1],1,0),1,1)
v0=(np.zeros((L,L),int),one.copy());v=v0;bad=0
for k in range(1,33):
    v=step(v)
    if k%2==0:
        f=mul(conj(v0[0]),v[1])^mul(conj(v0[1]),v[0])
        bad+=f[::2,::2].sum()
print('anticommuting sublattice entries',bad)
