import numpy as np,sys
OFF=300
def lp(d):
    a=np.zeros(2*OFF+1,np.int64)
    for e in d: a[e+OFF]^=1
    return a
def mulp(a,b): return (np.convolve(a,b)%2)[OFF:OFF+2*OFF+1]
s1=lp([-1,0,1]); s=lp([-1,1])
def M(v): x,z=v; return ((x+z)%2,(mulp(s1,x)+mulp(s,z))%2)
def B(v,w): x,z=v;x2,z2=w; return (np.convolve(x,z2[::-1])+np.convolve(z,x2[::-1]))%2
v=(lp([]),lp([0])); w=v
K=int(sys.argv[1])
for k in range(1,K+1):
    w=M(w); g=B(v,w); idx=np.nonzero(g)[0]-2*OFF
    row=''.join('#' if d in set(idx) else '.' for d in range(-k-1,k+2))
    print(f'{k:3d} '+' '*(K-k)+row)
