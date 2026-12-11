import numpy as np,sys
OFF=40000
def step(v):
  x0,z0,x1,z1=v
  # image: new = sum over basis of coeff * column
  # col x0:(y^-1,0,0,y^-1+1) col z0:(0,y^-1,0,1) col x1:(1,1+y,y,1+y) col z1:(1,1+y,y,1)
  ym=lambda p:p>>1; yp=lambda p:p<<1
  nx0=ym(x0)^x1^z1
  nz0=ym(z0)^x1^yp(x1)^z1^yp(z1)
  nx1=yp(x1)^yp(z1)
  nz1=ym(x0)^x0^z0^x1^yp(x1)^z1
  return (nx0,nz0,nx1,nz1)
def coef(p): return (p>>OFF)&1
def seq(v0,N):
  v=v0;a=[]
  for d in range(N):
    # symplectic pairing with v0 at cell 0: x0*z0' + z0*x0' + x1*z1' + z1*x1'
    a.append((coef(v0[0])&coef(v[1]))^(coef(v0[1])&coef(v[0]))^(coef(v0[2])&coef(v[3]))^(coef(v0[3])&coef(v[2])))
    v=step(v)
  return np.array(a)
B=1<<OFF
if __name__=='__main__':
  N=int(sys.argv[1]) if len(sys.argv)>1 else 300
  a=seq((0,B,0,B),N)   # Z0Z1
  print(''.join(map(str,a[:128])))
