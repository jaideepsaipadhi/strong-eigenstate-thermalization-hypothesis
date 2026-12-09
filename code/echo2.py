import numpy as np, sys
exec(open('echo.py').read().split("for h in")[0].replace("for _ in range(n):\n        v=ph*v","for _ in range(T):\n        v=ph*v").replace("def run(n,h,basis):","def run(n,h,basis,T):"))
for h in (0.7,1.1):
  for n in (10,11,12):
    print(f'h={h} n={n} Z-echo vs t:',' '.join(f't={T}:{run(n,h,"Z",T):.3f}' for T in (n-2,n-1,n,n+1,n+2,3*n//2,2*n)),flush=True)
