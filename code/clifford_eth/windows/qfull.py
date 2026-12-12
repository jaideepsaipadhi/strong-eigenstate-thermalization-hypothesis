import sys
circ=sys.argv[1];Wb=int(sys.argv[2])
sys.argv=['x',circ,'1']
exec(open('/tmp/cl/ctspace.py').read().split("for W in")[0].replace("sys.argv=['x',sys.argv[1],'1']",""))
for K in (150,300):
  print(circ,'box',Wb,'K',K,'dim CT-vanishing (no symmetry):',nullspace_dim(Wb,K),flush=True)
