exec(open('/tmp/cl/glide4.py').read().split('s=y**2')[0])
exec(open('/home/claude/strong-eigenstate-thermalization-hypothesis/code/clifford_eth/windows/fastc.py').read().split('\nfor')[0])
p='IXIYYZY';ref=cseq(p,12)
for name,vv in (('y^cell',vecp(p)),('y^-cell',vecp(p).subs(y,1/y))):
  for side in (0,1):
    out=[]
    for n in range(1,12):
      a=vv.subs(y,1/y); b=(A**n)*vv
      e=sp.expand((a.T*J*b)[0]) if side==0 else sp.expand((b.subs(y,1/y).T*J*vv)[0])
      out.append(int(0 in lp(e)))
    print(name,side,out==ref[1:12],out)
print('ref',ref[1:12])
