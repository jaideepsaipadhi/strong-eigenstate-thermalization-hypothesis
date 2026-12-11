exec(open('/tmp/cl/gen_qca.py').read().split("if __name__")[0])
random.seed(4);T0=time.time();done=0
fams=[('m=3, 3 layers',3,lambda:[(stim.Tableau.random(2),i) for i in range(3)]),('m=3, 6 layers',3,lambda:[(stim.Tableau.random(2),i%3) for i in range(6)])]
while time.time()-T0<100 and done<3:
  for name,m,gen in fams:
    lay=gen();r,info=test_circuit(m,lay,kmax=3,budget=5)
    if r.startswith('none'):
      r2,info2=test_circuit(m,lay,kmax=5,budget=45)
      print(name,'k<=3:',r,'-> k<=5:',r2,info2,flush=True);done+=1
      if time.time()-T0>100: break
