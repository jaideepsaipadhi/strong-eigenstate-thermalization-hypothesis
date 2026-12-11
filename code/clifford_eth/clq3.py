exec(open('/tmp/th/clqall.py').read().split("cases=[]")[0])
for sp in [{1:'X',2:'Y',3:'Z'},{1:'Y',2:'Z',3:'X'},{1:'Z',2:'Y',3:'Y'},{1:'Z',2:'Z',3:'Y'}]:
  a=seqg(mk2(sp),1<<16);res=kernel_aut(a,P=400)
  print(sp,'states',None if res is None else len(res[1]),'clique (b,c):',None if res is None else find_clique(*res),flush=True)
