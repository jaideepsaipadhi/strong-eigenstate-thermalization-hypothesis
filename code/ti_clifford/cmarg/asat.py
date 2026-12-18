exec(open('/tmp/fam.py').read().split("fams={")[0])
for amax in range(1,9):
    rows=[(lam@P(R1,a)@P(R0,c))%2 for a in range(amax+1) for c in range(20,20+40)]
    print(amax,np.linalg.matrix_rank(G2(np.array(rows))))
