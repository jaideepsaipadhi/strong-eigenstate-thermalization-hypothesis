exec(open('/tmp/z.py').read().split("Fm=np.array(F)")[0])
Dm=(R0+R1)%2
rows=[];f=lam.copy()
for n in range(200): rows.append(f); f=(f@Dm)%2
print("dim span{lam D^n}:",np.linalg.matrix_rank(G2(np.array(rows))),"obs",len(F))
