import sys
exec(open('dw2.py').read().split('for w in')[0])
w=int(sys.argv[3])
B=np.array(window_basis(0,w)).T
M=B.conj().T@np.array([U(U(B[:,i])) for i in range(B.shape[1])]).T
ev=np.sort(np.abs(np.linalg.eigvals(M)))[::-1]
sv=np.linalg.svd(M,compute_uv=False)
print(f'h={h} L={L} w={w}: |eig| top',np.round(ev[:5],4),' sv top',np.round(sv[:3],4),' ||M^k||:',[round(np.linalg.norm(np.linalg.matrix_power(M,k),2),4) for k in range(1,6)])
