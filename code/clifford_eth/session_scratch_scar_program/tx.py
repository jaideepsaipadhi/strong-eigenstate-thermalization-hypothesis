exec(open('stab.py').read().split('a,b=2,3')[0])
print('tau(X_3)=U^dag X3 U:',decomp(U.conj().T@op({3:X})@U))
