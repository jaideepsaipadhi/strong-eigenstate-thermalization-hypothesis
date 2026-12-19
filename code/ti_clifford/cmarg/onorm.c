#include <stdio.h>
#include <stdlib.h>
#include <complex.h>
#include <math.h>
int main(int c,char**v){FILE*f=fopen(v[1],"r");int L,T;fscanf(f,"%d %d",&L,&T);int n=2*L;long D=1L<<n;
 unsigned long *X=malloc(8*T),*Z=malloc(8*T);int*S=malloc(4*T);
 for(int t=0;t<T;t++)fscanf(f,"%lu %lu %d",&X[t],&Z[t],&S[t]);
 double complex *a=malloc(16*D),*b=malloc(16*D);srand(1);for(long i=0;i<D;i++)a[i]=(rand()/(double)RAND_MAX-.5)+I*(rand()/(double)RAND_MAX-.5);
 double lam=0;
 for(int it=0;it<80;it++){
  for(long i=0;i<D;i++)b[i]=0;
  for(int t=0;t<T;t++){unsigned long x=X[t],z=Z[t];int k=__builtin_popcountl(x&z)&3;double complex ph=S[t]*cpow(I,k);
    for(long i=0;i<D;i++){double sgn=(__builtin_popcountl(z&i)&1)?-1:1; b[i^x]+=ph*sgn*a[i];}}
  double nr=0;for(long i=0;i<D;i++){b[i]/=T;nr+=creal(b[i]*conj(b[i]));}nr=sqrt(nr);
  double na=0;for(long i=0;i<D;i++)na+=creal(a[i]*conj(a[i]));na=sqrt(na);lam=nr/na;
  for(long i=0;i<D;i++)a[i]=b[i]/nr;}
 printf("L=%d T=%d ||Obar|| ~ %.4f\n",L,T,lam);}
