// Disordered self-dual KIM: fields h_j iid uniform in [0,2pi), static in time. Disorder-average of |<0|U^t|0>|^2 and of sigma=||1_X U^t 1_X|| (X=even sites 0).
#include <stdio.h>
#include <stdlib.h>
#include <complex.h>
#include <math.h>
typedef double complex cd; int L; long N; cd *ph; long MASK=0;
void applyU(cd *v,int inv){ if(!inv) for(long s=0;s<N;s++) v[s]*=ph[s]; double c=1/sqrt(2); cd m=inv? I*c:-I*c;
  for(int j=0;j<L;j++){ long b=1L<<j; for(long s=0;s<N;s++) if(!(s&b)){ cd a=v[s],d=v[s|b]; v[s]=c*a+m*d; v[s|b]=m*a+c*d; } }
  if(inv) for(long s=0;s<N;s++) v[s]*=conj(ph[s]); }
int inX(long s){return (s&MASK)==0;}
int main(int argc,char**argv){ L=atoi(argv[1]); int t=atoi(argv[2]); int S=atoi(argv[3]); N=1L<<L; for(int j=0;j<L;j+=2) MASK|=1L<<j;
  ph=malloc(N*sizeof(cd)); cd*v=malloc(N*sizeof(cd)); double *h=malloc(L*sizeof(double)); srand(11);
  double e2=0, sg=0;
  for(int r=0;r<S;r++){ for(int j=0;j<L;j++) h[j]=2*M_PI*rand()/(double)RAND_MAX;
    for(long s=0;s<N;s++){ double e=0; for(int j=0;j<L;j++){ int z1=(s>>j&1)?-1:1, z2=(s>>((j+1)%L)&1)?-1:1; e+=M_PI/4*z1*z2+h[j]*z1;} ph[s]=cexp(-I*e);}
    for(long s=0;s<N;s++) v[s]=0; v[0]=1; for(int k=0;k<t;k++) applyU(v,0); e2+=creal(v[0]*conj(v[0]));
    // sigma by power iteration
    for(long s=0;s<N;s++) v[s]=inX(s)?(rand()/(double)RAND_MAX-.5)+I*(rand()/(double)RAND_MAX-.5):0; double lam=0;
    for(int it=0;it<40;it++){ double nn=0; for(long s=0;s<N;s++) nn+=creal(v[s]*conj(v[s])); nn=sqrt(nn); for(long s=0;s<N;s++) v[s]/=nn;
      for(int k=0;k<t;k++) applyU(v,0); for(long s=0;s<N;s++) if(!inX(s)) v[s]=0; for(int k=0;k<t;k++) applyU(v,1); for(long s=0;s<N;s++) if(!inX(s)) v[s]=0;
      double m=0; for(long s=0;s<N;s++) m+=creal(v[s]*conj(v[s])); lam=sqrt(m);} sg+=sqrt(lam); }
  printf("L=%d t=%d samples=%d  E|echo|^2*2^L=%.3f   E sigma=%.4f  -log2(Esigma)/L=%.3f\n",L,t,S,e2/S*N,sg/S,-log2(sg/S)/L); }
