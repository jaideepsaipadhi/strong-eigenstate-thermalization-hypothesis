// Averaged FUP: R = E_{s in X} ||1_X U^t |s>||^2 (sampled), X = even sites 0. Haar value = |X|/N = 2^{-L/2}.
#include <stdio.h>
#include <stdlib.h>
#include <complex.h>
#include <math.h>
typedef double complex cd; int L; long N; double h; cd *ph; long MASK=0;
void applyU(cd *v){ for(long s=0;s<N;s++) v[s]*=ph[s]; double c=1/sqrt(2); cd m=-I*c;
  for(int j=0;j<L;j++){ long b=1L<<j; for(long s=0;s<N;s++) if(!(s&b)){ cd a=v[s],d=v[s|b]; v[s]=c*a+m*d; v[s|b]=m*a+c*d; } } }
int main(int argc,char**argv){ L=atoi(argv[1]); h=atof(argv[2]); int t=atoi(argv[3]); int S=atoi(argv[4]); N=1L<<L;
  for(int j=0;j<L;j+=2) MASK|=1L<<j;
  ph=malloc(N*sizeof(cd)); cd*v=malloc(N*sizeof(cd));
  for(long s=0;s<N;s++){ double e=0; for(int j=0;j<L;j++){ int z1=(s>>j&1)?-1:1, z2=(s>>((j+1)%L)&1)?-1:1; e+=M_PI/4*z1*z2+h*z1;} ph[s]=cexp(-I*e);}
  srand(7); double acc=0;
  for(int k=0;k<S;k++){ long s0; do{ s0=((long)rand()<<16 ^ rand())&(N-1);}while(s0&MASK);
    for(long s=0;s<N;s++) v[s]=0; v[s0]=1; for(int r=0;r<t;r++) applyU(v);
    double p=0; for(long s=0;s<N;s++) if(!(s&MASK)) p+=creal(v[s]*conj(v[s])); acc+=p; }
  acc/=S; printf("L=%d h=%.4f t=%d R=%.3e  log2(R)/L=%.4f  (Haar -0.5)\n",L,h,t,acc,log2(acc)/L); }
