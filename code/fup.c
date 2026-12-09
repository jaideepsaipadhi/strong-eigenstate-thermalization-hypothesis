// FUP probe in C: sigma_max(1_X U^t 1_X), X = {configs with 0 on even sites}, KIM ring U = K exp(-i(pi/4 sum ZZ + h sum Z)).
// Power iteration on 1_X U^-t 1_X U^t 1_X using fast matvecs.
#include <stdio.h>
#include <stdlib.h>
#include <complex.h>
#include <math.h>
typedef double complex cd;
int L; long N; double h; cd *ph;
void applyU(cd *v,int inv){ // U = K D ; U^dag = D^* K^dag
  if(!inv) for(long s=0;s<N;s++) v[s]*=ph[s];
  double c=1/sqrt(2); cd m=inv? I*c : -I*c; // K = prod (1 - iX)/sqrt2 ; K^dag uses +i
  for(int j=0;j<L;j++){ long b=1L<<j; for(long s=0;s<N;s++) if(!(s&b)){ cd a=v[s],d=v[s|b]; v[s]=c*a+m*d; v[s|b]=m*a+c*d; } }
  if(inv) for(long s=0;s<N;s++) v[s]*=conj(ph[s]);
}
long MASK=0; int inX(long s){ return (s&MASK)==0; }
int main(int argc,char**argv){
  L=atoi(argv[1]); h=atof(argv[2]); int t=atoi(argv[3]); N=1L<<L; int fam=argc>4?atoi(argv[4]):0; if(fam==-1){MASK=(1L<<L)-1;} else if(fam==0){for(int j=0;j<L;j+=2) MASK|=1L<<j;} else {srand(fam); int c=0; while(c<L/2){int j=rand()%L; if(!(MASK>>j&1)){MASK|=1L<<j;c++;}}}
  ph=malloc(N*sizeof(cd)); cd *v=malloc(N*sizeof(cd));
  for(long s=0;s<N;s++){ double e=0; for(int j=0;j<L;j++){ int z1=(s>>j&1)?-1:1, z2=(s>>((j+1)%L)&1)?-1:1; e+=M_PI/4*z1*z2+h*z1; } ph[s]=cexp(-I*e); }
  srand(1); for(long s=0;s<N;s++) v[s]=inX(s)? (rand()/(double)RAND_MAX-0.5)+I*(rand()/(double)RAND_MAX-0.5):0;
  double lam=0;
  for(int it=0;it<60;it++){
    double nn=0; for(long s=0;s<N;s++) nn+=creal(v[s]*conj(v[s])); nn=sqrt(nn); for(long s=0;s<N;s++) v[s]/=nn;
    for(int k=0;k<t;k++) applyU(v,0);
    for(long s=0;s<N;s++) if(!inX(s)) v[s]=0;
    for(int k=0;k<t;k++) applyU(v,1);
    for(long s=0;s<N;s++) if(!inX(s)) v[s]=0;
    double m=0; for(long s=0;s<N;s++) m+=creal(v[s]*conj(v[s])); lam=sqrt(m);
  }
  printf("L=%d h=%.4f t=%d sigma=%.4f  -log2(sigma)/L=%.4f  (random-unitary ~ %.4f)\n",L,h,t,sqrt(lam),-log2(sqrt(lam))/L,-log2(2*pow(2,-L/4.0))/L);
  return 0;
}
