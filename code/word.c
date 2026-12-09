// Fast A_T apply via Horner (3T U-applications) and 3-vector Lanczos (no reorth). OP: 0 = Z_c ; 1 = Z_c X_{c+1}
#include <stdio.h>
#include <stdlib.h>
#include <complex.h>
#include <math.h>
#include <string.h>
typedef float complex cf; int M; long N; double h; cf *ph; int c0,T,OP;
void applyU(cf *v,int inv){ long s; if(!inv) for(s=0;s<N;s++) v[s]*=ph[s]; float c=1/sqrtf(2); cf m=inv? I*c:-I*c;
  for(int j=0;j<M;j++){ long b=1L<<j; for(s=0;s<N;s++) if(!(s&b)){ cf a=v[s],d=v[s|b]; v[s]=c*a+m*d; v[s|b]=m*a+c*d; } }
  if(inv) for(s=0;s<N;s++) v[s]*=conjf(ph[s]); }
void applyO(cf *in, cf *out){ long s; if(OP==0){ for(s=0;s<N;s++) out[s]=(s>>c0&1)?-in[s]:in[s]; }
  else { long b=1L<<(c0+1); for(s=0;s<N;s++){ cf x=in[s^b]; out[s]=(s>>c0&1)?-x:x; } } }
cf *u,*R,*tmp;
void applyA(cf *v, cf *out){ memcpy(u,v,N*sizeof(cf)); for(int k=0;k<T-1;k++) applyU(u,0);
  applyO(u,R); for(int t=T-2;t>=0;t--){ applyU(u,1); applyU(R,1); applyO(u,tmp); for(long s=0;s<N;s++) R[s]+=tmp[s]; }
  for(long s=0;s<N;s++) out[s]=R[s]/T; }

void applyZt(cf *in, cf *out, int d){ memcpy(out,in,N*sizeof(cf)); for(int k=0;k<d;k++) applyU(out,0); applyO(out,tmp); memcpy(out,tmp,N*sizeof(cf)); for(int k=0;k<d;k++) applyU(out,1); }

int main(int argc,char**argv){ h=atof(argv[1]); int S=atoi(argv[2]); int W=argc-3; int ts[32]; int mx=0; for(int i=0;i<W;i++){ts[i]=atoi(argv[3+i]); if(ts[i]>mx)mx=ts[i];}
  OP=0; M=2*mx+5; N=1L<<M; c0=M/2;
  ph=malloc(N*sizeof(cf)); u=malloc(N*sizeof(cf)); R=malloc(N*sizeof(cf)); tmp=malloc(N*sizeof(cf));
  cf *v=malloc(N*sizeof(cf)),*a=malloc(N*sizeof(cf)),*b=malloc(N*sizeof(cf));
  for(long s=0;s<N;s++){ double e=0; for(int j=0;j<M;j++){ int z1=(s>>j&1)?-1:1; e+=h*z1; if(j<M-1){int z2=(s>>(j+1)&1)?-1:1; e+=M_PI/4*z1*z2;} } ph[s]=cexpf(-I*e);}
  srand(4); double F=0;
  for(int r=0;r<S;r++){ double nn=0; for(long s=0;s<N;s++){ v[s]=(rand()/(float)RAND_MAX-.5f)+I*(rand()/(float)RAND_MAX-.5f); nn+=crealf(v[s]*conjf(v[s]));} nn=sqrt(nn); for(long s=0;s<N;s++) v[s]/=nn;
    memcpy(a,v,N*sizeof(cf)); for(int i=W-1;i>=0;i--){ applyZt(a,b,ts[i]); memcpy(a,b,N*sizeof(cf)); }
    double x=0; for(long s=0;s<N;s++) x+=crealf(conjf(v[s])*a[s]); F+=x; }
  printf("%.4f\n",F/S); }
