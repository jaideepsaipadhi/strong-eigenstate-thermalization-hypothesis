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


#define NK 63
int xm[NK],zm[NK],ny[NK]; double d[40][NK]; cf *W[40],*acc,*Q[64];
void applyP(int k,cf*in,cf*out){ cf ph0=cpowf(I,ny[k]); for(long s=0;s<N;s++){ int sg=__builtin_popcountl(s&((long)zm[k]<<(c0-1)))&1; out[s^((long)xm[k]<<(c0-1))]=(sg?-ph0:ph0)*in[s]; } }
void Mv(cf*v,cf*out){ memcpy(W[0],v,N*sizeof(cf)); for(int t=1;t<=T;t++){ memcpy(W[t],W[t-1],N*sizeof(cf)); applyU(W[t],0);}
  memset(out,0,N*sizeof(cf));
  for(int t=T;t>=0;t--){ if(t<T) applyU(out,1);
    for(int k=0;k<NK;k++){ double c=d[t][k]; if(c==0) continue; applyP(k,W[t],acc); for(long s=0;s<N;s++) out[s]+=c*acc[s]; } } }
double dotr(cf*a,cf*b){ double r=0; for(long s=0;s<N;s++) r+=crealf(conjf(a[s])*b[s]); return r; }
int NR=8; double rvals[16]; cf *RZ[16];
double lanczos(cf*v0,int K,cf*ritz){ double al[64],be[64]; double nn=sqrt(dotr(v0,v0)); for(long s=0;s<N;s++) Q[0][s]=v0[s]/nn;
  int k; for(k=0;k<K;k++){ Mv(Q[k],Q[k+1]); al[k]=dotr(Q[k],Q[k+1]);
    for(int j=0;j<=k;j++){ cf c=0; for(long s=0;s<N;s++) c+=conjf(Q[j][s])*Q[k+1][s]; for(long s=0;s<N;s++) Q[k+1][s]-=c*Q[j][s]; }
    be[k]=sqrt(dotr(Q[k+1],Q[k+1])); if(be[k]<1e-9){k++;break;} for(long s=0;s<N;s++) Q[k+1][s]/=be[k]; }
  int m=k; // tridiagonal eig via power-shift: use Jacobi on small dense
  double A[64][64]={0},V[64][64]={0}; for(int i=0;i<m;i++){A[i][i]=al[i]; if(i<m-1){A[i][i+1]=A[i+1][i]=be[i];} V[i][i]=1;}
  for(int sw=0;sw<100;sw++){ double off=0; for(int p=0;p<m;p++) for(int q=p+1;q<m;q++){ if(fabs(A[p][q])<1e-14) continue; off+=fabs(A[p][q]);
     double th=(A[q][q]-A[p][p])/(2*A[p][q]); double t=(th>=0?1:-1)/(fabs(th)+sqrt(th*th+1)); double c=1/sqrt(t*t+1),sn=t*c;
     for(int r=0;r<m;r++){ double a=A[r][p],b=A[r][q]; A[r][p]=c*a-sn*b; A[r][q]=sn*a+c*b; }
     for(int r=0;r<m;r++){ double a=A[p][r],b=A[q][r]; A[p][r]=c*a-sn*b; A[q][r]=sn*a+c*b; }
     for(int r=0;r<m;r++){ double a=V[r][p],b=V[r][q]; V[r][p]=c*a-sn*b; V[r][q]=sn*a+c*b; } } if(off<1e-12) break; }
  int used[64]={0}; for(int r=0;r<NR&&r<m;r++){ int bi=-1; for(int i=0;i<m;i++) if(!used[i]&&(bi<0||A[i][i]>A[bi][bi])) bi=i; used[bi]=1; rvals[r]=A[bi][bi];
    for(long s=0;s<N;s++){ cf q=0; for(int i=0;i<m;i++) q+=V[i][bi]*Q[i][s]; RZ[r][s]=q; } }
  memcpy(ritz,RZ[0],N*sizeof(cf)); return rvals[0]; }

double YS; int main(int argc,char**argv){ YS=atof(argv[4]); T=atoi(argv[1]); h=atof(argv[2]); int IT=atoi(argv[3]); OP=0; M=2*T+3; N=1L<<M; c0=T+1;
  ph=malloc(N*sizeof(cf)); u=malloc(N*sizeof(cf)); R=malloc(N*sizeof(cf)); tmp=malloc(N*sizeof(cf)); acc=malloc(N*sizeof(cf));
  for(int i=0;i<=T;i++) W[i]=malloc(N*sizeof(cf)); for(int i=0;i<42;i++) Q[i]=malloc(N*sizeof(cf)); for(int i=0;i<16;i++) RZ[i]=malloc(N*sizeof(cf));
  cf *v=malloc(N*sizeof(cf)),*rz=malloc(N*sizeof(cf));
  for(long s=0;s<N;s++){ double e=0; for(int j=0;j<M;j++){ int z1=(s>>j&1)?-1:1; e+=h*z1; if(j<M-1){int z2=(s>>(j+1)&1)?-1:1; e+=M_PI/4*z1*z2;} } ph[s]=cexpf(-I*e);}
  int kz=-1; for(int k=0;k<NK;k++){ int code=k+1; xm[k]=zm[k]=ny[k]=0; for(int j=0;j<3;j++){ int p=(code>>(2*j))&3; /*1=X 2=Y 3=Z*/ if(p==1||p==2) xm[k]|=1<<j; if(p==2||p==3) zm[k]|=1<<j; if(p==2) ny[k]++; } if(xm[k]==0&&zm[k]==2) kz=k; }
  // initialise with the closed-form w=0 certificate: Z + a(tau(Y+Z) - (Y+Z))
  int ky=-1; for(int k=0;k<NK;k++) if(xm[k]==2&&zm[k]==2) ky=k;
  memset(d,0,sizeof d); d[0][kz]=1;
  srand(3); for(long s=0;s<N;s++) v[s]=(rand()/(float)RAND_MAX-.5f)+I*(rand()/(float)RAND_MAX-.5f);
  double lam=lanczos(v,40,rz),best=lam; printf("T=%d support %d start %.4f\n",T,M,lam); fflush(stdout);
  double beta=40, eta=0.2, bd[40][NK]; memcpy(bd,d,sizeof d);
  for(int it=0;it<IT;it++){ static double g[40][NK]; double wsum=0,wr[16];
    for(int r=0;r<NR;r++){ wr[r]=exp(beta*(rvals[r]-rvals[0])); wsum+=wr[r]; }
    memset(g,0,sizeof g);
    for(int r=0;r<NR;r++){ if(wr[r]/wsum<1e-4) continue; memcpy(W[0],RZ[r],N*sizeof(cf)); for(int t=1;t<=T;t++){ memcpy(W[t],W[t-1],N*sizeof(cf)); applyU(W[t],0);}
      for(int t=0;t<=T;t++) for(int k=0;k<NK;k++){ applyP(k,W[t],acc); g[t][k]+=wr[r]/wsum*dotr(W[t],acc); } }
    double gn=0; for(int k=0;k<NK;k++){ double m=0; for(int t=0;t<=T;t++) m+=g[t][k]; m/=(T+1); for(int t=0;t<=T;t++){ g[t][k]-=m; gn+=g[t][k]*g[t][k]; } }
    gn=sqrt(gn)+1e-12;
    for(int t=0;t<=T;t++) for(int k=0;k<NK;k++) d[t][k]=bd[t][k]-eta*g[t][k]/gn;
    memcpy(v,rz,N*sizeof(cf)); lam=lanczos(v,40,rz);
    if(lam<best-1e-6){best=lam; memcpy(bd,d,sizeof d); eta*=1.3;} else { memcpy(d,bd,sizeof d); eta*=0.5; memcpy(v,RZ[0],N*sizeof(cf)); lam=lanczos(v,40,rz); }
    if(it%10==9){ printf("  it %d best %.4f eta %.3g\n",it+1,best,eta); fflush(stdout);} if(eta<2e-4) break; }
  printf("T=%d support %d: certified-ansatz bound %.4f\n",T,M,best); }
