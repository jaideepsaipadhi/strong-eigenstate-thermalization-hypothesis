// Scan TI Clifford QCAs, q=2 qubits/cell: M = B * Shift * A. Components: x0,z0,x1,z1.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#ifndef Q
#define Q 2
#endif
#define C (2*Q)
#define T 1024
#define W (4*T+256)
#define NW (W/64)
typedef uint64_t u64;
static u64 st[C][NW], tmp[C][NW];
static int A[C][C],B[C][C],D[C][C],sh[Q],sh2[Q];
static unsigned rs=12345; static unsigned rnd(){rs^=rs<<13;rs^=rs>>17;rs^=rs<<5;return rs;}
static int om(int*a,int*b){int s=0;for(int i=0;i<Q;i++)s^=(a[2*i]&b[2*i+1])^(a[2*i+1]&b[2*i]);return s;}
static void randsp(int M[C][C]){ // product of random transvections
 for(int i=0;i<C;i++)for(int j=0;j<C;j++)M[i][j]=(i==j);
 for(int k=0;k<40;k++){int h[C];do{for(int i=0;i<C;i++)h[i]=rnd()&1;}while(0);
  for(int j=0;j<C;j++){int col[C];for(int i=0;i<C;i++)col[i]=M[i][j];int w=om(h,col);if(w)for(int i=0;i<C;i++)M[i][j]^=h[i];}}
}
static void apply(int M[C][C]){for(int a=0;a<C;a++){memset(tmp[a],0,sizeof tmp[a]);for(int b=0;b<C;b++)if(M[a][b])for(int w=0;w<NW;w++)tmp[a][w]^=st[b][w];}memcpy(st,tmp,sizeof st);}
static void shift1(u64*a,int s){ // shift bits by s in {-2..2}
 while(s>0){for(int w=NW-1;w>0;w--)a[w]=(a[w]<<1)|(a[w-1]>>63);a[0]<<=1;s--;}
 while(s<0){for(int w=0;w<NW-1;w++)a[w]=(a[w]>>1)|(a[w+1]<<63);a[NW-1]>>=1;s++;}}
static int getb(u64*a,int i){return (a[i>>6]>>(i&63))&1;}
static void setb(u64*a,int i){a[i>>6]^=1ULL<<(i&63);}
// v: up to 3 cells, cells 0,a1,a2 ; vec[k][C]
static char ct[T+1];
static void orbit(int ncell,int*pos,int vec[][C]){
 memset(st,0,sizeof st);int O=W/2;
 for(int k=0;k<ncell;k++)for(int c=0;c<C;c++)if(vec[k][c])setb(st[c],O+pos[k]);
 for(int t=1;t<=T;t++){apply(A);for(int i=0;i<Q;i++){shift1(st[2*i],sh[i]);shift1(st[2*i+1],sh[i]);}apply(B);for(int i=0;i<Q;i++){shift1(st[2*i],sh2[i]);shift1(st[2*i+1],sh2[i]);}apply(D);
  int s=0;for(int k=0;k<ncell;k++){int cur[C];for(int c=0;c<C;c++)cur[c]=getb(st[c],O+pos[k]);s^=om(vec[k],cur);}ct[t]=s;}
}
static int wall(){for(int d=1;d<=24;d++){int z=1;for(int k=1;k*d<=T;k++)if(ct[k*d]){z=0;break;}if(z)return d;}return 0;}
static int clique(){ // greedy over several starts: build t_1=0 < ... with all diffs in S
 int best=0; for(int st0=1;st0<=60;st0++){int cl[64],n=1;cl[0]=0;
  for(int t=st0;t<=T&&n<64;t++){int ok=1;for(int i=0;i<n;i++)if(!ct[t-cl[i]]){ok=0;break;}if(ok)cl[n++]=t;}
  if(n>best)best=n;}return best;}
int main_scan(int argc,char**argv){int ntry=atoi(argv[1]);rs=atoi(argv[2]);
 for(int tr=0;tr<ntry;tr++){randsp(A);randsp(B);randsp(D);for(int i=0;i<Q;i++){sh[i]=(int)(rnd()%3)-1;sh2[i]=(int)(rnd()%3)-1;}
  int minc=999,badw=0;int vec[2][C],pos[2];
  // single-cell and two-cell Paulis
  for(int a=0;a<=2&&!badw;a++)for(int m1=1;m1<(1<<C)&&!badw;m1++)for(int m2=(a?1:0);m2<(a?(1<<C):1)&&!badw;m2++){
    int nc=a?2:1;pos[0]=0;pos[1]=a;for(int c=0;c<C;c++){vec[0][c]=(m1>>c)&1;vec[1][c]=(m2>>c)&1;}
    orbit(nc,pos,vec);int w=wall();if(w){badw=w;printf("W a=%d d=%d\n",a,w);break;}int cq=clique();if(cq<minc)minc=cq;}
  if(!badw){printf("try %d minclique %d A=",tr,minc);for(int i=0;i<C;i++)for(int j=0;j<C;j++)printf("%d",A[i][j]);printf(" B=");for(int i=0;i<C;i++)for(int j=0;j<C;j++)printf("%d",B[i][j]);printf(" sh=%d,%d\n",sh[0],sh[1]);fflush(stdout);}
  if(!badw){printf("try %d minclique %d A=",tr,minc);for(int i=0;i<C;i++)for(int j=0;j<C;j++)printf("%d",A[i][j]);printf(" B=");for(int i=0;i<C;i++)for(int j=0;j<C;j++)printf("%d",B[i][j]);printf(" sh=%d,%d\n",sh[0],sh[1]);fflush(stdout);}
 }}

#include <math.h>
static int greedy_indep(int TT){ // independent set in Cayley graph on [0,TT): greedy smallest-first
 static int in[1<<16];int n=0;for(int t=0;t<TT;t++){int ok=1;for(int i=0;i<n;i++)if(ct[t-in[i]]){ok=0;break;}if(ok)in[n++]=t;}return n;}
static int clq(int TT){int best=0;for(int s0=1;s0<=200&&s0<TT;s0++){int cl[200],n=1;cl[0]=0;
  for(int t=s0;t<TT&&n<200;t++){int ok=1;for(int i=0;i<n;i++)if(!ct[t-cl[i]]){ok=0;break;}if(ok)cl[n++]=t;}if(n>best)best=n;}return best;}
int main_ana(int argc,char**argv){int seed=atoi(argv[1]),want=atoi(argv[2]);rs=seed;
 for(int tr=0;tr<=want;tr++){randsp(A);randsp(B);randsp(D);for(int i=0;i<Q;i++){sh[i]=(int)(rnd()%3)-1;sh2[i]=(int)(rnd()%3)-1;}}
 printf("sh=");for(int i=0;i<Q;i++)printf("%d,",sh[i]);printf(" sh2=");for(int i=0;i<Q;i++)printf("%d,",sh2[i]);printf("\n");
 int vec[2][C],pos[2];double worst[4]={0};int minc[4]={999,999,999,999};int Ts[4]={T/8,T/4,T/2,T};
 for(int a=0;a<=atoi(argv[3]);a++)for(int m1=1;m1<(1<<C);m1++)for(int m2=(a?1:0);m2<(a?(1<<C):1);m2++){
  pos[0]=0;pos[1]=a;for(int c=0;c<C;c++){vec[0][c]=(m1>>c)&1;vec[1][c]=(m2>>c)&1;}
  orbit(a?2:1,pos,vec);
  for(int k=0;k<4;k++){double r=(double)greedy_indep(Ts[k])/Ts[k];if(r>worst[k])worst[k]=r;int c=clq(Ts[k]);if(c<minc[k])minc[k]=c;}}
 for(int k=0;k<4;k++)printf("T=%d  max greedy-indep density %.4f   min greedy clique %d\n",Ts[k],worst[k],minc[k]);}

static int wall64(int TT){for(int d=1;d<=64;d++){int z=1;for(int k=1;k*d<TT;k++)if(ct[k*d]){z=0;break;}if(z)return d;}return 0;}
int main(int argc,char**argv){rs=33;for(int tr=0;tr<=34;tr++){randsp(A);randsp(B);randsp(D);for(int i=0;i<Q;i++){sh[i]=(int)(rnd()%3)-1;sh2[i]=(int)(rnd()%3)-1;}}
 int vec[3][C],pos[3];long n=0,bad=0;unsigned r2=99;
 for(int a=1;a<=6;a++)for(int m1=1;m1<64;m1++)for(int m2=1;m2<64;m2++){pos[0]=0;pos[1]=a;for(int c=0;c<C;c++){vec[0][c]=(m1>>c)&1;vec[1][c]=(m2>>c)&1;}
  orbit(2,pos,vec);n++;int w=wall64(T);if(w){bad++;printf("WALL a=%d m1=%d m2=%d d=%d\n",a,m1,m2,w);}}
 for(int k=0;k<4000;k++){r2=r2*1103515245+12345;int a=1+(r2>>8)%5;r2=r2*1103515245+12345;int b=a+1+(r2>>8)%5;
  pos[0]=0;pos[1]=a;pos[2]=b;for(int j=0;j<3;j++){r2=r2*1103515245+12345;int m=1+(r2>>9)%63;for(int c=0;c<C;c++)vec[j][c]=(m>>c)&1;}
  orbit(3,pos,vec);n++;int w=wall64(T);if(w){bad++;printf("WALL3 d=%d\n",w);}}
 printf("tested %ld Paulis, walls %ld\n",n,bad);}
