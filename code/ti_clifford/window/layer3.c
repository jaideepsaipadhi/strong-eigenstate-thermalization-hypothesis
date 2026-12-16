// Random TI Clifford QCA, q=2 qubits/cell, depth D layers (onsite symplectic 4x4 + per-qubit shift in {-1,0,1}).
// For each circuit: smallest cell-width w (<=4) at which some Pauli string has a chain step p in {2^e, 3*2^e} (c(pk)=0, pk<=T).
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define C 4
#define T 1024
#define W (2*T*3+256)
#define NW (W/64)
typedef uint64_t u64;
static int A[16][C][C],sh[16][2],Dd;
static u64 st[C][NW],tmp[C][NW];static char ct[T+1];
static unsigned rs;static unsigned rnd(){rs^=rs<<13;rs^=rs>>17;rs^=rs<<5;return rs;}
static int om(int*a,int*b){return (a[0]&b[2])^(a[2]&b[0])^(a[1]&b[3])^(a[3]&b[1]);} // order x0,x1,z0,z1
static void randsp(int M[C][C]){for(int i=0;i<C;i++)for(int j=0;j<C;j++)M[i][j]=(i==j);
 for(int k=0;k<30;k++){int h[C];do{for(int i=0;i<C;i++)h[i]=rnd()&1;}while(!(h[0]|h[1]|h[2]|h[3]));
  for(int j=0;j<C;j++){int col[C];for(int i=0;i<C;i++)col[i]=M[i][j];if(om(h,col))for(int i=0;i<C;i++)M[i][j]^=h[i];}}}
static void shiftb(u64*a,int s){while(s>0){for(int w=NW-1;w>0;w--)a[w]=(a[w]<<1)|(a[w-1]>>63);a[0]<<=1;s--;}
 while(s<0){for(int w=0;w<NW-1;w++)a[w]=(a[w]>>1)|(a[w+1]<<63);a[NW-1]>>=1;s++;}}
static int getb(u64*a,int i){return (a[i>>6]>>(i&63))&1;}
static void orbit(int n,int v[][C]){memset(st,0,sizeof st);int O=W/2;
 for(int k=0;k<n;k++)for(int c=0;c<C;c++)if(v[k][c])st[c][(O+k)>>6]^=1ULL<<((O+k)&63);
 for(int t=1;t<=T;t++){
  for(int l=0;l<Dd;l++){
   for(int a=0;a<C;a++){memset(tmp[a],0,sizeof tmp[a]);for(int b=0;b<C;b++)if(A[l][a][b])for(int w=0;w<NW;w++)tmp[a][w]^=st[b][w];}
   memcpy(st,tmp,sizeof st);
   for(int q=0;q<2;q++){shiftb(st[q],sh[l][q]);shiftb(st[2+q],sh[l][q]);}}
  int s=0;for(int k=0;k<n;k++){int cur[C];for(int c=0;c<C;c++)cur[c]=getb(st[c],O+k);s^=om(v[k],cur);}ct[t]=s;}}
static int chain(){int ps[]={1,2,4,8,16,32,3,6,12,24,48,5,10,20,40,7,14,28};for(int i=0;i<18;i++){int p=ps[i],z=1;for(int k=1;k*p<=T;k++)if(ct[k*p]){z=0;break;}if(z)return p;}return 0;}
static int SP[720][C][C];static int nsp=0;
static void enum_sp(){for(int m=0;m<65536;m++){int M[C][C];for(int i=0;i<C;i++)for(int j=0;j<C;j++)M[i][j]=(m>>(4*i+j))&1;
 int ok=1;for(int i=0;i<C&&ok;i++)for(int j=0;j<C&&ok;j++){int ci[C],cj[C];for(int k=0;k<C;k++){ci[k]=M[k][i];cj[k]=M[k][j];}
  int Jij=((i==0&&j==2)||(i==2&&j==0)||(i==1&&j==3)||(i==3&&j==1));if(om(ci,cj)!=Jij)ok=0;}
 if(ok)memcpy(SP[nsp++],M,sizeof M);}}
int main(int argc,char**argv){int npre=atoi(argv[1]);Dd=atoi(argv[2]);rs=atoi(argv[3]);enum_sp();fprintf(stderr,"Sp(4,2)=%d\n",nsp);
 int vs[3]={1,5,15};
 for(int pr=0;pr<npre;pr++){int tt;
  do{tt=0;for(int l=0;l<Dd-1;l++){randsp(A[l]);for(int q=0;q<2;q++){sh[l][q]=(int)(rnd()%3)-1;tt+=sh[l][q];}}}while(tt<-2||tt>2);
  // last layer shifts to balance total to 0
  int need=-tt;sh[Dd-1][0]=need>1?1:(need<-1?-1:need);sh[Dd-1][1]=need-sh[Dd-1][0];
  // prefix-only chain status (depth Dd-1 circuit, not zero-drift necessarily)
  int hist[16]={0};
  for(int g=0;g<nsp;g++){memcpy(A[Dd-1],SP[g],sizeof SP[g]);int cnt=0;
   for(int m=1;m<16;m++){int v[1][C];for(int b2=0;b2<C;b2++)v[0][b2]=(m>>b2)&1;orbit(1,v);if(chain())cnt++;}
   hist[cnt]++;
   { int O=W/2;printf("G %d ",cnt);for(int c=0;c<C;c++){memset(st,0,sizeof st);st[c][O>>6]^=1ULL<<(O&63);
     for(int l=0;l<Dd;l++){for(int a=0;a<C;a++){memset(tmp[a],0,sizeof tmp[a]);for(int b=0;b<C;b++)if(A[l][a][b])for(int w=0;w<NW;w++)tmp[a][w]^=st[b][w];}memcpy(st,tmp,sizeof st);for(int q=0;q<2;q++){shiftb(st[q],sh[l][q]);shiftb(st[2+q],sh[l][q]);}}
     for(int a=0;a<C;a++){printf("%d:%d:",a,c);for(int i=O-40;i<=O+40;i++)if(getb(st[a],i))printf("%d,",i-O);printf(" ");}}printf("\n");}}
  printf("prefix %d: #gates by number of chained single-cell strings (0..15):",pr);for(int i=0;i<16;i++)printf(" %d",hist[i]);  printf("\n");fflush(stdout);}}
