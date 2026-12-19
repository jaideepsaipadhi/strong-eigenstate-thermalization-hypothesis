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
int main(int argc,char**argv){int ntr=atoi(argv[1]);Dd=atoi(argv[2]);rs=atoi(argv[3]);int maxw=atoi(argv[4]);
 for(int tr=0;tr<ntr;tr++){
  int tot;do{tot=0;for(int l=0;l<Dd;l++){randsp(A[l]);for(int q=0;q<2;q++){sh[l][q]=(int)(rnd()%3)-1;tot+=sh[l][q];}}}while(tot!=0);
  int found=0,pf=0;int v[4][C];
  for(int w=1;w<=maxw&&!found;w++){
   long tot=1;for(int i=0;i<w;i++)tot*=16;
   for(long code=0;code<tot&&!found;code++){long c=code;int okk=1;
    for(int k=0;k<w;k++){int m=c%16;c/=16;for(int b=0;b<C;b++)v[k][b]=(m>>b)&1;}
    int f=0,l=0;for(int b=0;b<C;b++){f|=v[0][b];l|=v[w-1][b];}if(!f||!l)continue;
    orbit(w,v);int p=chain();if(p){found=w;pf=p;}}}
  if(!found){ // dump M
   int O=W/2;printf("M");for(int c=0;c<C;c++){int v1[1][C];for(int b=0;b<C;b++)v1[0][b]=(b==c);memset(st,0,sizeof st);st[c][O>>6]^=1ULL<<(O&63);
   for(int l=0;l<Dd;l++){for(int a=0;a<C;a++){memset(tmp[a],0,sizeof tmp[a]);for(int b=0;b<C;b++)if(A[l][a][b])for(int w=0;w<NW;w++)tmp[a][w]^=st[b][w];}memcpy(st,tmp,sizeof st);for(int q=0;q<2;q++){shiftb(st[q],sh[l][q]);shiftb(st[2+q],sh[l][q]);}}
   for(int a=0;a<C;a++){printf(" %d:%d:",a,c);for(int i=O-40;i<=O+40;i++)if(getb(st[a],i))printf("%d,",i-O);}}printf("\n");}
  printf("depth %d trial %d: min chain width %s%d (p=%d)\n",Dd,tr,found?"":">",found?found:maxw,pf);fflush(stdout);}}
