// universal-chain search for family b=y, a=A(y^2): R'_v(y) = y^{-1} c0'(y) + sum_n c1[n] sum_{j=1}^{v2(n)} y^{n-2^j}
// c0' = v1bar*(v1 + y v2) + v2bar*(y v1 + (y^2+1) v2) ; c1 = v1bar v2 + v2bar v1 ; vbar(y)=v(1/y)
#include <stdio.h>
#include <string.h>
#define OFF 64
#define SZ 128
static void mul(const int*A,const int*B,int*C){ // laurent, index e+OFF
  for(int i=0;i<SZ;i++)if(A[i])for(int j=0;j<SZ;j++)if(B[j]){int k=i+j-OFF;if(k>=0&&k<SZ)C[k]^=1;}}
int main(int argc,char**argv){int WM=atoi(argv[1]);static long hist[64];
 for(int W=1;W<=WM;W++){long cnt=0;
  for(long bits=1;bits<(1L<<(2*W));bits++){ if(!(bits&3)||!((bits>>(2*(W-1)))&3))continue;
   int v1[SZ]={0},v2[SZ]={0},b1[SZ]={0},b2[SZ]={0};
   for(int c=0;c<W;c++){if(bits>>(2*c)&1){v1[c+OFF]=1;b1[OFF-c]=1;} if(bits>>(2*c+1)&1){v2[c+OFF]=1;b2[OFF-c]=1;}}
   int c1[SZ]={0};mul(b1,v2,c1);mul(b2,v1,c1);
   if(c1[OFF])continue;
   int t1[SZ]={0},t2[SZ]={0},c0[SZ]={0};
   for(int i=0;i<SZ;i++){t1[i]=v1[i];if(i>0)t1[i]^=v2[i-1];}           // v1 + y v2
   for(int i=0;i<SZ;i++){t2[i]=v2[i];if(i>0)t2[i]^=v1[i-1];if(i>1)t2[i]^=v2[i-2];} // y v1 + (y^2+1) v2
   mul(b1,t1,c0);mul(b2,t2,c0);
   int R[SZ]={0};for(int i=1;i<SZ;i++)R[i-1]^=c0[i];
   for(int i=0;i<SZ;i++)if(c1[i]){int n=i-OFF;if(n==0)continue;int m=n<0?-n:n,v=0;while(m%2==0){m/=2;v++;}
     for(int j=1;j<=v;j++){int k=i-(1<<j);if(k>=0)R[k]^=1;}}
   int z=1;for(int i=0;i<SZ;i++)if(R[i]){z=0;break;}
   if(!z){int P[SZ];memcpy(P,R,sizeof P);int o=0;            // divide by (y+1) repeatedly: synthetic division at y=1
     while(1){int s=0;for(int i=0;i<SZ;i++)s^=P[i];if(s)break;int Q[SZ]={0};int acc=0;for(int i=SZ-1;i>0;i--){acc^=P[i];Q[i-1]=acc;}memcpy(P,Q,sizeof P);o++;}
     if(o<64)hist[o]++;}
   if(z){cnt++;if(cnt<=5)printf("  universal chain W=%d bits=%lx\n",W,bits);}
  }
  printf("width %d: universal %ld ord_(y=1) hist:",W,cnt);for(int k=0;k<20;k++)printf(" %ld",hist[k]);printf("\n");memset(hist,0,sizeof hist);fflush(stdout);}
}
