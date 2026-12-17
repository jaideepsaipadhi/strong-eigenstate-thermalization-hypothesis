// universal-chain search for family b=y, a=A(y^2): R'_v(y) = y^{-1} c0'(y) + sum_n c1[n] sum_{j=1}^{v2(n)} y^{n-2^j}
// c0' = v1bar*(v1 + y v2) + v2bar*(y v1 + (y^2+1) v2) ; c1 = v1bar v2 + v2bar v1 ; vbar(y)=v(1/y)
#include <stdio.h>
#include <string.h>
#define OFF 64
#define SZ 128
static void mul(const int*A,const int*B,int*C){ // laurent, index e+OFF
  for(int i=0;i<SZ;i++)if(A[i])for(int j=0;j<SZ;j++)if(B[j]){int k=i+j-OFF;if(k>=0&&k<SZ)C[k]^=1;}}
int main(int argc,char**argv){int WM=atoi(argv[1]);long codd,csym,cboth;
 for(int W=1;W<=WM;W++){long cnt=0;codd=csym=cboth=0;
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
   int zo=1;for(int i=0;i<SZ;i++)if(R[i]&&((i-OFF)&1)){zo=0;break;}
   int zs=1;for(int i=1;i<SZ-1;i++){int j=2*OFF-i;if(j>=0&&j<SZ&&(R[i]^R[j])){zs=0;break;}}
   if(zo&&zs){int hi=-999;for(int i=0;i<SZ;i++)if(R[i])hi=i-OFF;
     int t1=-1,b1=99,t2=-1,b2=99;for(int c=0;c<W;c++){if(bits>>(2*c)&1){if(c>t1)t1=c;if(c<b1)b1=c;}if(bits>>(2*c+1)&1){if(c>t2)t2=c;if(c<b2)b2=c;}}
     int s1=t1>=0?t1-b1:-1,s2=t2>=0?t2-b2:-1;int m=-999;for(int i=0;i<SZ;i++)if(c1[i])m=i-OFF;
     int n1=0,n2=0;for(int c=0;c<W;c++){n1+=bits>>(2*c)&1;n2+=bits>>(2*c+1)&1;}
     printf("P W=%d top=%d s1=%d s2=%d m=%d |v1|=%d |v2|=%d\n",W,hi,s1,s2,m,n1,n2);}
   if(zo)codd++; if(zs)csym++; if(zo&&zs)cboth++;
   if(z){cnt++;if(cnt<=5)printf("  universal chain W=%d bits=%lx\n",W,bits);}
  }
  printf("width %d: universal %ld | odd-part=0 %ld | symmetrised(I1)=0 %ld | both %ld\n",W,cnt,codd,csym,cboth);fflush(stdout);}
}
