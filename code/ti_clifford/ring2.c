#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define C 6
static int A[C][C],B[C][C],D[C][C],s1[3],s2[3];
static void rd(FILE*f,int M[C][C]){char b[64];fscanf(f," %63s",b);int k=0;for(int i=0;i<C;i++){for(int j=0;j<C;j++)M[i][j]=b[k++]-'0';k++;}}
static int L;static unsigned char v[4096][C],w[4096][C];
static void lay(int M[C][C]){for(int j=0;j<L;j++){unsigned char t[C];for(int a=0;a<C;a++){int s=0;for(int b=0;b<C;b++)s^=M[a][b]&v[j][b];t[a]=s;}memcpy(v[j],t,C);}}
static void shf(int*s){memcpy(w,v,sizeof(v[0])*L);for(int j=0;j<L;j++)for(int q=0;q<3;q++){int src=((j-s[q])%L+L)%L;v[j][2*q]=w[src][2*q];v[j][2*q+1]=w[src][2*q+1];}}
static void step(){lay(A);shf(s1);lay(B);shf(s2);lay(D);}
int main(int argc,char**argv){FILE*f=fopen("cand.txt","r");rd(f,A);rd(f,B);rd(f,D);for(int i=0;i<3;i++)fscanf(f,"%d",&s1[i]);for(int i=0;i<3;i++)fscanf(f,"%d",&s2[i]);
 for(int k=3;k<=9;k++){L=1<<k;int m=atoi(argv[1]);unsigned char v0[C];for(int c=0;c<C;c++)v0[c]=(m>>c)&1;
  memset(v,0,sizeof v);memcpy(v[0],v0,C);static char ct[1<<16];int N=0;
  for(int t=1;t<(1<<16);t++){step();int s=0;for(int q=0;q<3;q++)s^=(v0[2*q]&v[0][2*q+1])^(v0[2*q+1]&v[0][2*q]);ct[t]=s;
   int back=1;for(int j=0;j<L&&back;j++)for(int c=0;c<C;c++)if(v[j][c]!=(j==0?v0[c]:0)){back=0;break;}if(back){N=t;break;}}
  {char fn[64];sprintf(fn,"ct_%d_%d.txt",m,L);FILE*o=fopen(fn,"w");for(int t=0;t<N;t++)fputc(t?'0'+ct[t]:'0',o);fclose(o);}
  // greedy clique on Z_N
  int best=0;for(int s0=1;s0<N;s0++){int cl[512],n=1;cl[0]=0;for(int t=s0;t<N&&n<512;t++){int ok=1;for(int i=0;i<n;i++)if(!ct[t-cl[i]]){ok=0;break;}if(ok)cl[n++]=t;}if(n>best)best=n;}
  int ones=0;for(int t=1;t<N;t++)ones+=ct[t];
  printf("L=%4d period N=%5d (N/L=%.2f) anticomm frac %.3f  greedy clique %d  ->  ||avg||<=sqrt2/sqrt(clique)=%.3f\n",L,N,(double)N/L,(double)ones/(N-1),best,1.41421/ __builtin_sqrt(best));}}
