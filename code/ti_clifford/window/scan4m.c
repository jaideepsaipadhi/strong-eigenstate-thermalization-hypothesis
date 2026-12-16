#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define C 4
#define T 512
#define W (2*T*8+256)
#define NW (W/64)
typedef uint64_t u64;
static int ne[C][C],ex[C][C][16];static u64 st[C][NW],tmp[C][NW];static char ct[T+1];
static void addsh(u64*d,u64*s,int e){int ws=e>>6,bs=e&63; if(e<0){ws=-((-e+63)>>6);bs=e-64*ws;}
 for(int w=0;w<NW;w++){int src=w-ws;u64 v=0;if(src>=0&&src<NW)v=s[src]<<bs;if(bs&&src-1>=0&&src-1<NW)v|=s[src-1]>>(64-bs);d[w]^=v;}}
static int getb(u64*a,int i){return (a[i>>6]>>(i&63))&1;}
static int om(int*a,int*b){return (a[0]&b[2])^(a[2]&b[0])^(a[1]&b[3])^(a[3]&b[1]);}
int main(int argc,char**argv){FILE*f=fopen(argv[1],"r");int w=atoi(argv[2]),ns=atoi(argv[3]);unsigned rs=12345;
 char tok[64];while(fscanf(f," %63s",tok)==1){int a,c;char*p=tok;a=strtol(p,&p,10);p++;c=strtol(p,&p,10);p++;
  while(*p){int e=strtol(p,&p,10);ex[a][c][ne[a][c]++]=e;if(*p==',')p++;}}
 int found=0;
 for(int s=0;s<ns;s++){int v[8][C];
  for(int k=0;k<w;k++){int m;do{rs^=rs<<13;rs^=rs>>17;rs^=rs<<5;m=rs%16;}while((k==0||k==w-1)&&m==0);for(int b=0;b<C;b++)v[k][b]=(m>>b)&1;}
  memset(st,0,sizeof st);int O=W/2;for(int k=0;k<w;k++)for(int c=0;c<C;c++)if(v[k][c])st[c][(O+k)>>6]^=1ULL<<((O+k)&63);
  for(int t=1;t<=T;t++){memset(tmp,0,sizeof tmp);for(int a=0;a<C;a++)for(int c=0;c<C;c++)for(int i=0;i<ne[a][c];i++)addsh(tmp[a],st[c],ex[a][c][i]);memcpy(st,tmp,sizeof st);
   int x=0;for(int k=0;k<w;k++){int cur[C];for(int c=0;c<C;c++)cur[c]=getb(st[c],O+k);x^=om(v[k],cur);}ct[t]=x;}
  int ps[]={1,2,4,8,16,32,64,3,6,12,24,48,5,10,20,7,14};for(int i=0;i<17;i++){int p=ps[i],z=1;for(int k=1;k*p<=T;k++)if(ct[k*p]){z=0;break;}
   if(z){found++;printf("chain p=%d:",p);for(int k=0;k<w;k++){int m=0;for(int b=0;b<C;b++)m|=v[k][b]<<b;printf(" %d",m);}printf("\n");break;}}}
 printf("width %d sampled %d chains %d\n",w,ns,found);}
