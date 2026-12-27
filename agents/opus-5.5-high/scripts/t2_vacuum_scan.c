// input: dim nf nr nm ; base vector (fields nf), dir vectors...; same for roots. classes mod 3.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef unsigned __int128 u;
typedef struct{u a,b;}t3; // value: 0=(0,0),1=(1,0),2=(0,1)
static inline t3 add(t3 x,t3 y){ // GF(3) bitsliced
  u t=(x.a|y.b)^(x.b|y.a); // use known formula
  t3 r; u x0=x.a,x1=x.b,y0=y.a,y1=y.b;
  r.a=(x0&~(y0|y1))|(y0&~(x0|x1))|(x1&y1);
  r.b=(x1&~(y0|y1))|(y1&~(x0|x1))|(x0&y0); (void)t; return r;}
static inline int pc(u x){return __builtin_popcountll((uint64_t)x)+__builtin_popcountll((uint64_t)(x>>64));}
int main(int c,char**v){int D,nf,nr;FILE*f=fopen(v[1],"r");int smin=atoi(v[2]);int marg=atoi(v[3]);
 if(fscanf(f,"%d %d %d",&D,&nf,&nr)!=3)return 1; t3 F[64],R[64];
 for(int i=0;i<=D;i++){F[i]=(t3){0,0};R[i]=(t3){0,0};
  for(int j=0;j<nf+nr;j++){int x;if(fscanf(f,"%d",&x)!=1)return 1;t3*T=j<nf?&F[i]:&R[i];int k=j<nf?j:j-nf;if(x==1)T->a|=(u)1<<k;if(x==2)T->b|=(u)1<<k;}}
 u all=(((u)1)<<nf)-1, ar=(((u)1)<<nr)-1; if(nr==0)ar=0;
 int dg[64]={0}; t3 cf=F[D],cr=R[D]; // row D = base
 static long hist[200][200]; 
 // recursion by counter
 t3 sf[64],sr[64]; sf[D]=cf;sr[D]=cr; for(int i=D-1;i>=0;i--){sf[i]=sf[i+1];sr[i]=sr[i+1];}
 while(1){ // innermost digit 0
   t3 xf=sf[0],xr=sr[0];
   int n1=pc(xf.a),n2=pc(xf.b),n0=nf-n1-n2,r1=pc(xr.a),r2=pc(xr.b),r0=nr-r1-r2;
   if(n0>=smin){int nF=n1-r1,nD=n0-D-r0; if(nD>=0&&nF<=marg){hist[nD][nF<0?199:nF]++;
      if(c>4){for(int i=0;i<D;i++)printf("%d",dg[i]);printf(" %d %d %d %d %d %d\n",n0,n1,n2,r0,r1,r2);}}}
   int i=0; while(i<D){ dg[i]++; if(dg[i]<3){sf[i]=add(sf[i],F[i]);sr[i]=add(sr[i],R[i]);break;} dg[i]=0; i++;}
   if(i==D)break; for(int j=i-1;j>=0;j--){sf[j]=sf[i];sr[j]=sr[i];}
 }
 for(int a=0;a<200;a++)for(int b=0;b<200;b++)if(hist[a][b])fprintf(stderr,"nD %d nF %d : %ld\n",a,b==199?-1:b,hist[a][b]);
}
