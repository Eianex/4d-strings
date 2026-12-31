// core-ratio62 (see core_ratio62.py): integral of a sum of pieces over n points, averaged over sheets, scale-free tree sampler.
// g++ -O3 -ffast-math -march=native -fno-finite-math-only -fno-associative-math -fno-math-errno -fopenmp-simd -o cr62 core_ratio62.cpp
// cr62 TABLE STATE train|run SECONDS SEED [ORDERS]  |  cr62 test
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <random>
#include <chrono>
#include <algorithm>
#include <cstring>
using namespace std; typedef double R; typedef vector<R> V;

#include <cstdint>
// exp(x) cos(u), written so that the compiler can vectorise it
static inline R expcos(R x,R u){ x=x<-690?-690:(x>690?690:x); R k=floor(x*1.4426950408889634+.5),r=(x-k*6.93147180369123816490e-01)-k*1.90821492927058770002e-10; R e=1./479001600; e=e*r+1./39916800;e=e*r+1./3628800;e=e*r+1./362880;e=e*r+1./40320;e=e*r+1./5040;e=e*r+1./720;e=e*r+1./120;e=e*r+1./24;e=e*r+1./6;e=e*r+.5;e=e*r+1;e=e*r+1;
  int64_t b=((int64_t)k+1023)<<52; R sc; memcpy(&sc,&b,8); R q=floor(u*0.31830988618379067+.5),t=(u-q*3.141592653589793)-q*1.2246467991473532e-16,h=t*t; R c=1./51090942171709440000.*-22.; c=-1./2432902008176640000.*-1.; c=c*h-1./6402373705728000.;c=c*h+1./20922789888000.;c=c*h-1./87178291200.;c=c*h+1./479001600.;c=c*h-1./3628800.;c=c*h+1./40320.;c=c*h-1./720.;c=c*h+1./24.;c=c*h-.5;c=c*h+1.;
  R par=q-2*floor(q*.5); return e*sc*c*(1-2*par);}
int n,P,NN,NS; vector<int> ia,ib,sg;               // names: point ia, ib (-1 origin), sign of w_a - sg w_b
struct Sheet{vector<int> id; V M,D,ph;}; V c0,a0; vector<int> fx; V FM,FD; vector<Sheet> sh; const R PI=M_PI;
int K=10,nc; vector<int> pc,pe; const R dl[2]={.4,1.1}; vector<vector<int>> ord; vector<char> okp; V W,F,al;   // W[k][i][q][a]
mt19937_64 rng; R U(){return uniform_real_distribution<R>(0,1)(rng);}
size_t id(int k,int i){return ((size_t)k*n+i)*pc.size()*2;}
void rd(FILE*f,V&x,size_t m){x.resize(m); for(auto&y:x) if(fscanf(f,"%lf",&y)!=1) exit(3);}
void load(const char*fn){FILE*f=fopen(fn,"r"); if(!f||fscanf(f,"%d %d %d %d",&n,&P,&NN,&NS)!=4) exit(2); ia.resize(NN);ib=sg=ia; for(int i=0;i<NN;i++) if(fscanf(f,"%d %d %d",&ia[i],&ib[i],&sg[i])!=3) exit(2);
  rd(f,c0,P); rd(f,a0,P); int q; if(fscanf(f,"%d",&q)!=1) exit(2); fx.resize(q); for(auto&x:fx) if(fscanf(f,"%d",&x)!=1) exit(2); rd(f,FM,(size_t)q*P); rd(f,FD,(size_t)q*P);
  sh.resize(NS); for(auto&s:sh){ if(fscanf(f,"%d",&q)!=1) exit(2); s.id.resize(q); for(auto&x:s.id) if(fscanf(f,"%d",&x)!=1) exit(2); rd(f,s.M,(size_t)q*P); rd(f,s.D,(size_t)q*P); rd(f,s.ph,P);} fclose(f);}
R value(const R*x,const R*y){ static V l,t,m0,t0,m,u; l.resize(NN);t.resize(NN);m0.assign(c0.begin(),c0.end());t0.assign(a0.begin(),a0.end());m.resize(P);u.resize(P);
  for(int i=0;i<NN;i++){R a=x[ia[i]],b=y[ia[i]]; if(ib[i]>=0){a-=sg[i]*x[ib[i]];b-=sg[i]*y[ib[i]];} l[i]=.5*log(a*a+b*b); t[i]=atan2(b,a);}
  for(size_t j=0;j<fx.size();j++){R a=l[fx[j]],b=t[fx[j]]; const R*p=&FM[j*P],*q=&FD[j*P]; for(int i=0;i<P;i++){m0[i]+=p[i]*a;t0[i]+=q[i]*b;}}
  R tot=0; for(auto&s:sh){ for(int i=0;i<P;i++){m[i]=m0[i];u[i]=t0[i]+s.ph[i];} for(size_t j=0;j<s.id.size();j++){R a=l[s.id[j]],b=t[s.id[j]]; const R*p=&s.M[j*P],*q=&s.D[j*P]; {R*__restrict pm=m.data(),*__restrict pu=u.data(); const int PP=P;
#pragma omp simd
 for(int i=0;i<PP;i++){pm[i]+=p[i]*a;pu[i]+=q[i]*b;}}}
    R r=0; const R*pm=m.data(),*pu=u.data(); const int PP=P;
#pragma omp simd reduction(+:r)
 for(int i=0;i<PP;i++) r+=expcos(pm[i],pu[i]); tot+=r;} return tot/NS;}
void setup(int seed){ mt19937_64 r(seed); nc=n+2; for(int c=0;c<nc;c++) for(int e=0;e<nc;e++) if(c!=e){pc.push_back(c);pe.push_back(e);} ord.resize(K); size_t L=pc.size(); okp.assign(K*n*L,0); W.assign(K*n*L*2,0); al.assign(K,1./K);
  for(int k=0;k<K;k++){ord[k].resize(n); for(int i=0;i<n;i++) ord[k][i]=i; for(int i=n-1;i>0;i--) swap(ord[k][i],ord[k][r()%(i+1)]); vector<char> h(nc,0); h[n]=h[n+1]=1; for(int i:ord[k]){int m=0; for(size_t q=0;q<L;q++) if(h[pc[q]]&&h[pe[q]]) m++; for(size_t q=0;q<L;q++) if(h[pc[q]]&&h[pe[q]]) W[id(k,i)+2*q]=W[id(k,i)+2*q+1]=.5/m; h[i]=1;}} F=W;}
V G,den,per; 
void draw(R*x,R*y){ size_t L=pc.size(); R u=U(); int k=0; while(k<K-1&&u>al[k]) u-=al[k++]; x[n]=y[n]=y[n+1]=0;x[n+1]=1; for(int i:ord[k]){ const R*w=&W[id(k,i)]; R s=0; for(size_t q=0;q<2*L;q++) s+=w[q]; u=U()*s; size_t q=0; while(q<2*L-1&&(u>w[q]||w[q]==0)) u-=w[q++]; int c=pc[q/2],e=pe[q/2];
    R r=pow(tan(PI*U()/2),1/dl[q%2])*hypot(x[c]-x[e],y[c]-y[e]),a=2*PI*U(); x[i]=x[c]+r*cos(a); y[i]=y[c]+r*sin(a);} }
bool dens(const R*x,const R*y,R&d){ size_t L=pc.size(); static V D2,pw; D2.assign(nc*nc,1); pw.assign(nc*nc*2,1); R nr=9; for(int i=0;i<nc;i++) for(int j=0;j<i;j++){R a=x[i]-x[j],b=y[i]-y[j],q=a*a+b*b; if(!(q>0)) return false; D2[i*nc+j]=D2[j*nc+i]=q; for(int s=0;s<2;s++) pw[(i*nc+j)*2+s]=pw[(j*nc+i)*2+s]=pow(q,dl[s]/2);
      R sc=max(x[i]*x[i]+y[i]*y[i],x[j]*x[j]+y[j]*y[j]); if(i<n&&q<1e-15*sc) return false;}
  for(int i=0;i<n;i++){R q=D2[i*nc+n]; if(q>1e18||q<1e-18||D2[i*nc+n+1]<1e-18) return false;}
  G.assign(n*L*2,0); for(int i=0;i<n;i++) for(size_t q=0;q<L;q++) if(pc[q]!=i&&pe[q]!=i) for(int a=0;a<2;a++){R u=pw[(i*nc+pc[q])*2+a]/pw[(pc[q]*nc+pe[q])*2+a]; G[(i*L+q)*2+a]=u/(1+u*u)/D2[i*nc+pc[q]]*dl[a]/(PI*PI);}
  den.assign(K*n,0); per.assign(K,1); d=0; for(int k=0;k<K;k++){for(int i=0;i<n;i++){const R*w=&W[id(k,i)],*g=&G[i*L*2]; R s=0; const size_t LL=2*L;
#pragma omp simd reduction(+:s)
 for(size_t q=0;q<LL;q++) s+=w[q]*g[q]; den[k*n+i]=s; per[k]*=s;} d+=al[k]*per[k];} return d>0&&isfinite(d);}
R one(V&x,V&y,R&d,R nrm){ draw(x.data(),y.data()); if(!dens(x.data(),y.data(),d)) {d=0;return 0;} static V u,v; u.assign(n+1,1);v.assign(n+1,0); R j=0; for(int i=0;i<n;i++){R r=hypot(x[i],y[i]),s=sqrt((r+fabs(x[i]))/2),t=s>0?fabs(y[i])/(2*s):0; if(x[i]>=0){u[i+1]=s;v[i+1]=y[i]<0?-t:t;}else{u[i+1]=t;v[i+1]=y[i]<0?-s:s;} j+=log(2*r);} R f=value(u.data(),v.data())*exp(-j)/d/nrm; return isfinite(f)?f:0;}
int main(int c,char**v){ if(c==2&&!strcmp(v[1],"test")){R w=0; for(int i=0;i<2000000;i++){R a=100*(U()-.5),b=200*(U()-.5); w=max(w,fabs(expcos(a,b)-exp(a)*cos(b))/exp(a));} printf("worst error of exp cos %g\n",w); {V m(204),u(204); for(int i=0;i<204;i++){m[i]=U();u[i]=9*U();} R z=0; auto t=chrono::steady_clock::now(); for(int j=0;j<100000;j++){m[j%204]+=1e-9; const R*pm=m.data(),*pu=u.data(); R r=0;
#pragma omp simd reduction(+:r)
 for(int i=0;i<204;i++) r+=expcos(pm[i],pu[i]); z+=r;} printf("ns per exp cos %g (%g)\n",chrono::duration<R>(chrono::steady_clock::now()-t).count()/204e5*1e9,z);} return 0;} load(v[1]); R secs=atof(v[4]); long seed=atol(v[5]); if(c>6) K=atoi(v[6]); R nrm=pow(2*PI*2.235260532105804,n); V x(n+2),y(n+2); auto t0=chrono::steady_clock::now(); auto T=[&]{return chrono::duration<R>(chrono::steady_clock::now()-t0).count();};
  setup(seed); rng.seed(seed*7919+13); R d;
  if(!strcmp(v[3],"point")){ for(int q=0;q<5;q++){ V a(n+1,1),b(n+1,0); for(int i=1;i<=n;i++) if(scanf("%lf %lf",&a[i],&b[i])!=2) return 0; printf("%.15g\n",value(a.data(),b.data())); } return 0; }
  if(!strcmp(v[3],"train")){ size_t L=pc.size(); int it=0; while(T()<secs){ long B=min(200000L,(long)(4000*pow(1.5,it))); it++; V N(W.size(),0),A(K,0); vector<R> fs; R lim=0; 
      for(long b=0;b<B;b++){ R f=fabs(one(x,y,d,nrm)); fs.push_back(f); if(d<=0||f==0) continue; if(b<500){lim=max(lim,f);} R q0=pow(f,1.5); if(b>=500) q0=pow(min(f,lim*3),1.5); for(int k=0;k<K;k++){R q=q0*per[k]/d; A[k]+=q*al[k]; for(int i=0;i<n;i++){R z=q/den[k*n+i]; if(!isfinite(z)) continue; const R*w=&W[id(k,i)],*g=&G[i*L*2]; R*o=&N[id(k,i)]; for(size_t s=0;s<2*L;s++) o[s]+=w[s]*g[s]*z;}} if(!(b&255)&&T()>secs) break;}
      R s=0; for(R a:A) s+=a; if(s>0) for(int k=0;k<K;k++) al[k]=.4*al[k]+.6*(.8*A[k]/s+.2/K); for(int k=0;k<K;k++) for(int i=0;i<n;i++){R t=0; for(size_t q=0;q<2*L;q++) t+=N[id(k,i)+q]; if(t>0) for(size_t q=0;q<2*L;q++){R&w=W[id(k,i)+q]; w=.85*(.4*w+.6*N[id(k,i)+q]/t)+.15*F[id(k,i)+q];}}
      R m=0,m2=0; for(R f:fs){m+=f;m2+=f*f;} printf("iter %d n %zu mean|f| %.3f rms %.2f  %.0fs\n",it,fs.size(),m/fs.size(),sqrt(m2/fs.size()),T()); }
    FILE*f=fopen(v[2],"wb"); fwrite(&K,4,1,f); fwrite(al.data(),8,K,f); fwrite(W.data(),8,W.size(),f); fclose(f); if(0) printf("%d",(int)al.size()); FILE*g=fopen((string(v[2])+".seed").c_str(),"w"); fprintf(g,"%ld",seed); fclose(g); return 0; }
  { long s0; FILE*g=fopen((string(v[2])+".seed").c_str(),"r"); if(!g||fscanf(g,"%ld",&s0)!=1) return 4; fclose(g); FILE*f=fopen(v[2],"rb"); if(fread(&K,4,1,f)!=1) return 4; pc.clear();pe.clear();setup(s0); if(fread(al.data(),8,K,f)!=(size_t)K||fread(W.data(),8,W.size(),f)!=W.size()) return 4; fclose(f); }
  long N=0; R m=0,m2=0,ma=0; vector<R> big,gr; R gs=0; const long gb=20000; while(T()<secs){ for(int b=0;b<gb;b++){R f=one(x,y,d,nrm); N++; m+=f;m2+=f*f;ma+=fabs(f);gs+=f; if(big.size()<4||fabs(f)>big[0]){big.push_back(fabs(f)); sort(big.begin(),big.end()); if(big.size()>4) big.erase(big.begin());}} gr.push_back(gs/gb); gs=0; }
  sort(gr.begin(),gr.end()); m/=N; m2/=N; printf("{\"table\":\"%s\",\"seed\":%ld,\"n\":%ld,\"mean\":%.6f,\"err\":%.6f,\"absmean\":%.3f,\"std\":%.2f,\"median_groups\":%.5f,\"largest\":[%.5f,%.5f,%.5f]}\n",v[1],seed,N,m,sqrt((m2-m*m)/N),ma/N,sqrt(m2),gr[gr.size()/2],big[1]/N,big[2]/N,big[3]/N); }
