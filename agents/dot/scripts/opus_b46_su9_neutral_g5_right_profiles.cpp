#include "opus_b46_su9_neutral_g5_assignment_dag.hpp"
#include <quadmath.h>
#include <array>
#include <cassert>
#include <cfenv>
#include <cfloat>
#include <cstdint>
#include <iostream>
#include <unordered_map>
#include <vector>

// Factors moved into a profile have no label sums. A leaf still represents
// exactly one original labelled assignment, with all its phases.
using I=uint64_t;
using Wide=unsigned __int128;
using R=__float128;
using dot_w18::Key;
using dot_w18::AssignmentDAG;
struct Z {R r=0, i=0;};
Z operator*(Z a,Z b){return {a.r*b.r-a.i*b.i,a.r*b.i+a.i*b.r};}
Z operator+(Z a,Z b){return {a.r+b.r,a.i+b.i};}
Z minus(Z a){return {-a.r,-a.i};}

R component(int s,I hi,I lo,int e) {
    assert(s>=-1 && s<=1 && hi < (I(1)<<48));
    assert(s ? (hi || lo) : !(hi || lo));
    return s*ldexpq(static_cast<R>((Wide(hi)<<64)|lo),e);
}
Z zin(){
    int a,b,e; I ha,la,hb,lb;
    std::cin>>a>>ha>>la>>b>>hb>>lb>>e;
    assert(std::cin && (a || b) && -194<=e && e<=64);
    return {component(a,ha,la,e),component(b,hb,lb,e)};
}
void exact(R x){
    assert(finiteq(x));
    if(x==0){ std::cout<<" 0 0 0 0"; return; }
    int e;
    R f=frexpq(fabsq(x),&e);
    Wide m=static_cast<Wide>(ldexpq(f,113));
    std::cout<<' '<<(x<0 ? -1 : 1)<<' '<<I(m>>64)<<' '<<I(m)<<' '<<e-113;
}

constexpr int NV=4, N=18, D=24;
struct Option {Key v; Z c; unsigned bit;};
struct Edge {Z fixed; int sign=1; unsigned code=0;};
struct Pair {
    int owner=-1;
    unsigned shift=0, powers=0;
    Edge opt[8][8]{};
    Z by_e[8]{};
};
struct Leaf {
    Z c;
    std::array<uint32_t,NV> id;
    unsigned mask;
};
struct Sum {Z v; R a=0;};
Sum operator+(Sum x,Sum y){return {x.v+y.v,x.a+y.a};}

struct Bin {
    I n=0;
    std::array<Sum,D> data{};
    void insert(Sum s) {
        I bits=n++;
        unsigned k=0;
        for (;bits&1;bits>>=1,++k) s=data[k]+s;
        assert(k<D);
        data[k]=s;
    }
    Sum total() const {
        Sum s{};
        for(I x=n,k=0;x;x>>=1,++k)
            if(x&1) s=data[k]+s;
        return s;
    }
};

Pair pairs[N][N];
unsigned opts[N]{}, positions[NV]{};
std::vector<std::vector<Option>> vertex;
std::vector<Pair*> active;
std::array<std::vector<Pair*>,NV> owned;
std::array<std::unordered_map<I,uint32_t>,NV> id_map;
std::array<std::vector<I>,NV> signature;
std::array<std::vector<Z>,NV> values;
std::vector<Leaf> leaf;
int choice[N]{};
bool masked=false;

void prepare(const AssignmentDAG& dag,int j,AssignmentDAG::Id id,Z c,
             std::array<I,NV> codes,unsigned mask) {
    if(j==N) {
        assert(id==1 && (!masked || __builtin_popcount(mask)==8));
        Leaf x{c,{},mask};
        for(int k=0;k<NV;++k){
            auto& d=id_map[k];
            auto [it,new_key]=d.try_emplace(codes[k],static_cast<uint32_t>(d.size()));
            if(new_key) signature[k].push_back(codes[k]);
            x.id[k]=it->second;
        }
        leaf.push_back(x);
        return;
    }
    for(unsigned a=0;a<opts[j];++a){
        auto child=dag.get(j,id).children[a];
        if(!child) continue;
        const auto& t=vertex[j][a];
        auto now=c*t.c;
        auto code=codes;
        for(int i=0;i<j;++i){
            auto& p=pairs[i][j];
            auto& e=p.opt[choice[i]][a];
            if(p.owner<0) now=now*e.fixed;
            else{
                if(e.sign<0) now=minus(now);
                code[p.owner]|=I(e.code)<<p.shift;
            }
        }
        choice[j]=a;
        prepare(dag,j+1,child,now,code,mask|t.bit);
    }
}

int main(){
    static_assert(FLT_RADIX==2 && FLT128_MANT_DIG==113 && FLT128_MAX_EXP==16384
                  && FLT128_MIN_EXP==-16381);
    if(std::fesetround(FE_TONEAREST)!=0 || std::fegetround()!=FE_TONEAREST) return 2;
    std::ios::sync_with_stdio(false);
    int n,m;
    std::cin>>n>>m;
    assert(n==N && (m==0 || m==1));
    masked=m;
    for(unsigned& p:positions){std::cin>>p; assert(p<N);}
    std::array<int,N> which;
    which.fill(-1);
    for(int k=0;k<NV;++k){assert(which[positions[k]]<0); which[positions[k]]=k;}
    Key target{};
    for(int& x:target.a) std::cin>>x;
    vertex.resize(N);
    for(int j=0;j<N;++j){
        std::cin>>opts[j];
        assert(opts[j]>0 && opts[j]<=8);
        vertex[j].resize(opts[j]);
        for(auto& o:vertex[j]){
            for(int& x:o.v.a) std::cin>>x;
            o.c=zin();
            std::cin>>o.bit;
            assert(o.bit<4096 && (o.bit==0 || __builtin_popcount(o.bit)==1));
        }
    }
    for(int i=0;i<N;++i) for(int j=i+1;j<N;++j){
        auto& p=pairs[i][j];
        p.owner=which[i]>=0 ? which[i] : which[j];
        if(p.owner>=0){
            p.shift=3*owned[p.owner].size();
            assert(p.shift<63);
            owned[p.owner].push_back(&p);
            active.push_back(&p);
        }
        for(unsigned a=0;a<opts[i];++a) for(unsigned b=0;b<opts[j];++b){
            auto& x=p.opt[a][b];
            if(p.owner<0) x.fixed=zin();
            else{
                int e;
                std::cin>>x.sign>>e;
                assert((x.sign==1 || x.sign==-1) && -2<=e && e<=5);
                x.code=unsigned(e+2);
                p.powers|=1U<<x.code;
            }
        }
    }
    AssignmentDAG dag(vertex,target);
    leaf.reserve(dag.paths());
    prepare(dag,0,dag.start(),{1,0},{},0);
    assert(leaf.size()==dag.paths() && leaf.size()<(I(1)<<D));
    std::cerr<<"leaves "<<leaf.size()<<" profiles";
    for(int k=0;k<NV;++k){
        values[k].resize(signature[k].size());
        std::cerr<<' '<<signature[k].size();
        id_map[k].clear();
    }
    std::cerr<<'\n';

    int ns; std::cin>>ns;
    assert(ns>=0);
    std::vector<Bin> bins(masked?4096:1);
    for(int s=0;s<ns;++s){
        for(Pair* p:active) for(unsigned e=0;e<8;++e)
            if((p->powers>>e)&1) p->by_e[e]=zin();
        for(int k=0;k<NV;++k) for(unsigned u=0;u<signature[k].size();++u){
            Z value{1,0};
            I code=signature[k][u];
            for(Pair* p:owned[k]){
                auto e=(code>>p->shift)&7;
                assert((p->powers>>e)&1);
                value=value*p->by_e[e];
            }
            values[k][u]=value;
        }
        for(auto& b:bins) b.n=0;
        for(const auto& l:leaf){
            Z z=l.c;
            for(int k=0;k<NV;++k) z=z*values[k][l.id[k]];
            bins[l.mask].insert({z,fabsq(z.r)+fabsq(z.i)});
        }
        I covered=0;
        for(unsigned k=0;k<bins.size();++k) if(bins[k].n){
            auto total=bins[k].total();
            covered+=bins[k].n;
            std::cout<<k<<' '<<bins[k].n;
            exact(total.v.r); exact(total.v.i); exact(total.a);
            std::cout<<' ';
        }
        assert(covered==leaf.size());
        std::cout<<std::endl;
    }
}
