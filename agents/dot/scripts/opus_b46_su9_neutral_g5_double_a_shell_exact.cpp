// Exact grouped leading shell for AA or CC: reuse the external sum for every shape.
#include "opus_b46_su9_neutral_g5_assignment_dag.hpp"
#include <gmpxx.h>
#include <array>
#include <iostream>

using dot_w18::AssignmentDAG;
using dot_w18::Key;
using Z=mpz_class;
#ifndef DEGREE
#define DEGREE 2
#endif
#ifndef SHAPES
#define SHAPES 3
#endif
#ifndef LEAVES
#define LEAVES 478818
#endif
#ifndef INSIDE
#define INSIDE 5
#endif
const unsigned Inside=INSIDE;
const unsigned Marks=18;
struct Complex {Z a,b;};
Complex mul(const Complex& a,const Complex& b) {
    return {a.a*b.a-3*a.b*b.b,a.a*b.b+a.b*b.a};
}
void add(Complex& a,const Complex& b,const Z& z) {
    a.a+=b.a*z; a.b+=b.b*z;
}
struct Opt {Key v; Z re,im;};
struct Edge {int degree=0; std::array<Z,SHAPES> val;};
Edge V[Marks][Marks][8][8]{};
std::vector<std::vector<Opt>> opts;
unsigned path[Marks]{};
struct Group {
    AssignmentDAG::Id id;
    std::array<std::array<Z,8>,Marks-Inside> cross{};
    std::array<Complex,SHAPES> coeff{};
    uint64_t multiplicity=0;
};
std::vector<Group> groups;
std::array<Complex,SHAPES> total;
uint64_t selected=0;

void internal(const AssignmentDAG& g,unsigned n,AssignmentDAG::Id id,int d) {
    if(n==Inside) {
        assert(d>=DEGREE);
        if(d!=DEGREE)return;
        Group a{};
        a.id=id;
        for(unsigned j=Inside;j<Marks;++j) for(unsigned m=0;m<opts[j].size();++m) {
            Z& t=a.cross[j-Inside][m];t=1;
            for(unsigned i=0;i<Inside;++i)t*=V[i][j][path[i]][m].val[0];
        }
        auto it=std::find_if(groups.begin(),groups.end(),[&](const Group& b){
            return a.id==b.id && a.cross==b.cross;
        });
        if(it==groups.end()) {
            groups.push_back(std::move(a));
            it=groups.end()-1;
        }
        Complex v{1,0};
        std::array<Z,SHAPES> w;
        w.fill(1);
        for(unsigned i=0;i<Inside;++i) {
            v=mul(v,{opts[i][path[i]].re,opts[i][path[i]].im});
            for(unsigned j=0;j<i;++j)for(unsigned t=0;t<SHAPES;++t)
                w[t]*=V[j][i][path[j]][path[i]].val[t];
        }
        for(unsigned t=0;t<SHAPES;++t)add(it->coeff[t],v,w[t]);
        ++it->multiplicity;
        return;
    }
    for(unsigned m=0;m<opts[n].size();++m) {
        auto child=g.get(n,id).children[m];
        if(!child)continue;
        int e=d;
        for(unsigned j=0;j<n;++j)e+=V[j][n][path[j]][m].degree;
        path[n]=m;
        internal(g,n+1,child,e);
    }
}

void external(const AssignmentDAG& g,const Group& group,unsigned n,AssignmentDAG::Id id,
              const Complex& z,const Z& f,Complex& e,uint64_t& count) {
    if(n==Marks) {
        assert(id==1);++count;add(e,z,f);return;
    }
    for(unsigned m=0;m<opts[n].size();++m) {
        auto child=g.get(n,id).children[m];
        if(!child)continue;
        Z v=f*group.cross[n-Inside][m];
        for(unsigned j=Inside;j<n;++j)v*=V[j][n][path[j]][m].val[0];
        const auto& o=opts[n][m];
        path[n]=m;
        external(g,group,n+1,child,mul(z,{o.re,o.im}),v,e,count);
    }
}

int main(int argc,char**) {
    Key t{};
    for(auto& x:t.a)std::cin>>x;
    for(unsigned i=0;i<Marks;++i) {
        unsigned n;std::cin>>n;
        assert(n>0&&n<=8);
        std::vector<Opt> a(n);
        for(auto& o:a) {
            for(auto& x:o.v.a)std::cin>>x;
            std::cin>>o.re>>o.im;
        }
        opts.push_back(a);
    }
    for(unsigned i=0;i<Marks;++i)for(unsigned j=i+1;j<Marks;++j)
        for(unsigned a=0;a<opts[i].size();++a)for(unsigned b=0;b<opts[j].size();++b) {
            auto& e=V[i][j][a][b];std::cin>>e.degree;
            for(unsigned s=0;s<(j<Inside?SHAPES:1);++s)std::cin>>e.val[s];
        }
    assert(std::cin.good());
    AssignmentDAG dag(opts,t);
    assert(dag.paths()==3110400);
    internal(dag,0,dag.start(),0);
    for(const auto& g:groups) {
        Complex sum{0,0};uint64_t count=0;
        external(dag,g,Inside,g.id,{1,0},1,sum,count);
        selected+=count*g.multiplicity;
        for(unsigned j=0;j<SHAPES;++j)add(total[j],mul(g.coeff[j],sum),1);
    }
    assert(selected==LEAVES);
    if(argc>1) {
        assert(groups.size()==1);
        for(const auto& v:groups.front().coeff) std::cout << v.a << ' ' << v.b << ' ';
        std::cout << '\n';
        return 0;
    }
    std::cout<<groups.size();
    for(const auto& v:total)std::cout<<' '<<v.a<<' '<<v.b;
    std::cout<<'\n';
}
