#ifndef OPUS_B46_G5_ASSIGNMENT_DAG_HPP
#define OPUS_B46_G5_ASSIGNMENT_DAG_HPP

#include <array>
#include <cassert>
#include <cstdint>
#include <unordered_map>
#include <vector>

// The conservation graph depends only on the current labels, not the
// sampling positions. State ID zero is impossible, nonzero edges keep
// the original option order. Replaying a DAG still counts every labelled
// leaf separately because its prefix and geometric weight are distinct.
namespace dot_w18 {
using Count = uint64_t;
struct Key {
    std::array<int,9> a;
    bool operator==(const Key& k) const { return a == k.a; }
};
struct Hash {
    size_t operator()(const Key& k) const {
        size_t h=0;
        for(int x:k.a) h=(h*0x9E3779B97F4A7C15ULL)^size_t(x+128);
        return h;
    }
};
class AssignmentDAG {
public:
    using Id=uint32_t;
    struct Vertex {
        std::array<Id,8> children{};
        Count paths=0;
    };
    template<class Options>
    AssignmentDAG(const Options& choices, Key t): layers(choices.size()+1), memo(choices.size()) {
        for(auto& row: layers) row.push_back(Vertex{});
        Vertex terminal; terminal.paths=1;
        layers.back().push_back(terminal);
        root=build(choices,0,t);
        // Replay is immutable; the state dictionary is no longer needed.
        memo.clear();
        assert(root!=0);
    }
    const Vertex& get(unsigned depth,Id id) const { return layers[depth][id]; }
    Id start() const { return root; }
    Count paths() const { return get(0,root).paths; }

private:
    std::vector<std::vector<Vertex>> layers;
    std::vector<std::unordered_map<Key,Id,Hash>> memo;
    Id root;
    template<class Options>
    Id build(const Options& choices,unsigned j,Key k) {
        if(j==choices.size()) return k==Key{};
        auto& m=memo[j];
        if(auto it=m.find(k); it!=m.end()) return it->second;
        Vertex v;
        assert(choices[j].size()<=v.children.size());
        for(unsigned a=0;a<choices[j].size();++a) {
            Key d=k;
            for(unsigned l=0;l<9;++l) d.a[l]-=choices[j][a].v.a[l];
            if(d.a[0]<0 || d.a[1]<0 || d.a[2]<0) continue;
            v.children[a]=build(choices,j+1,d);
            v.paths+=get(j+1,v.children[a]).paths;
        }
        Id id=0;
        if(v.paths) {
            id=static_cast<Id>(layers[j].size());
            assert(id==layers[j].size());
            layers[j].push_back(v);
        }
        m.emplace(k,id);
        return id;
    }
};
} // namespace dot_w18
#endif
