#pragma once
#include <array>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace f3dgr::topology_node_index {
inline bool enabled() {
    static const bool value=[] {
        const char* text=std::getenv("MYGR_PAT_INDEX");
        if(!text || std::string(text)=="0") return false;
        if(std::string(text)=="1") return true;
        throw std::runtime_error("MYGR_PAT_INDEX must be 0 or 1");
    }();
    return value;
}
// Exact nonnegative node->nonnegative insertion-id map. No iteration order
// participates in topology checks. Small nets allocate no buckets or nodes;
// larger nets use a flat table with full-key collision checks, never a hash
// as an identity. No static mutable scratch or cross-net stale entries.
class Index {
    struct Entry {int key=-1,value=-1;};
    static constexpr std::size_t small_capacity=64;
    std::array<Entry,small_capacity> small_{};
    std::vector<Entry> large_;
    std::size_t size_=0;
    static std::size_t hash(int key) {
        std::uint32_t x=static_cast<std::uint32_t>(key);
        x^=x>>16;x*=UINT32_C(0x7feb352d);x^=x>>15;x*=UINT32_C(0x846ca68b);x^=x>>16;
        return static_cast<std::size_t>(x);
    }
    const Entry* data() const {return large_.empty()?small_.data():large_.data();}
    Entry* data() {return large_.empty()?small_.data():large_.data();}
    std::size_t capacity() const {return large_.empty()?small_capacity:large_.size();}
    static void place(Entry* entries,std::size_t capacity,int key,int value) {
        std::size_t slot=hash(key)&(capacity-1);
        while(entries[slot].key>=0) slot=(slot+1)&(capacity-1);
        entries[slot]={key,value};
    }
    void grow(std::size_t capacity) {
        std::vector<Entry> next(capacity);
        const Entry* old=data();
        for(std::size_t i=0;i<this->capacity();++i)
            if(old[i].key>=0)place(next.data(),capacity,old[i].key,old[i].value);
        large_.swap(next);
    }
public:
    int find(int key) const {
        if(key<0)return -1;
        const Entry* entries=data();const std::size_t mask=capacity()-1;
        std::size_t slot=hash(key)&mask;
        while(entries[slot].key>=0) {
            if(entries[slot].key==key)return entries[slot].value;
            slot=(slot+1)&mask;
        }
        return -1;
    }
    int insert(int key,int value) {
        if(key<0 || value<0)throw std::invalid_argument("node index keys and ids must be nonnegative");
        const int previous=find(key);if(previous>=0)return previous;
        if(size_+1>capacity()/2) {
            if(capacity()>std::numeric_limits<std::size_t>::max()/2)throw std::length_error("node index capacity overflow");
            grow(2*capacity());
        }
        place(data(),capacity(),key,value);++size_;return value;
    }
    void reserve(std::size_t expected) {
        if(expected<=capacity()/2)return;
        std::size_t n=capacity();
        while(expected>n/2){
            if(n>std::numeric_limits<std::size_t>::max()/2)throw std::length_error("node index reserve overflow");
            n*=2;
        }
        grow(n);
    }
    std::size_t size() const {return size_;}
};
} // namespace f3dgr::topology_node_index
