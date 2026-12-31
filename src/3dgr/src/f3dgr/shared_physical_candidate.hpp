#pragma once

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <map>
#include <memory>
#include <vector>

namespace routedb { struct net; }
namespace f3dgr::shared_physical_candidate {
inline bool enabled() {
    const char* value=std::getenv("MYGR_SHARED_PHYSICAL_CANDIDATE");
    return value && std::atoi(value)!=0;
}
struct Rank {
    int route_id=-1,source_net=-1;
    double influence=0;
};
// Admission is independent of routing order. A late, stronger shared source
// must displace a weaker early source before any incumbent is captured.
inline std::vector<Rank> strongest(std::vector<Rank> eligible) {
    eligible.erase(std::remove_if(eligible.begin(),eligible.end(),[](const Rank& r) {
        return r.route_id<0 || r.source_net<0 || !std::isfinite(r.influence) || r.influence<=0;
    }),eligible.end());
    std::sort(eligible.begin(),eligible.end(),[](const Rank& a,const Rank& b) {
        return a.influence!=b.influence?a.influence>b.influence:a.route_id<b.route_id;
    });
    if(eligible.size()>4) eligible.resize(4);
    return eligible;
}
struct Payload {
    int route_id=-1,source_net=-1;
    double influence=0;
    // Complete owned metadata. The const seed's graph/profiles and selected
    // HBT image belong to this candidate, never to the live route's winner.
    std::shared_ptr<const routedb::net> seed;
};
inline std::map<int,Payload> owned;
inline void reset() {owned.clear();}
inline const Payload* find(int route_id) {
    if(!enabled()) return nullptr;
    const auto it=owned.find(route_id);return it==owned.end()?nullptr:&it->second;
}
inline bool retain(Payload payload) {
    if(!enabled() || !payload.seed || payload.route_id<0 || owned.size()>=4) return false;
    return owned.emplace(payload.route_id,std::move(payload)).second;
}
inline void erase(int route_id) {owned.erase(route_id);}
} // namespace f3dgr::shared_physical_candidate
