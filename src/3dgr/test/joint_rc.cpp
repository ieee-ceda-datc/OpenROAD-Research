#include "joint_rc.hpp"

#include <cassert>
#include <sstream>

using namespace pin3d::rc;

int main()
{
  const auto d = key('I',"inst/drive","Q");
  const auto a = key('I',"sink","A");
  const auto b = key('B',"","OUT[7]");
  const auto x = key('H',"T1","");
  assert(x.empty() && key('I',"a","bc") != key('I',"ab","c"));
  const std::vector<Side> original = {
      {"gone",{d,a}}, {"cut",{x,d}}, {"cut",{x,a,b}}};
  Network gone,cut;
  gone.net=0;
  gone.node_terminal={0,1};
  gone.node_terminal_net={0,0};
  gone.node_cap_ff={0.0,0.125};
  gone.resistors={{0,1,1.0}};
  cut.net=1;
  cut.node_terminal={1,-1,1,2};
  cut.node_terminal_net={1,-1,2,2};
  cut.node_cap_ff={0.0,0.00001,1.0,0.7};
  cut.resistors={{0,1,3.1},{1,2,3.2},{1,3,4.7}};
  std::ostringstream out;
  Writer(out,2).append(original,{gone,cut});
  const auto payload=out.str();
  auto read=[](const std::vector<Side>& ids,const std::string& data) {
    std::istringstream input(data);
    return Reader(input).replay(ids);
  };
  // After an ECO both sides and the terminals within each side can move in
  // the export order. One side has the actual source, the other has a port.
  std::vector<Side> retained={{"cut",{b,a,x}},{"cut",{d,x}}};
  auto replay=read(retained,payload);
  assert(replay.size()==1);
  const auto& restored=replay.at(0);
  assert(restored.net==1 && restored.node_terminal==std::vector<int>({0,-1,1,0}));
  assert(restored.node_terminal_net==std::vector<int>({1,-1,0,0}));
  assert(restored.node_cap_ff==cut.node_cap_ff && restored.resistors.size()==3);
  for(size_t i=0; i<3; ++i) {
    const auto& e=restored.resistors.at(i);
    const auto& src=cut.resistors.at(i);
    assert(e.a==src.a && e.b==src.b && e.ohm==src.ohm);
  }
  assert(read({},payload).empty());
  // Compose the next checkpoint from separately indexed retained and active RC.
  std::ostringstream next;
  Writer writer(next,2);
  writer.append(retained,replay);
  writer.append({{"new",{d,a}}},{gone});
  assert(read({{"new",{d,a}},{"cut",{a,b,x}},{"cut",{d,x}}},next.str()).size()==2);
  auto reject=[&](const std::vector<Side>& ids,const std::string& data) {
    try { read(ids,data); } catch(const std::runtime_error&) { return; }
    assert(false);
  };
  reject({{"cut",{d,b}}},payload);         // stale extra terminal
  reject({{"cut",{d,a,b,"new"}}},payload); // missing terminal
  reject({{"cut",{d,b,a,a}}},payload);     // duplicate
  reject({{"unknown",{d,a}}},payload);
  reject(retained,payload.substr(0,payload.size()-1));
  reject(retained,payload+"junk");
  reject(retained,"wrong magic");
  return 0;
}
