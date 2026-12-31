#pragma once

#include "timing_snapshot.hpp"

#include <cstdint>
#include <cmath>
#include <fstream>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace pin3d::rc {

using Network = f3dgr::timing::RcNetwork;

// RC is for whole electrical parents. Subnet IDs, terminal order and HBT
// instance names are local to a particular invocation, not persistent IDs.
struct Side {
  std::string parent;
  std::vector<std::string> keys;
};

inline std::string key(char kind, const std::string& inst, const std::string& pin) {
  if (kind == 'H') return {};  // passive HBT nodes have no real pin
  if (kind == 'B') return "B" + pin;
  return "I" + std::to_string(inst.size()) + ":" + inst + pin;
}

inline void require(bool ok, const char* reason) {
  if (!ok) throw std::runtime_error(std::string("Pin3D RC checkpoint: ") + reason);
}

// Per-run binary interchange. The caller fingerprints the whole artifact
// alongside the geometry and RC policy. Never dump object layouts or pointers.
constexpr std::uint64_t signature = 0x50494E3344524301ULL;
static_assert(sizeof(double) == 8 && std::numeric_limits<double>::is_iec559);

class Writer {
  std::ostream& out_;
  std::set<std::string> written_;
  template<class T> void put(T v) {
    out_.write(reinterpret_cast<const char*>(&v), sizeof(v));
  }
  void count(std::size_t n) {
    require(n <= std::numeric_limits<int>::max(), "count overflow");
    put(static_cast<std::uint32_t>(n));
  }
  void text(const std::string& v) {
    count(v.size());
    out_.write(v.data(), v.size());
  }

 public:
  Writer(std::ostream& out, std::size_t parents) : out_(out) {
    put(signature);
    count(parents);
  }
  void append(const std::vector<Side>& sides, const std::vector<Network>& nets) {
    for (const auto& rc : nets) {
      const auto& parent = sides.at(rc.net).parent;
      require(written_.insert(parent).second, "duplicate parent");
      text(parent);
      const auto n = rc.node_cap_ff.size();
      require(n && rc.node_terminal.size() == n && rc.node_terminal_net.size() == n
              && rc.resistors.size() == n - 1, "invalid passive RC tree");
      count(n);
      for (std::size_t i = 0; i < n; ++i) {
        put(rc.node_cap_ff[i]);
        const int side = rc.node_terminal_net[i];
        const int pin = rc.node_terminal[i];
        if (side == -1 && pin == -1) {
          count(0);
        } else {
          const auto& s = sides.at(side);
          require(s.parent == parent && !s.keys.at(pin).empty(), "unmapped RC terminal");
          text(s.keys.at(pin));
        }
      }
      for (const auto& r : rc.resistors) {
        count(r.a);
        count(r.b);
        put(r.ohm);
      }
    }
    require(bool(out_), "write failed");
  }
};

class Reader {
  std::istream& in_;
  template<class T> T get() {
    T v{};
    require(bool(in_.read(reinterpret_cast<char*>(&v), sizeof(v))), "truncated data");
    return v;
  }
  int count() {
    const auto n = get<std::uint32_t>();
    require(n <= std::numeric_limits<int>::max(), "count overflow");
    return static_cast<int>(n);
  }
  std::string text() {
    const int n = count();
    require(n <= 1024 * 1024, "invalid name length");
    std::string v(n, '\0');
    require(bool(in_.read(v.data(), n)), "truncated name");
    return v;
  }
  double number() {
    const auto v = get<double>();
    require(std::isfinite(v) && v >= 0, "invalid R or C");
    return v;
  }

 public:
  explicit Reader(std::istream& in) : in_(in) {}
  std::vector<Network> replay(const std::vector<Side>& sides) {
    // A retained physical net must still have exactly its former pins. The
    // STA bridge separately verifies the true driver, coverage and acyclicity.
    std::map<std::string, std::map<std::string, std::pair<int, int>>> pending;
    for (int i = 0; i < static_cast<int>(sides.size()); ++i) {
      const auto& s = sides[i];
      auto& pins = pending[s.parent];
      for (int j = 0; j < static_cast<int>(s.keys.size()); ++j)
        if (!s.keys[j].empty())
          require(pins.emplace(s.keys[j], std::make_pair(i, j)).second, "duplicate terminal");
    }
    require(get<std::uint64_t>() == signature, "invalid format or byte order");
    std::vector<Network> result;
    result.reserve(pending.size());
    std::set<std::string> seen;
    for (int left = count(); left > 0; --left) {
      const auto name = text();
      require(seen.insert(name).second, "duplicate source parent");
      auto row = pending.find(name);
      const bool keep = row != pending.end();
      Network net;
      const int n = count();
      require(n > 0, "empty RC network");
      for (int j = 0; j < n; ++j) {
        const auto cap = number();
        const auto pin = text();
        if (!keep) continue;
        int side = -1, term = -1;
        if (!pin.empty()) {
          const auto it = row->second.find(pin);
          require(it != row->second.end(), "stale or duplicate physical terminal");
          side = it->second.first;
          term = it->second.second;
          row->second.erase(it);
        }
        net.node_cap_ff.push_back(cap);
        net.node_terminal_net.push_back(side);
        net.node_terminal.push_back(term);
      }
      for (int j = 1; j < n; ++j) {
        const int a = count(), b = count();
        const auto ohm = number();
        require(a < n && b < n && a != b, "invalid resistor endpoints");
        if (keep) net.resistors.push_back({a, b, ohm});
      }
      if (keep) {
        require(row->second.empty(), "missing physical terminal");
        net.net = net.node_terminal_net.front();
        require(net.net >= 0, "missing RC driver");
        result.push_back(std::move(net));
        pending.erase(row);
      }
    }
    require(pending.empty(), "missing retained parent");
    require(in_.peek() == std::char_traits<char>::eof() && !in_.bad(), "trailing data");
    return result;
  }
};

}  // namespace pin3d::rc
