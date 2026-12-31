#pragma once
#include <string>
#include <vector>

namespace f3dgr {

// GCell geometry and guide layer names for the MYGR_TA_GUIDE sidecar (filled in app.cpp).
// layer_names[l] is the text written for DB layer l (route layer l = metal(l+2)).
// Per-GCell index: [lo, hi] box edges and center, all absolute DBU incl. origin.
struct GuideWriteContext {
    bool valid = false;
    std::vector<std::string> layer_names;
    std::vector<int> x_lo, x_hi, x_center, y_lo, y_hi, y_center;
};
}  // namespace f3dgr
