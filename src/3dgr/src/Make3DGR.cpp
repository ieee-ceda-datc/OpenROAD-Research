// Register the joint router and phase-level repair callbacks on the live
// OpenROAD database. Tcl evaluates repair scripts in their original scope.
#include "dgr/Make3DGR.h"

#include "est/EstimateParasitics.h"
#include "ord/OpenRoad.hh"
#include <tcl.h>

#include <algorithm>
#include <exception>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>
#include <vector>

int pin3d_joint_route(const char*, const char*, const char*, int);

namespace {

// Compare the committed ECO, not intermediate resizer trials. OpenROAD's
// estimator tracks rewires during repair but not DPL moves and flips. Master
// terminals live in the library even when their instance is removed.
using PinState = std::tuple<unsigned, unsigned, odb::dbMTerm*, int, int, int>;
using NetState = std::vector<PinState>;

NetState pinStates(odb::dbNet* net)
{
  NetState pins;
  pins.reserve(net->getITermCount() + net->getBTermCount());
  for (auto* term : net->getITerms()) {
    auto* inst = term->getInst();
    const auto origin = inst->getOrigin();
    pins.emplace_back(inst->getId(), term->getId(), term->getMTerm(),
                      origin.x(), origin.y(), inst->getOrient().getValue());
  }
  // Port locations are fixed throughout repair, but net membership can change.
  for (auto* port : net->getBTerms()) {
    pins.emplace_back(0, port->getId(), nullptr, 0, 0, 0);
  }
  std::sort(pins.begin(), pins.end());
  return pins;
}

bool signalNet(odb::dbNet* net)
{
  return !net->isSpecial() && !net->getSigType().isSupply();
}

int withRepairRc(ClientData, Tcl_Interp* interp, int objc, Tcl_Obj* const objv[])
{
  if (objc != 2) {
    Tcl_WrongNumArgs(interp, 1, objv, "SCRIPT");
    return TCL_ERROR;
  }
  try {
    auto* app = ord::OpenRoad::openRoad();
    auto* estimator = app->getEstimateParasitics();
    auto* sta = app->getSta();
    auto* chip = app->getDb()->getChip();
    auto* block = chip ? chip->getBlock() : nullptr;
    auto ready = [&]() {
      // Only placement mode can update individual RC models without invoking
      // FastRoute. The first joint solve has supplied all unchanged models.
      return block && estimator->getParasiticsSrc() == est::ParasiticsSrc::placement
             && !estimator->isIncrementalParasiticsEnabled() && estimator->parasiticsValid();
    };
    if (!ready()) {
      throw std::runtime_error("Joint repair requires an idle placement RC estimator");
    }
    std::unordered_map<std::string, NetState> before;
    for (auto* net : block->getNets()) {
      if (signalNet(net)) {
        before.emplace(net->getName(), pinStates(net));
      }
    }
    const int rc = Tcl_EvalObjEx(interp, objv[1], 0);
    if (rc != TCL_OK) {
      return rc;
    }
    if (!ready()) {
      throw std::runtime_error("Repair left an incompatible parasitics state");
    }
    sta->ensureLevelized();
    int changed = 0;
    {
      est::IncrementalParasiticsGuard guard(estimator);
      for (auto* net : block->getNets()) {
        if (!signalNet(net) || net->getITermCount() + net->getBTermCount() < 2) {
          continue;
        }
        const auto old = before.find(net->getName());
        if (old == before.end() || old->second != pinStates(net)) {
          estimator->parasiticsInvalid(net);
          ++changed;
        }
      }
      // Explicit update propagates errors and invalidates cached fanin delays.
      guard.update();
    }
    if (changed != 0) {
      sta->delaysInvalid();
    }
    sta->updateTiming(false);
    sta->findRequireds();
    Tcl_SetObjResult(interp, Tcl_NewIntObj(changed));
    return TCL_OK;
  } catch (const std::exception& e) {
    Tcl_SetObjResult(interp, Tcl_NewStringObj(e.what(), -1));
  } catch (...) {
    Tcl_SetObjResult(interp, Tcl_NewStringObj("unknown exception refreshing repair RC", -1));
  }
  return TCL_ERROR;
}

int runJoint(ClientData, Tcl_Interp* interp, int objc, Tcl_Obj* const objv[])
{
  if (objc != 5) {
    Tcl_WrongNumArgs(interp, 1, objv, "INPUT OUTPUT FLUTE_DIR THREADS");
    return TCL_ERROR;
  }
  int threads;
  if (Tcl_GetIntFromObj(interp, objv[4], &threads) != TCL_OK) {
    return TCL_ERROR;
  }
  if (threads < 1 || threads > 32) {
    Tcl_SetObjResult(interp, Tcl_NewStringObj("F3DGR expects 1 to 32 threads", -1));
    return TCL_ERROR;
  }
  try {
    const int rc = pin3d_joint_route(
        Tcl_GetString(objv[1]), Tcl_GetString(objv[2]), Tcl_GetString(objv[3]), threads);
    if (rc != 0) {
      Tcl_SetObjResult(interp, Tcl_ObjPrintf("pin3d_joint_route failed with status %d", rc));
      return TCL_ERROR;
    }
    Tcl_ResetResult(interp);
    return TCL_OK;
  } catch (const std::exception& e) {
    Tcl_SetObjResult(interp, Tcl_NewStringObj(e.what(), -1));
  } catch (...) {
    Tcl_SetObjResult(interp, Tcl_NewStringObj("unknown exception in pin3d_joint_route", -1));
  }
  return TCL_ERROR;
}

}  // namespace

void dgr::init3DGR(Tcl_Interp* interp)
{
  if (!Tcl_CreateObjCommand(interp, "::pin3d_joint_route", runJoint, nullptr, nullptr)
      || !Tcl_CreateObjCommand(interp, "::pin3d_with_repair_rc", withRepairRc, nullptr, nullptr)) {
    throw std::runtime_error("Cannot register Pin3D joint routing commands");
  }
}
