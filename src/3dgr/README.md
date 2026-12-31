# F3DGR in OpenROAD

This module integrates [F3DGR main-new](https://github.com/westerio/F3DGR/tree/6be9f205ab711cb3f595ba5d5d159e96c0664386)
at revision `6be9f205ab711cb3f595ba5d5d159e96c0664386` with the TaiWei
[Pin3D flow](https://github.com/CODA-Team/TaiWei-Pin-3D/tree/Union/scripts_3droute).
Build OpenROAD with OpenMP and `-DBUILD_PYTHON=ON` for the flow.

## Components

* `src/f3dgr/` contains the upstream engine. The Pin3D integration adapts
  `app.cpp`, `coreflow_initial_tree.hpp`, `database.hpp`, `grouped_route.hpp`,
  `hbt.hpp`, `hbt_relocation.hpp`, `integration.hpp` and `timing_owner.hpp`.
  The two FLUTE tables under `etc/` come from the upstream `run/` directory.
  The upstream initial-tree and grouped-RC regressions live in `test/upstream/`.
* `src/Make3DGR.cpp` registers the Tcl commands. `pin3d_joint_route` runs joint
  routing using the loaded full-stack design and its timing constraints.
  `src/F3dgrTimingBridge.*` adapts the timing bridge from the upstream
  Open3DBench OpenROAD overlay. The joint flow uses `MYGR_STA_FULL=1` for
  full STA propagation with the existing OpenSTA submodule.
* `pin3d_with_repair_rc` runs one repair phase, updates placement-based RC
  for changed signal nets, preserves routed RC for unchanged nets, and
  updates timing. The flow can perform a second full solve on the edited
  design before freezing hybrid bonding terminals (HBTs).
* `pin3d_f3dgr` is the standalone fixed-site CLI. Joint mode uses the
  regular `openroad` executable. Both share the embedded engine.
* The optional `PIN3D_DRT_BARRIER` in `src/drt` names the two layers
  bounding the interface. The stack flow supplies fixed endpoints and
  die-local guides. TritonRoute can change local wires and ordinary vias
  within each die. The barrier is inactive for ordinary OpenROAD runs.

## Checks

From the OpenROAD source root, adjust `build` to your binary directory.

```sh
cmake --build build --target openroad pin3d_f3dgr
build/bin/openroad -no_init -exit src/3dgr/test/commands.tcl
python3 src/3dgr/test/smoke.py build/bin/pin3d_f3dgr src/3dgr/etc
python3 src/3dgr/test/check_joint.py
```

The Pin3D repository provides the platform profiles, flow commands,
stack isolation tests, checkpoint checks and final extraction scripts.
