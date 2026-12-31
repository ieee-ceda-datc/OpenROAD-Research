# F3DGR in OpenROAD

This module integrates [F3DGR main-new](https://github.com/westerio/F3DGR/tree/6be9f205ab711cb3f595ba5d5d159e96c0664386)
at revision `6be9f205ab711cb3f595ba5d5d159e96c0664386` with the TaiWei
[Pin3D flow](https://github.com/CODA-Team/TaiWei-Pin-3D/tree/Union/scripts_3droute).
Build OpenROAD with OpenMP and `-DBUILD_PYTHON=ON` for the flow.

## Components

* `src/f3dgr/` contains the upstream engine. The Pin3D integration adapts
  the joint routing database, local pin access, HBT planning, timing and
  resource accounting. See `src/f3dgr/local_access.hpp` for local routing.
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

## Local nets in joint routing

After pin access selection, compare the GCell X and Y of every terminal
before projecting physical layers onto the global routing graph. Like
`grt::Net::isLocal` and `FastRouteCore::addNet`, keep a net inside one
GCell out of the global search. The joint implementation restricts this
shortcut to same-die access and leaves HBT subnets under their existing
routing policy.

Native FastRoute keeps distinct pin levels for M1 and M2. Its locality
test only compares XY. F3DGR projects both levels onto search layer zero,
so the joint engine handles the physical access interval before search.
See [Pin3D issue 13](https://github.com/CODA-Team/TaiWei-Pin-3D/issues/13).

A local net with pins on different layers keeps the selected access point
of every terminal. The database stores one adjacent step per layer between
the lowest and highest selected points. These steps feed the RC tree and
the ordinary joint route output used to construct guides. M1 and M2 project
to the same search node, so their access step consumes no global resource.
Higher steps count as ordinary vias. Unlike a 2D guide extension, these
steps cannot extend past a die boundary. No actual via coordinate is fixed
by a GCell. TritonRoute still has to connect the pins.

For a same-layer local net there is no step to serialize. The joint
writer records the selected point in `joint.out.points` as the input
subnet ID, zero-based physical level, GCell X and GCell Y. The flow checks
this point against every terminal before exporting the guide. It must use
the same GCell as the timing tree even when several cells are eligible.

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
