foreach command {pin3d_joint_route pin3d_with_repair_rc} {
  if {[llength [info commands ::$command]] != 1} { error "missing $command" }
}
if {![catch {pin3d_with_repair_rc {error "unexpected script execution"}} msg]
    || ![string match "*idle placement RC estimator*" $msg]} {error "invalid RC guard: $msg"}
if {![catch {pin3d_joint_route} msg] || ![string match "*INPUT OUTPUT FLUTE_DIR THREADS*" $msg]} {
  error "invalid joint command signature"
}
puts "PIN3D_JOINT_TCL_READY"
