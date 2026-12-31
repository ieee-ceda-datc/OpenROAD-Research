# F3DGR is a private implementation of the 3D routing module. Keep the
# upstream header-only implementation out of the other OpenROAD targets.
find_package(OpenMP REQUIRED)
find_package(Threads REQUIRED)

add_library(f3dgr_model STATIC src/f3dgr/model.cpp)
target_include_directories(f3dgr_model PUBLIC src/f3dgr)
target_compile_features(f3dgr_model PUBLIC cxx_std_17)
add_library(f3dgr_embedded STATIC src/f3dgr/app.cpp)
target_compile_definitions(f3dgr_embedded PRIVATE F3DGR_EMBEDDED_LIBRARY)
target_link_libraries(f3dgr_embedded PUBLIC f3dgr_model OpenMP::OpenMP_CXX Threads::Threads)
set_target_properties(f3dgr_embedded f3dgr_model PROPERTIES POSITION_INDEPENDENT_CODE ON)

add_library(dgr
  src/Make3DGR.cpp
  src/joint.cpp
  src/F3dgrTimingBridge.cpp
)
target_include_directories(dgr
  PUBLIC include
  PRIVATE src ${OPENSTA_HOME}/search ${OPENSTA_HOME}/include/sta ${TCL_INCLUDE_PATH}
)
target_link_libraries(dgr PRIVATE
  f3dgr_embedded dbSta_lib est_lib OpenSTA odb utl_lib ${TCL_LIBRARY}
)
# The separate CLI is for fixed-site, per-die routing only. The joint
# backend is compiled directly into the normal openroad executable.
add_executable(pin3d_f3dgr src/pin3d_f3dgr.cpp)
target_link_libraries(pin3d_f3dgr PRIVATE f3dgr_embedded)
set_target_properties(pin3d_f3dgr PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin")
install(TARGETS pin3d_f3dgr DESTINATION bin)
install(FILES etc/POST9.dat etc/POWV9.dat DESTINATION share/openroad/3dgr)

if(ENABLE_TESTS)
  find_package(Python3 COMPONENTS Interpreter REQUIRED)
  add_test(NAME f3dgr_fixed_smoke COMMAND "${Python3_EXECUTABLE}"
           "${CMAKE_CURRENT_SOURCE_DIR}/test/smoke.py" "$<TARGET_FILE:pin3d_f3dgr>"
           "${CMAKE_CURRENT_SOURCE_DIR}/etc")
  add_test(NAME f3dgr_commands COMMAND "$<TARGET_FILE:openroad>" -no_init -exit
           "${CMAKE_CURRENT_SOURCE_DIR}/test/commands.tcl")
endif()
