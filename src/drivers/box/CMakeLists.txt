# FABM box driver (design: TB-FVCOM box-ersem/docs/design.md section 5).
# Build (example, GENKAI ifx):
#   cmake -S $WORK_DIR/Github/fabm/src/drivers/box -B <build dir> -DCMAKE_Fortran_COMPILER=ifx \
#         -DFABM_INSTITUTES="ersem;bb" -DFABM_ERSEM_BASE=$WORK_DIR/Github/ersem -DCMAKE_BUILD_TYPE=Release
#   cmake --build <build dir> -j 8
# Sources are found through $WORK_DIR (set once per machine in the login profile); no machine paths here.
cmake_minimum_required(VERSION 3.13)
project(fabm_box LANGUAGES Fortran)

if(NOT DEFINED ENV{WORK_DIR} OR "$ENV{WORK_DIR}" STREQUAL "")
  message(FATAL_ERROR "WORK_DIR is unset: the sources are found under $WORK_DIR/Github (set it in the login profile)")
endif()

# GOTM: only its ODE solver template (src/util/ode_solvers_template.F90) is included; no GOTM library is linked.
set(GOTM_BASE "$ENV{WORK_DIR}/Github/gotm/code" CACHE PATH "GOTM source (ODE solver template)")
if(NOT EXISTS "${GOTM_BASE}/src/util/ode_solvers_template.F90")
  message(FATAL_ERROR "GOTM_BASE=${GOTM_BASE} has no src/util/ode_solvers_template.F90")
endif()

# FABM compiled for the box host header (src/drivers/box/fabm_driver.h)
option(FABM_BOX_MUSE "MUSE bed columns on MPI ranks (benthic_model = 'muse')" OFF)
option(FABM_BOX_MUSE_FLUFF "Enable the optional MUSEFL02 box protocol" OFF)
if(FABM_BOX_MUSE)
  set(MUSE_SOURCE_DIR "$ENV{WORK_DIR}/Github/muse/src" CACHE PATH "MUSE engine sources")
endif()
if(FABM_BOX_MUSE_FLUFF)
  if(NOT FABM_BOX_MUSE)
    message(FATAL_ERROR "FABM_BOX_MUSE_FLUFF requires FABM_BOX_MUSE=ON")
  endif()
  get_filename_component(_muse_root "${MUSE_SOURCE_DIR}" DIRECTORY)
  foreach(_file src/sed_fluff.F90 src/fluff_column.inc src/fluff_laws.inc
                models/aggregate_count.F90 drivers/fluff_laws.py drivers/fluff_water.py)
    if(NOT EXISTS "${_muse_root}/${_file}")
      message(FATAL_ERROR "Missing MUSE fluff source: ${_file}")
    endif()
  endforeach()
  set(FABM_MUSE_BASE "${_muse_root}/models" CACHE PATH "MUSE FABM models")
  list(APPEND FABM_EXTRA_INSTITUTES muse)
  list(REMOVE_DUPLICATES FABM_EXTRA_INSTITUTES)
  set(FABM_EXTRA_INSTITUTES "${FABM_EXTRA_INSTITUTES}" CACHE STRING "Extra institutes" FORCE)
  set(BOX_FLUFF_PYTHON "python3" CACHE STRING "Python with PyYAML and netCDF4")
endif()
set(FABM_FORCED_HOST box)
add_subdirectory(${PROJECT_SOURCE_DIR}/../../.. fabm EXCLUDE_FROM_ALL)

# NetCDF-Fortran: the site module's variables if set, otherwise nf-config
if(DEFINED ENV{NETCDF_FORTRAN_INC} AND DEFINED ENV{NETCDF_FORTRAN_LIB})
  set(NETCDF_FORTRAN_INCLUDE "$ENV{NETCDF_FORTRAN_INC}" CACHE PATH "NetCDF-Fortran include directory")
  set(NETCDF_FORTRAN_LIBRARIES "-L$ENV{NETCDF_FORTRAN_LIB} -lnetcdff" CACHE STRING "NetCDF-Fortran link flags")
else()
  find_program(NF_CONFIG nf-config REQUIRED)
  execute_process(COMMAND ${NF_CONFIG} --includedir OUTPUT_VARIABLE _nfinc OUTPUT_STRIP_TRAILING_WHITESPACE)
  execute_process(COMMAND ${NF_CONFIG} --flibs OUTPUT_VARIABLE _nflibs OUTPUT_STRIP_TRAILING_WHITESPACE)
  set(NETCDF_FORTRAN_INCLUDE "${_nfinc}" CACHE PATH "NetCDF-Fortran include directory")
  set(NETCDF_FORTRAN_LIBRARIES "${_nflibs}" CACHE STRING "NetCDF-Fortran link flags")
endif()
message(STATUS "NetCDF-Fortran: ${NETCDF_FORTRAN_INCLUDE} | ${NETCDF_FORTRAN_LIBRARIES}")

add_executable(fabm_box
               main.F90
               box_shared.F90
               box_config.F90
               box_operator.F90
               box_bc.F90
               box_transport.F90
               box_fabm.F90
               box_output.F90)
separate_arguments(_nf_link UNIX_COMMAND "${NETCDF_FORTRAN_LIBRARIES}")
target_link_libraries(fabm_box PRIVATE fabm ${_nf_link})
set_property(TARGET fabm_box PROPERTY Fortran_MODULE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/modules)
# Record the run-time library directories (NetCDF, HDF5, compiler runtime) in the binary: batch jobs need not
# inherit LD_LIBRARY_PATH (PJM drops it even with -X)
set(_rpath ${CMAKE_Fortran_IMPLICIT_LINK_DIRECTORIES})
foreach(_lib IN LISTS _nf_link)
  if(_lib MATCHES "^-L(.+)")
    list(APPEND _rpath "${CMAKE_MATCH_1}")
  endif()
endforeach()
find_program(NC_CONFIG nc-config)
if(NC_CONFIG)
  execute_process(COMMAND ${NC_CONFIG} --libdir OUTPUT_VARIABLE _nclib OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
  execute_process(COMMAND ${NC_CONFIG} --libs OUTPUT_VARIABLE _nclibs OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
  list(APPEND _rpath "${_nclib}")
  separate_arguments(_nclibs UNIX_COMMAND "${_nclibs}")
  foreach(_lib IN LISTS _nclibs)
    if(_lib MATCHES "^-L(.+)")
      list(APPEND _rpath "${CMAKE_MATCH_1}")
    endif()
  endforeach()
endif()
# the library path of the build environment (site modules) completes the list (e.g. compiler libraries of NetCDF)
if(DEFINED ENV{LD_LIBRARY_PATH})
  string(REPLACE ":" ";" _ldp "$ENV{LD_LIBRARY_PATH}")
  list(APPEND _rpath ${_ldp})
endif()
list(REMOVE_DUPLICATES _rpath)
list(REMOVE_ITEM _rpath "")
set_target_properties(fabm_box PROPERTIES BUILD_RPATH "${_rpath}" INSTALL_RPATH "${_rpath}")
if(CMAKE_Fortran_COMPILER_ID MATCHES "Intel")
  # NetCDF built with the Intel compilers carries its own RUNPATH, which hides the executable's RPATH for its
  # dependencies; loading the Intel runtime from the executable first lets the loader reuse it
  target_link_options(fabm_box PRIVATE "-Wl,--no-as-needed" "-lirng" "-limf" "-lsvml" "-lintlc" "-Wl,--as-needed")
endif()
target_include_directories(fabm_box PRIVATE
                           "${CMAKE_CURRENT_BINARY_DIR}/modules"
                           "${GOTM_BASE}/src/util"
                           "${PROJECT_SOURCE_DIR}"
                           "${PROJECT_SOURCE_DIR}/../../../include"
                           "${NETCDF_FORTRAN_INCLUDE}")
# the Patankar schemes of the ODE template use (ncell, numc, numc) automatic arrays: keep them off the stack
if(CMAKE_Fortran_COMPILER_ID MATCHES "Intel")
  set_source_files_properties(box_fabm.F90 PROPERTIES COMPILE_OPTIONS "-heap-arrays")
elseif(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
  target_compile_options(fabm_box PRIVATE -ffree-line-length-none)
endif()

# jsasaki 2026-11-22: muse-ersem-box (TB-FVCOM box-ersem/docs/muse_ersem_box.md): the MUSE bed under every box, one
# MPI rank per bed column (benthic_model = 'muse'). Default OFF: the serial driver is unchanged. The MUSE sources are
# compiled from MUSE_SOURCE_DIR (default: the muse main checkout, src/) with the s51c6 build definitions; MUSE's module
# benthos_shared_laws (a superset of ERSEM's module of that name) is renamed in build-tree copies of the sources.
option(MUSE_DOM_CNP "Append semi-labile and refractory pore-water CNP to MUSE" OFF)
option(MUSE_GCLASS "Enable MUSE G-class hydrolysis and the OMm/ONm/OPm bed pools" OFF)
if(MUSE_GCLASS AND NOT FABM_BOX_MUSE)
  message(FATAL_ERROR "MUSE_GCLASS requires FABM_BOX_MUSE=ON")
endif()
if(FABM_BOX_MUSE)
  if(NOT EXISTS "${MUSE_SOURCE_DIR}/muse_engine.F90")
    message(FATAL_ERROR "MUSE_SOURCE_DIR=${MUSE_SOURCE_DIR} has no muse_engine.F90")
  endif()
  find_package(MPI REQUIRED COMPONENTS Fortran)
  # copies in the build tree with the module renamed (CMake's module scanner does not see preprocessor renames);
  # the MUSE source itself is never modified
  set(_muse_srcs)
  # jsasaki 2026-12-03: source unification: the rev53/rev54 engine adds o2law53 (module o2law53_config, used by sed_network_x)
  set(_muse_opt)
  if(EXISTS "${MUSE_SOURCE_DIR}/o2law53.F90")
    list(APPEND _muse_opt o2law53)
  endif()
  set(_fluff_src)
  if(EXISTS "${MUSE_SOURCE_DIR}/sed_fluff.F90")
    set(_fluff_src sed_fluff)
    foreach(_part laws column)
      set(_src sed_fluff)
      if(_part STREQUAL "column")
        set(_src muse_engine)
      endif()
      set(_inc "${MUSE_SOURCE_DIR}/fluff_${_part}.inc")
      set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${_inc}")
      set_property(SOURCE "${CMAKE_CURRENT_BINARY_DIR}/muse_src/${_src}.F90" APPEND PROPERTY OBJECT_DEPENDS "${_inc}")
    endforeach()
  endif()
  foreach(_f sed_grid sed_network_c benthos_shared_laws ${_muse_opt} sed_network_x sed_monolithic sed_transport mpb_migration
             ${_fluff_src} muse_engine)
    file(READ "${MUSE_SOURCE_DIR}/${_f}.F90" _txt)
    string(REPLACE "benthos_shared_laws" "muse_benthos_shared_laws" _txt "${_txt}")
    file(WRITE "${CMAKE_CURRENT_BINARY_DIR}/muse_src/${_f}.F90" "${_txt}")
    list(APPEND _muse_srcs "${CMAKE_CURRENT_BINARY_DIR}/muse_src/${_f}.F90")
    # jsasaki 2026-11-22: muse-ersem-box review r1 #10: every copied source re-triggers the configure step
    set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${MUSE_SOURCE_DIR}/${_f}.F90")
  endforeach()
  add_library(box_muse_engine STATIC ${_muse_srcs})
  target_compile_definitions(box_muse_engine PRIVATE S10M_F S46_B S46_F S46_OM4)
  set_property(TARGET box_muse_engine PROPERTY Fortran_MODULE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/modules_muse)
  add_dependencies(box_muse_engine fabm_models_ersem)
  target_include_directories(box_muse_engine PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/modules_muse"
                             $<TARGET_PROPERTY:fabm_models_ersem,INTERFACE_INCLUDE_DIRECTORIES>
                             # jsasaki 2026-12-11: MUSE's own include files (sed_monolithic.F90 includes camg54.inc
                             # since muse 81a48686); the copied sources are preprocessed in the build tree
                             "${MUSE_SOURCE_DIR}")
  # jsasaki 2026-11-22: near-anoxia: box_muse_recon.F90 (floored reconciliation scale; test tests/test_muse_recon.F90)
  target_sources(fabm_box PRIVATE box_muse_cfg.F90 box_muse_server.F90 box_muse_recon.F90 box_muse.F90)
  target_compile_definitions(fabm_box PRIVATE BOX_MUSE S10M_F S46_B S46_F S46_OM4)
  target_include_directories(fabm_box PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/modules_muse")
  target_link_libraries(fabm_box PRIVATE box_muse_engine fabm MPI::MPI_Fortran)
  message(STATUS "fabm_box: MUSE bed from ${MUSE_SOURCE_DIR}")
  # jsasaki 2026-11-23: TB-FVCOM box-ersem bed_spinup.md 5.2: the replay driver of one bed column (rank 0 replays a
  # recording, rank 1 runs the unchanged bed server)
  add_executable(box_muse_replay box_muse_cfg.F90 box_muse_server.F90 box_muse_replay.F90)
  target_compile_definitions(box_muse_replay PRIVATE BOX_MUSE S10M_F S46_B S46_F S46_OM4)
  target_include_directories(box_muse_replay PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/modules_muse")
  set_property(TARGET box_muse_replay PROPERTY Fortran_MODULE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/modules_replay)
  target_link_libraries(box_muse_replay PRIVATE box_muse_engine fabm MPI::MPI_Fortran)
  if(FABM_BOX_MUSE_FLUFF)
    target_compile_definitions(box_muse_engine PUBLIC FABM_BOX_MUSE_FLUFF)
    configure_file(fluff_paths.inc.in fluff_paths.inc @ONLY)
    foreach(_client fabm_box box_muse_replay)
      target_sources(${_client} PRIVATE box_fluff_protocol.F90)
      target_include_directories(${_client} PRIVATE "${CMAKE_CURRENT_BINARY_DIR}")
    endforeach()
  endif()
  if(MUSE_DOM_CNP)
    # PUBLIC propagates the network ABI to both clients, including their shared server and namelist.
    target_compile_definitions(box_muse_engine PUBLIC MUSE_DOM_CNP)
  endif()
  if(MUSE_GCLASS)
    # jsasaki 2026-12-14: the G2 triplet follows any optional pore-water classes in both clients.
    target_compile_definitions(box_muse_engine PUBLIC MUSE_GCLASS)
  endif()
  if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    target_compile_options(box_muse_engine PRIVATE -ffree-line-length-none)
    target_compile_options(box_muse_replay PRIVATE -ffree-line-length-none)
  endif()
endif()

if(CMAKE_INSTALL_PREFIX_INITIALIZED_TO_DEFAULT)
  set(CMAKE_INSTALL_PREFIX "$ENV{HOME}/local/fabm/box" CACHE PATH "Installation prefix" FORCE)
endif()
install(TARGETS fabm_box)
