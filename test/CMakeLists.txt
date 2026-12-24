# VolEsti (volume computation and sampling library)

# Copyright (c) 2012-2025 Vissarion Fisikopoulos
# Copyright (c) 2018-2025 Apostolos Chalkis
# Copyright (c) 2020-2025 Elias Tsigaridas

# Contributed and/or modified by Vaibhav Thakkar
# Contributed and/or modified by Ioannis Iakovidis
# Contributed and/or modified by Korakitis Angelos, as part of Google Summer of Code 2025 program.

# Licensed under GNU LGPL.3, see LICENCE file

CMAKE_MINIMUM_REQUIRED(VERSION 3.11)

project( VolEsti )

enable_testing()

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

# Locate Intel MKL root (in case it is enabled)

if (APPLE)
	set(MKLROOT /opt/intel/oneapi/mkl/latest)
elseif(UNIX)
	set(MKLROOT /opt/intel/oneapi/mkl/latest)
endif()


option(DISABLE_NLP_ORACLES "Disable non-linear oracles (used in collocation)" ON)
option(BUILTIN_EIGEN "Use eigen from ../external" OFF)
option(BUILTIN_AUTODIFF "Use autodiff from ../external" ON)
option(USE_MKL "Use MKL library to build eigen" OFF)

if(DISABLE_NLP_ORACLES)
  add_definitions(-DDISABLE_NLP_ORACLES)
else()
  find_library(IFOPT NAMES libifopt_core.so PATHS /usr/local/lib)
  find_library(IFOPT_IPOPT NAMES libifopt_ipopt.so PATHS /usr/local/lib)
  find_library(GMP NAMES libgmp.so PATHS /usr/lib/x86_64-linux-gnu /usr/lib/i386-linux-gnu)
  find_library(MPSOLVE NAMES libmps.so PATHS /usr/local/lib)
  find_library(PTHREAD NAMES libpthread.so PATHS /usr/lib/x86_64-linux-gnu /usr/lib/i386-linux-gnu)
  find_library(FFTW3 NAMES libfftw3.so.3 PATHS /usr/lib/x86_64-linux-gnu /usr/lib/i386-linux-gnu)

  if (NOT IFOPT)

    message(FATAL_ERROR "This program requires the ifopt library, and will not be compiled.")

  elseif (NOT GMP)

    message(FATAL_ERROR "This program requires the gmp library, and will not be compiled.")

  elseif (NOT MPSOLVE)

    message(FATAL_ERROR "This program requires the mpsolve library, and will not be compiled.")

  elseif (NOT FFTW3)

    message(FATAL_ERROR "This program requires the fftw3 library, and will not be compiled.")

  else()
    message(STATUS "Library ifopt found: ${IFOPT}")
    message(STATUS "Library gmp found: ${GMP}")
    message(STATUS "Library mpsolve found: ${MPSOLVE}")
    message(STATUS "Library fftw3 found:" ${FFTW3})

  endif(NOT IFOPT)

endif(DISABLE_NLP_ORACLES)

option(DISABLE_NLP_ORACLES "Disable non-linear oracles (used in collocation)" ON)

if(DISABLE_NLP_ORACLES)
  add_definitions(-DDISABLE_NLP_ORACLES)
else()
  find_library(IFOPT NAMES libifopt_core.so PATHS /usr/local/lib)
  find_library(IFOPT_IPOPT NAMES libifopt_ipopt.so PATHS /usr/local/lib)
  find_library(GMP NAMES libgmp.so PATHS /usr/lib/x86_64-linux-gnu /usr/lib/i386-linux-gnu)
  find_library(MPSOLVE NAMES libmps.so PATHS /usr/local/lib)
  find_library(PTHREAD NAMES libpthread.so PATHS /usr/lib/x86_64-linux-gnu /usr/lib/i386-linux-gnu)
  find_library(FFTW3 NAMES libfftw3.so.3 PATHS /usr/lib/x86_64-linux-gnu /usr/lib/i386-linux-gnu)

  if (NOT IFOPT)

    message(FATAL_ERROR "This program requires the ifopt library, and will not be compiled.")

  elseif (NOT GMP)

    message(FATAL_ERROR "This program requires the gmp library, and will not be compiled.")

  elseif (NOT MPSOLVE)

    message(FATAL_ERROR "This program requires the mpsolve library, and will not be compiled.")

  elseif (NOT FFTW3)

    message(FATAL_ERROR "This program requires the fftw3 library, and will not be compiled.")

  else()
    message(STATUS "Library ifopt found: ${IFOPT}")
    message(STATUS "Library gmp found: ${GMP}")
    message(STATUS "Library mpsolve found: ${MPSOLVE}")
    message(STATUS "Library fftw3 found:" ${FFTW3})

  endif(NOT IFOPT)

endif(DISABLE_NLP_ORACLES)

if(COMMAND cmake_policy)
       cmake_policy(SET CMP0003 NEW)
endif(COMMAND cmake_policy)

include("../external/cmake-files/Autodiff.cmake")
GetAutodiff()

include("../external/cmake-files/Eigen.cmake")
GetEigen()

include("../external/cmake-files/Spectra.cmake")
GetSpectra()

include("../external/cmake-files/Boost.cmake")
GetBoost()

include("../external/cmake-files/QD.cmake")
GetQD()

include("../external/cmake-files/SuiteSparse.cmake")
GetSuiteSparse()

include("../external/cmake-files/HiGHS.cmake")
GetHighs()

include("../external/cmake-files/JSON.cmake")
GetJSON()

# Code Coverage Configuration
add_library(coverage_config INTERFACE)

option(CODE_COVERAGE "Enable coverage reporting" OFF)
if(CODE_COVERAGE AND CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  # Add required flags (GCC & LLVM/Clang)
  target_compile_options(coverage_config INTERFACE
    -O1        # O0 (or no) optimization takes too much time and causes CircleCI test failure.
    -g         # generate debug info
    --coverage # sets all required flags
  )
  if(CMAKE_VERSION VERSION_GREATER_EQUAL 3.13)
    target_link_options(coverage_config INTERFACE --coverage)
  else()
    target_link_libraries(coverage_config INTERFACE --coverage)
  endif()
endif(CODE_COVERAGE AND CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")

if (BUILTIN_AUTODIFF)
    include_directories (BEFORE ../../external/_deps/Autodiff)
else ()
    include_directories(BEFORE /usr/local/include)
endif(BUILTIN_AUTODIFF)

set(CMAKE_EXPORT_COMPILE_COMMANDS "ON")

if (USE_MKL)
  find_library(BLAS NAMES libblas.so libblas.dylib PATHS /usr/local/Cellar/lapack/3.9.1_1/lib /usr/lib/x86_64-linux-gnu /usr/lib/i386-linux-gnu /usr/local/Cellar/openblas/0.3.15_1/lib /usr/lib)
  find_library(GFORTRAN NAME libgfortran.dylib PATHS /usr/local/Cellar/gcc/10.2.0_4/lib/gcc/10)
  find_library(LAPACK NAME liblapack.dylib PATHS /usr/lib)
  find_library(OPENMP NAME libiomp5.dylib PATHS /opt/intel/oneapi/compiler/2021.1.1/mac/compiler/lib)
  include_directories (BEFORE ${MKLROOT}/include)
  set(PROJECT_LIBS ${BLAS_LIBRARIES} ${LAPACK_LIBRARIES} ${GFORTRAN_LIBRARIES})
  set(MKL_LINK "-L${MKLROOT}/lib -Wl,-rpath,${MKLROOT}/lib -lmkl_intel_ilp64 -lmkl_sequential -lmkl_core -lpthread -lm -ldl")
  add_definitions(-DEIGEN_USE_MKL_ALL)
else()
  set(MKL_LINK "")
endif(USE_MKL)

include_directories (BEFORE ../external)
include_directories (BEFORE ../include)
include_directories (BEFORE ../include/matrix_operations)

#for Eigen
if (${CMAKE_VERSION} VERSION_LESS "3.12.0")
  add_compile_options(-D "EIGEN_NO_DEBUG")
else ()
  add_compile_definitions("EIGEN_NO_DEBUG")
endif ()

add_definitions(${CMAKE_CXX_FLAGS} "-g")  # enable debuger
#add_definitions(${CMAKE_CXX_FLAGS} "-Wint-in-bool-context")
#add_definitions(${CMAKE_CXX_FLAGS} "-Wall")

add_definitions(${CMAKE_CXX_FLAGS} "-O3")  # optimization of the compiler
set(CMAKE_CXX_STANDARD 17)  #enable the c++17 support needed by autodiff
#add_definitions(${CXX_COVERAGE_COMPILE_FLAGS} "-lgsl")
add_definitions(${CXX_COVERAGE_COMPILE_FLAGS} "-lm")
add_definitions(${CXX_COVERAGE_COMPILE_FLAGS} "-ldl")
add_definitions(${CXX_COVERAGE_COMPILE_FLAGS} "-DBOOST_NO_AUTO_PTR")
add_definitions(${CMAKE_CXX_FLAGS} "-DMKL_ILP64")
#add_definitions(${CXX_COVERAGE_COMPILE_FLAGS} "-lgslcblas")
#add_definitions( "-O3 -lgsl -lm -ldl -lgslcblas" )

add_executable (new_volume_example new_volume_example.cpp)
add_executable (benchmarks_sob benchmarks_sob.cpp)
add_executable (benchmarks_cg benchmarks_cg.cpp)
add_executable (benchmarks_cb benchmarks_cb.cpp)
add_executable (benchmark_lporacles benchmark_lporacles.cpp)

add_library(test_main OBJECT test_main.cpp)

add_executable (mcmc_diagnostics_test mcmc_diagnostics_test.cpp $<TARGET_OBJECTS:test_main>)
add_test(NAME test_psrf COMMAND mcmc_diagnostics_test -tc=psrf)
add_test(NAME test_univariate_psrf COMMAND mcmc_diagnostics_test -tc=univariate_psrf)
add_test(NAME test_interval_psrf COMMAND mcmc_diagnostics_test -tc=interval_psrf)
add_test(NAME test_ess COMMAND mcmc_diagnostics_test -tc=ess)
add_test(NAME test_geweke COMMAND mcmc_diagnostics_test -tc=geweke)
add_test(NAME test_raftery COMMAND mcmc_diagnostics_test -tc=raftery)

add_executable (sampling_test sampling_test.cpp $<TARGET_OBJECTS:test_main>)
add_test(NAME test_dikin COMMAND sampling_test -tc=dikin)
add_test(NAME test_john COMMAND sampling_test -tc=john)
add_test(NAME test_vaidya COMMAND sampling_test -tc=vaidya)
add_test(NAME test_ellipsoid_walks_seed COMMAND sampling_test -tc=ellipsoid_walks_seed)
add_test(NAME test_brdhr COMMAND sampling_test -tc=brdhr)
add_test(NAME test_bcdhr COMMAND sampling_test -tc=bcdhr)
add_test(NAME test_grdhr COMMAND sampling_test -tc=grdhr)
add_test(NAME test_gbaw COMMAND sampling_test -tc=gbaw)
add_test(NAME test_ghmc COMMAND sampling_test -tc=ghmc)
add_test(NAME test_gabw COMMAND sampling_test -tc=gabw)
add_test(NAME test_exponential_hmc COMMAND sampling_test -tc=exponential_hmc)
add_test(NAME test_sparse COMMAND sampling_test -tc=sparse)

add_executable (gaussian_far_from_mode_test gaussian_far_from_mode_test.cpp $<TARGET_OBJECTS:test_main>)
add_test(NAME test_truncated_gaussian COMMAND gaussian_far_from_mode_test -tc=truncated_gaussian)
add_test(NAME test_gaussian_far_hit_and_run COMMAND gaussian_far_from_mode_test -tc=far_hit_and_run)
add_test(NAME test_gaussian_far_ball_walk COMMAND gaussian_far_from_mode_test -tc=far_ball_walk)
# a regression hangs; fail it instead
set_tests_properties(test_truncated_gaussian test_gaussian_far_hit_and_run
                     test_gaussian_far_ball_walk PROPERTIES TIMEOUT 120)

add_executable (shake_and_bake_test shake_and_bake_test.cpp $<TARGET_OBJECTS:test_main>)
add_test(NAME test_shake_and_bake COMMAND shake_and_bake_test -tc=shake_and_bake)

add_executable (mmcs_test mmcs_test.cpp $<TARGET_OBJECTS:test_main>)
add_test(NAME test_mmcs COMMAND mmcs_test -tc=mmcs)

add_executable (billiard_shake_and_bake_test billiard_shake_and_bake_test.cpp $<TARGET_OBJECTS:test_main>)
add_test(NAME test_billiard_shake_and_bake COMMAND billiard_shake_and_bake_test -tc=billiard_shake_and_bake)

add_executable (ode_solvers_test ode_solvers_test.cpp $<TARGET_OBJECTS:test_main>)
add_test(NAME ode_solvers_test_first_order
        COMMAND ode_solvers_test -tc=first_order)
add_test(NAME ode_solvers_test_second_order
        COMMAND ode_solvers_test -tc=second_order)

add_executable (root_finders_test root_finders_test.cpp $<TARGET_OBJECTS:test_main>)
add_test(NAME root_finders_test_root_finders
        COMMAND root_finders_test -tc=root_finders)

#add_executable (benchmarks_crhmc benchmarks_crhmc.cpp )
#add_executable (benchmarks_crhmc_sampling benchmarks_crhmc_sampling.cpp )

add_executable (crhmc_polytope_preparation_test crhmc_polytope_preparation_test.cpp  $<TARGET_OBJECTS:test_main>)
add_test(NAME crhmc_polytope_test_preparation
        COMMAND crhmc_polytope_preparation_test -tc=test_preparation_crhmc)
add_test(NAME crhmc_test_fixed_vars
        COMMAND crhmc_polytope_preparation_test -tc=test_fixed_vars_crhmc)
add_test(NAME crhmc_test_dep_vars
        COMMAND crhmc_polytope_preparation_test -tc=test_dep_vars_crhmc)
add_test(NAME crhmc_test_center_computation
        COMMAND crhmc_polytope_preparation_test -tc=test_center_computation)

add_executable (boundary_oracles_test boundary_oracles_test.cpp $<TARGET_OBJECTS:test_main>)
add_test(NAME boundary_oracles_test_h_poly_oracles
  COMMAND boundary_oracles_test -tc=h_poly_oracles)

add_executable (volume_sob_hpolytope volume_sob_hpolytope.cpp $<TARGET_OBJECTS:test_main>)
add_test(NAME volume_sob_hpolytope_cube COMMAND volume_sob_hpolytope -tc=cube)
add_test(NAME volume_sob_hpolytope_cross COMMAND volume_sob_hpolytope -tc=cross)
add_test(NAME volume_sob_hpolytope_birkhoff COMMAND volume_sob_hpolytope -tc=birk)
add_test(NAME volume_sob_hpolytope_prod_simplex COMMAND volume_sob_hpolytope -tc=prod_simplex)
add_test(NAME volume_sob_hpolytope_simplex COMMAND volume_sob_hpolytope -tc=simplex)
add_test(NAME volume_sob_hpolytope_skinny_cube COMMAND volume_sob_hpolytope -tc=skinny_cube)
add_test(NAME volume_sob_hpolytope_cube_overflow COMMAND volume_sob_hpolytope -tc=cube_overflow)
set_property(TEST volume_sob_hpolytope_cube_overflow PROPERTY TIMEOUT 1)

add_executable (billiard_ball_intersection_test billiard_ball_intersection_test.cpp $<TARGET_OBJECTS:test_main>)
add_test(NAME billiard_ball_intersection_containment
  COMMAND billiard_ball_intersection_test -tc=abw_ball_containment)
add_test(NAME billiard_zonotope_intersection_containment
  COMMAND billiard_ball_intersection_test -tc=abw_zonotope_containment)
add_test(NAME billiard_ball_intersection_cb_exact
  COMMAND billiard_ball_intersection_test -tc=cb_abw_exact)
add_test(NAME billiard_ball_intersection_sob_exact
  COMMAND billiard_ball_intersection_test -tc=sob_abw_exact)

add_executable (hpolytope_edge_cases_test hpolytope_edge_cases_test.cpp $<TARGET_OBJECTS:test_main>)
add_test(NAME hpolytope_edge_cases_zero_rows COMMAND hpolytope_edge_cases_test -tc=zero_rows)
add_test(NAME hpolytope_edge_cases_inner_ball_failure COMMAND hpolytope_edge_cases_test -tc=inner_ball_failure)
add_test(NAME hpolytope_edge_cases_set_interior_point COMMAND hpolytope_edge_cases_test -tc=set_interior_point)
add_test(NAME hpolytope_edge_cases_sob_small_radius COMMAND hpolytope_edge_cases_test -tc=sob_small_radius)
add_test(NAME hpolytope_edge_cases_sob_inner_ball_failure COMMAND hpolytope_edge_cases_test -tc=sob_inner_ball_failure)
add_test(NAME hpolytope_edge_cases_cb_cg_inner_ball_failure COMMAND hpolytope_edge_cases_test -tc=cb_cg_inner_ball_failure)
add_test(NAME hpolytope_edge_cases_cg_zero_row COMMAND hpolytope_edge_cases_test -tc=cg_zero_row)

# Same tests without HiGHS: the inner-ball failure path differs (the
# Octave binding builds this way)
add_executable (hpolytope_edge_cases_test_no_highs hpolytope_edge_cases_test.cpp $<TARGET_OBJECTS:test_main>)
target_compile_definitions(hpolytope_edge_cases_test_no_highs PRIVATE DISABLE_HIGHS)
add_test(NAME hpolytope_edge_cases_no_highs_zero_rows COMMAND hpolytope_edge_cases_test_no_highs -tc=zero_rows)
add_test(NAME hpolytope_edge_cases_no_highs_inner_ball_failure COMMAND hpolytope_edge_cases_test_no_highs -tc=inner_ball_failure)
add_test(NAME hpolytope_edge_cases_no_highs_set_interior_point COMMAND hpolytope_edge_cases_test_no_highs -tc=set_interior_point)
add_test(NAME hpolytope_edge_cases_no_highs_sob_small_radius COMMAND hpolytope_edge_cases_test_no_highs -tc=sob_small_radius)
add_test(NAME hpolytope_edge_cases_no_highs_sob_inner_ball_failure COMMAND hpolytope_edge_cases_test_no_highs -tc=sob_inner_ball_failure)
add_test(NAME hpolytope_edge_cases_no_highs_cb_cg_inner_ball_failure COMMAND hpolytope_edge_cases_test_no_highs -tc=cb_cg_inner_ball_failure)
add_test(NAME hpolytope_edge_cases_no_highs_cg_zero_row COMMAND hpolytope_edge_cases_test_no_highs -tc=cg_zero_row)

add_executable (standalone_headers_test standalone_headers_test.cpp $<TARGET_OBJECTS:test_main>)
target_compile_definitions(standalone_headers_test PRIVATE DISABLE_HIGHS)
add_test(NAME standalone_headers_accelerated_billiard COMMAND standalone_headers_test -tc=accelerated_billiard)

add_executable (crhmc_volume_edge_cases_test crhmc_volume_edge_cases_test.cpp $<TARGET_OBJECTS:test_main>)
add_test(NAME crhmc_volume_edge_cases_inner_ball_failure COMMAND crhmc_volume_edge_cases_test -tc=crhmc_inner_ball_failure)

add_executable (interrupt_hook_test interrupt_hook_test.cpp $<TARGET_OBJECTS:test_main>)
add_test(NAME interrupt_hook_called_once_per_step COMMAND interrupt_hook_test -tc=hook_called_once_per_step)
add_test(NAME interrupt_hook_interrupt COMMAND interrupt_hook_test -tc=interrupt)

add_executable (volume_sob_vpolytope volume_sob_vpolytope.cpp $<TARGET_OBJECTS:test_main>)
add_test(NAME volume_sob_vpolytope_cube COMMAND volume_sob_vpolytope -tc=cube)
add_test(NAME volume_sob_vpolytope_cross COMMAND volume_sob_vpolytope -tc=cross)
add_test(NAME volume_sob_vpolytope_simplex COMMAND volume_sob_vpolytope -tc=simplex)

add_executable (volume_cg_hpolytope volume_cg_hpolytope.cpp $<TARGET_OBJECTS:test_main>)
add_test(NAME volume_cg_hpolytope_cube COMMAND volume_cg_hpolytope -tc=cube)
add_test(NAME volume_cg_hpolytope_cross COMMAND volume_cg_hpolytope -tc=cross)
add_test(NAME volume_cg_hpolytope_birkhoff COMMAND volume_cg_hpolytope -tc=birk)
add_test(NAME volume_cg_hpolytope_prod_simplex COMMAND volume_cg_hpolytope -tc=prod_simplex)
add_test(NAME volume_cg_hpolytope_simplex COMMAND volume_cg_hpolytope -tc=simplex)
add_test(NAME volume_cg_hpolytope_skinny_cube COMMAND volume_cg_hpolytope -tc=skinny_cube)
add_test(NAME volume_cg_hpolytope_sparse_simplex COMMAND volume_cg_hpolytope -tc=sparse_simplex)

add_executable (volume_cg_vpolytope volume_cg_vpolytope.cpp $<TARGET_OBJECTS:test_main>)
add_test(NAME volume_cg_vpolytope_cube COMMAND volume_cg_vpolytope -tc=cube)
add_test(NAME volume_cg_vpolytope_cross COMMAND volume_cg_vpolytope -tc=cross)
add_test(NAME volume_cg_vpolytope_simplex COMMAND volume_cg_vpolytope -tc=simplex)

add_executable (volume_cb_hpolytope volume_cb_hpolytope.cpp $<TARGET_OBJECTS:test_main>)
add_test(NAME volume_cb_hpolytope_cube COMMAND volume_cb_hpolytope -tc=cube)
add_test(NAME volume_cb_hpolytope_cross COMMAND volume_cb_hpolytope -tc=cross)
add_test(NAME volume_cb_hpolytope_birkhoff COMMAND volume_cb_hpolytope -tc=birk)
add_test(NAME volume_cb_hpolytope_prod_simplex COMMAND volume_cb_hpolytope -tc=prod_simplex)
add_test(NAME volume_cb_hpolytope_simplex COMMAND volume_cb_hpolytope -tc=simplex)
add_test(NAME volume_cb_hpolytope_skinny_cube COMMAND volume_cb_hpolytope -tc=skinny_cube)

add_executable (volume_cb_vpolytope volume_cb_vpolytope.cpp $<TARGET_OBJECTS:test_main>)
add_test(NAME volume_cb_vpolytope_cube COMMAND volume_cb_vpolytope -tc=cube)
add_test(NAME volume_cb_vpolytope_cross COMMAND volume_cb_vpolytope -tc=cross)
add_test(NAME volume_cb_vpolytope_simplex COMMAND volume_cb_vpolytope -tc=simplex)

add_executable (volume_cb_zonotopes volume_cb_zonotopes.cpp $<TARGET_OBJECTS:test_main>)
add_test(NAME volume_cb_zonotopes_uniform_zonotopes
          COMMAND volume_cb_zonotopes -tc=uniform_zonotopes)

add_executable (volume_cb_vpoly_intersection_vpoly volume_cb_vpoly_intersection_vpoly.cpp $<TARGET_OBJECTS:test_main>)
add_test(NAME volume_cb_vpoly_intersection_vpoly_random_vpoly_sphere
          COMMAND volume_cb_vpoly_intersection_vpoly -tc=random_vpoly_sphere)

add_executable (rounding_test rounding_test.cpp $<TARGET_OBJECTS:test_main>)
add_test(NAME test_round_min_ellipsoid
          COMMAND rounding_test -tc=round_min_ellipsoid)
add_test(NAME test_round_max_ellipsoid
          COMMAND rounding_test -tc=round_max_ellipsoid)
add_test(NAME test_round_svd
          COMMAND rounding_test -tc=round_svd)
add_test(NAME test_round_log_barrier_test
          COMMAND rounding_test -tc=round_log_barrier_test)
add_test(NAME round_max_ellipsoid_sparse
          COMMAND rounding_test -tc=round_max_ellipsoid_sparse)
add_test(NAME round_volumetric_barrier_test
          COMMAND rounding_test -tc=round_volumetric_barrier_test)
add_test(NAME round_vaidya_barrier_test
          COMMAND rounding_test -tc=round_vaidya_barrier_test)
add_test(NAME round_sparse_test
          COMMAND rounding_test -tc=round_sparse)



add_executable (logconcave_sampling_test logconcave_sampling_test.cpp $<TARGET_OBJECTS:test_main>)
add_test(NAME logconcave_sampling_test_hmc
        COMMAND logconcave_sampling_test -tc=hmc)
add_test(NAME logconcave_sampling_test_uld
        COMMAND logconcave_sampling_test -tc=uld)
add_test(NAME logconcave_sampling_test_exponential_biomass_sampling
        COMMAND logconcave_sampling_test -tc=exponential_biomass_sampling)
add_test(NAME logconcave_sampling_test_nuts_hmc_truncated
        COMMAND logconcave_sampling_test -tc=benchmark_nuts_hmc_truncated)
add_test(NAME logconcave_sampling_test_nuts_hmc
        COMMAND logconcave_sampling_test -tc=benchmark_nuts_hmc)



add_executable (crhmc_sampling_test crhmc_sampling_test.cpp $<TARGET_OBJECTS:test_main>)
add_test(NAME crhmc_sampling_test_crhmc
        COMMAND crhmc_sampling_test -tc=crhmc)
add_test(NAME crhmc_test_polytope_sampling
        COMMAND crhmc_sampling_test -tc=test_polytope_sampling_crhmc)
add_test(NAME crhmc_test_sparse_sampling
        COMMAND crhmc_sampling_test -tc=test_sampling_sparse_problem)
add_executable (simple_mc_integration simple_mc_integration.cpp $<TARGET_OBJECTS:test_main>)
add_test(NAME simple_mc_integration_over_limits
        COMMAND simple_mc_integration -tc=rectangle)
add_test(NAME simple_mc_integration_over_cubes
        COMMAND simple_mc_integration -tc=cube)
add_test(NAME simple_mc_integration_over_simplices
        COMMAND simple_mc_integration -tc=simplex)
add_test(NAME simple_mc_integration_over_product_simplices
    COMMAND simple_mc_integration -tc=prod_simplex)
add_test(NAME simple_mc_integration_over_cross_polytopes
    COMMAND simple_mc_integration -tc=cross)
add_test(NAME simple_mc_integration_over_birkhoff_polytopes
    COMMAND simple_mc_integration -tc=birkhoff)

add_executable (order_polytope order_polytope.cpp $<TARGET_OBJECTS:test_main>)
add_test(NAME order_polytope_basics COMMAND order_polytope -tc=basics)
add_test(NAME order_polytope_line_intersect COMMAND order_polytope -tc=line_intersect)
add_test(NAME order_polytope_reflection COMMAND order_polytope -tc=reflection)
add_test(NAME order_polytope_vec_mult COMMAND order_polytope -tc=vec_mult)

add_executable (matrix_sampling_test sampling_correlation_matrices_test.cpp $<TARGET_OBJECTS:test_main>)
add_test(NAME test_corre_spectra_classes COMMAND matrix_sampling_test -tc=corre_spectra)
add_test(NAME test_new_ball_uniform COMMAND matrix_sampling_test -tc=new_ball_uniform)
add_test(NAME test_new_billiard_uniform COMMAND matrix_sampling_test -tc=new_billiard_uniform)
add_test(NAME test_new_accelerated_billiard_uniform COMMAND matrix_sampling_test -tc=new_accelerated_billiard_uniform)
add_test(NAME test_new_ball_uniform_MT COMMAND matrix_sampling_test -tc=new_ball_uniform_MT)
add_test(NAME test_new_rdhr_uniform_MT COMMAND matrix_sampling_test -tc=new_rdhr_uniform_MT)
add_test(NAME test_new_billiard_uniform_MT COMMAND matrix_sampling_test -tc=new_billiard_uniform_MT)
add_test(NAME test_new_accelerated_billiard_uniform_MT COMMAND matrix_sampling_test -tc=new_accelerated_billiard_uniform_MT)

add_executable (test_internal_points test_internal_points.cpp $<TARGET_OBJECTS:test_main>)
add_test(NAME test_max_ball
          COMMAND test_internal_points -tc=test_max_ball)
add_test(NAME test_feasibility_point
          COMMAND test_internal_points -tc=test_feasibility_point)
add_test(NAME test_analytic_center
          COMMAND test_internal_points -tc=test_analytic_center)
add_test(NAME test_max_ball_sparse
          COMMAND test_internal_points -tc=test_max_ball_sparse)
add_test(NAME test_volumetric_center
          COMMAND test_internal_points -tc=test_volumetric_center)
add_test(NAME test_vaidya_center
          COMMAND test_internal_points -tc=test_vaidya_center)

add_executable (full_dimensional_polytope_test full_dimensional_polytope_test.cpp $<TARGET_OBJECTS:test_main>)
add_test(NAME full_dimensional_polytope_canonical_simplex
          COMMAND full_dimensional_polytope_test -tc=full_dimensional_polytope_canonical_simplex)
add_test(NAME full_dimensional_polytope_simple_feasible
          COMMAND full_dimensional_polytope_test -tc=full_dimensional_polytope_simple_feasible)
add_test(NAME full_dimensional_polytope_line_segment
          COMMAND full_dimensional_polytope_test -tc=full_dimensional_polytope_line_segment)
add_test(NAME full_dimensional_polytope_high_dimensional
          COMMAND full_dimensional_polytope_test -tc=full_dimensional_polytope_high_dimensional)
add_test(NAME full_dimensional_polytope_multiple_constraints
          COMMAND full_dimensional_polytope_test -tc=full_dimensional_polytope_multiple_constraints)
add_test(NAME full_dimensional_polytope_hypercube_intersection
          COMMAND full_dimensional_polytope_test -tc=full_dimensional_polytope_hypercube_intersection)
add_test(NAME full_dimensional_polytope_sparse_constraint
          COMMAND full_dimensional_polytope_test -tc=full_dimensional_polytope_sparse_constraint)
add_executable (simplexintersectball_test simplexintersectball_test.cpp $<TARGET_OBJECTS:test_main>)
add_test(NAME simplexintersectball_basic_membership
          COMMAND simplexintersectball_test -tc=simplexintersectball_basic_membership)
add_test(NAME simplexintersectball_line_intersection
          COMMAND simplexintersectball_test -tc=simplexintersectball_line_intersection)
add_test(NAME simplexintersectball_3d_tetrahedron_membership
          COMMAND simplexintersectball_test -tc=simplexintersectball_3d_tetrahedron_membership)
add_test(NAME simplexintersectball_3d_tetrahedron_gc_intersection
          COMMAND simplexintersectball_test -tc=simplexintersectball_3d_tetrahedron_gc_intersection)
add_test(NAME simplexintersectball_3d_tetrahedron_gc_intersection_positive
          COMMAND simplexintersectball_test -tc=simplexintersectball_3d_tetrahedron_gc_intersection_positive)
add_test(NAME simplexintersectball_incremental_rotation_matches_fresh
          COMMAND simplexintersectball_test -tc=simplexintersectball_incremental_rotation_matches_fresh)
add_test(NAME simplexintersectball_3d_tetrahedron_gc_all_roots
          COMMAND simplexintersectball_test -tc=simplexintersectball_3d_tetrahedron_gc_all_roots)
add_test(NAME simplexintersectball_3d_tetrahedron_reflection
          COMMAND simplexintersectball_test -tc=simplexintersectball_3d_tetrahedron_reflection)
add_test(NAME full_dimensional_polytope_orthogonality
          COMMAND full_dimensional_polytope_test -tc=full_dimensional_polytope_orthogonality)
add_test(NAME full_dimensional_polytope_infeasible
          COMMAND full_dimensional_polytope_test -tc=full_dimensional_polytope_infeasible)
add_test(NAME full_dimensional_polytope_badly_scaled_rows
          COMMAND full_dimensional_polytope_test -tc=full_dimensional_polytope_badly_scaled_rows)

add_executable(test_highs test_highs.cpp $<TARGET_OBJECTS:test_main>)
add_test(NAME test_small_lp COMMAND test_highs -tc=test_small_lp)          
add_test(NAME test_infeasible_lp COMMAND test_highs -tc=test_infeasible_lp)  
add_test(NAME test_unbounded_lp COMMAND test_highs -tc=test_unbounded_lp)  
add_test(NAME test_max_inner_ball_lp COMMAND test_highs -tc=test_max_inner_ball_lp)  
   
add_executable(test_solve_lp lp_oracles/test_solve_lp.cpp $<TARGET_OBJECTS:test_main>)
target_include_directories(test_solve_lp PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
add_test(NAME test_chebychev_cube COMMAND test_solve_lp -tc=test_chebychev_cube)
add_test(NAME test_intersection COMMAND test_solve_lp -tc=test_intersection)

add_executable(test_vpolyoracles lp_oracles/test_vpolyoracles.cpp $<TARGET_OBJECTS:test_main>)
target_include_directories(test_vpolyoracles PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
add_test(NAME test_v_membership COMMAND test_vpolyoracles -tc=test_membership)
add_test(NAME test_v_line_intersection COMMAND test_vpolyoracles -tc=test_line_intersection)

add_executable(test_zpolyoracles lp_oracles/test_zpolyoracles.cpp $<TARGET_OBJECTS:test_main>)
target_include_directories(test_zpolyoracles PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
add_test(NAME test_z_membership COMMAND test_zpolyoracles -tc=test_membership)
add_test(NAME test_z_line_intersection COMMAND test_zpolyoracles -tc=test_line_intersection)
add_test(NAME test_z_float_zonotope COMMAND test_zpolyoracles -tc=test_float_zonotope)

add_executable(simplification_test simplification_test.cpp $<TARGET_OBJECTS:test_main>)
add_test(NAME simplification_simplex COMMAND simplification_test -tc=simplex)
add_test(NAME simplification_redundant_cube COMMAND simplification_test -tc=redundant_cube)
add_test(NAME simplification_pinned_variables COMMAND simplification_test -tc=pinned_variables)
add_test(NAME simplification_keep_facets COMMAND simplification_test -tc=keep_facets)
add_test(NAME simplification_dependent_equalities COMMAND simplification_test -tc=dependent_equalities)
add_test(NAME simplification_zero_reduction_passes COMMAND simplification_test -tc=zero_reduction_passes)
add_test(NAME simplification_nan_bound_rejected COMMAND simplification_test -tc=nan_bound_rejected)
add_test(NAME simplification_implicit_equality_rows COMMAND simplification_test -tc=implicit_equality_rows)
add_test(NAME simplification_infeasible_pinned_variable COMMAND simplification_test -tc=infeasible_pinned_variable)
add_test(NAME simplification_time_limit COMMAND simplification_test -tc=time_limit)

set(ADDITIONAL_FLAGS "-march=native -DSIMD_LEN=0 -DTIME_KEEPING")

#set_target_properties(benchmarks_crhmc
#                              PROPERTIES COMPILE_FLAGS ${ADDITIONAL_FLAGS})
#set_target_properties(benchmarks_crhmc_sampling
#															PROPERTIES COMPILE_FLAGS ${ADDITIONAL_FLAGS})
set_target_properties(crhmc_polytope_preparation_test
                              PROPERTIES COMPILE_FLAGS ${ADDITIONAL_FLAGS})
set_target_properties(crhmc_sampling_test
                              PROPERTIES COMPILE_FLAGS ${ADDITIONAL_FLAGS})

TARGET_LINK_LIBRARIES(new_volume_example highs::highs ${MKL_LINK} coverage_config)
TARGET_LINK_LIBRARIES(new_volume_example highs::highs coverage_config)
TARGET_LINK_LIBRARIES(volume_sob_hpolytope highs::highs coverage_config)
TARGET_LINK_LIBRARIES(billiard_ball_intersection_test highs::highs coverage_config)
TARGET_LINK_LIBRARIES(volume_sob_vpolytope highs::highs coverage_config)
TARGET_LINK_LIBRARIES(volume_cg_hpolytope highs::highs coverage_config)
TARGET_LINK_LIBRARIES(volume_cg_vpolytope highs::highs coverage_config)
TARGET_LINK_LIBRARIES(volume_cb_hpolytope highs::highs coverage_config)
TARGET_LINK_LIBRARIES(volume_cb_vpolytope highs::highs coverage_config)
TARGET_LINK_LIBRARIES(volume_cb_zonotopes highs::highs coverage_config)
TARGET_LINK_LIBRARIES(volume_cb_vpoly_intersection_vpoly highs::highs coverage_config)
TARGET_LINK_LIBRARIES(volume_cb_vpoly_intersection_vpoly highs::highs ${MKL_LINK} coverage_config)
TARGET_LINK_LIBRARIES(rounding_test highs::highs ${MKL_LINK} coverage_config)
TARGET_LINK_LIBRARIES(mcmc_diagnostics_test highs::highs ${MKL_LINK} coverage_config)
TARGET_LINK_LIBRARIES(sampling_test highs::highs ${MKL_LINK} coverage_config)
TARGET_LINK_LIBRARIES(gaussian_far_from_mode_test highs::highs coverage_config)
TARGET_LINK_LIBRARIES(billiard_shake_and_bake_test highs::highs ${MKL_LINK} coverage_config)
TARGET_LINK_LIBRARIES(shake_and_bake_test highs::highs ${MKL_LINK} coverage_config)
TARGET_LINK_LIBRARIES(mmcs_test highs::highs ${MKL_LINK} coverage_config)
TARGET_LINK_LIBRARIES(benchmarks_sob highs::highs ${MKL_LINK} coverage_config)
TARGET_LINK_LIBRARIES(benchmarks_cg highs::highs ${MKL_LINK} coverage_config)
TARGET_LINK_LIBRARIES(benchmarks_cb highs::highs ${MKL_LINK} coverage_config)
TARGET_LINK_LIBRARIES(benchmark_lporacles highs::highs ${MKL_LINK} coverage_config)
#TARGET_LINK_LIBRARIES(benchmarks_crhmc_sampling highs::highs ${MKL_LINK} QD_LIB coverage_config)
#TARGET_LINK_LIBRARIES(benchmarks_crhmc highs::highs ${MKL_LINK} QD_LIB  coverage_config)
TARGET_LINK_LIBRARIES(simple_mc_integration highs::highs ${MKL_LINK} coverage_config)
TARGET_LINK_LIBRARIES(ode_solvers_test highs::highs ${IFOPT} ${IFOPT_IPOPT} ${PTHREAD} ${GMP} ${MPSOLVE} ${FFTW3} ${MKL_LINK} QD_LIB coverage_config)
TARGET_LINK_LIBRARIES(boundary_oracles_test highs::highs ${IFOPT} ${IFOPT_IPOPT} ${PTHREAD} ${GMP} ${MPSOLVE} ${FFTW3} ${MKL_LINK} coverage_config)
TARGET_LINK_LIBRARIES(root_finders_test highs::highs ${PTHREAD} ${GMP} ${MPSOLVE} ${FFTW3} ${MKL_LINK} coverage_config)
TARGET_LINK_LIBRARIES(crhmc_polytope_preparation_test highs::highs ${PTHREAD} ${GMP} ${MPSOLVE} ${FFTW3} ${MKL_LINK} QD_LIB coverage_config)
TARGET_LINK_LIBRARIES(logconcave_sampling_test highs::highs ${IFOPT} ${IFOPT_IPOPT} ${PTHREAD} ${GMP} ${MPSOLVE} ${FFTW3} ${MKL_LINK} coverage_config)
TARGET_LINK_LIBRARIES(crhmc_sampling_test highs::highs ${IFOPT} ${IFOPT_IPOPT} ${PTHREAD} ${GMP} ${MPSOLVE} ${FFTW3} ${MKL_LINK} QD_LIB coverage_config)
TARGET_LINK_LIBRARIES(order_polytope highs::highs coverage_config)
TARGET_LINK_LIBRARIES(matrix_sampling_test highs::highs ${MKL_LINK} coverage_config)
TARGET_LINK_LIBRARIES(test_internal_points highs::highs ${MKL_LINK} coverage_config)
TARGET_LINK_LIBRARIES(hpolytope_edge_cases_test highs::highs ${MKL_LINK} coverage_config)
TARGET_LINK_LIBRARIES(hpolytope_edge_cases_test_no_highs ${MKL_LINK} coverage_config)
TARGET_LINK_LIBRARIES(interrupt_hook_test highs::highs ${MKL_LINK} coverage_config)
TARGET_LINK_LIBRARIES(standalone_headers_test ${MKL_LINK} coverage_config)
TARGET_LINK_LIBRARIES(crhmc_volume_edge_cases_test highs::highs ${PTHREAD} ${GMP} ${MPSOLVE} ${FFTW3} ${MKL_LINK} QD_LIB coverage_config)
find_package(LAPACK REQUIRED)
find_package(BLAS REQUIRED)
TARGET_LINK_LIBRARIES(full_dimensional_polytope_test highs::highs ${SUITESPARSE_LIBRARIES} ${LAPACK_LIBRARIES} ${BLAS_LIBRARIES} ${MKL_LINK} coverage_config)
TARGET_LINK_LIBRARIES(test_highs highs::highs coverage_config)
TARGET_LINK_LIBRARIES(test_solve_lp highs::highs coverage_config)
TARGET_LINK_LIBRARIES(test_vpolyoracles highs::highs coverage_config)
TARGET_LINK_LIBRARIES(test_zpolyoracles highs::highs coverage_config)
TARGET_LINK_LIBRARIES(simplification_test highs::highs nlohmann_json::nlohmann_json QD_LIB ${SUITESPARSE_LIBRARIES} ${LAPACK_LIBRARIES} ${BLAS_LIBRARIES} ${MKL_LINK} coverage_config)