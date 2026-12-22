set(SUITESPARSE_CMAKE_DIR ${CMAKE_CURRENT_LIST_DIR})
function(GetSuiteSparse)
    find_path(SUITESPARSE_DIR NAMES include/SuiteSparse_config.h PATHS ${SUITESPARSE_CMAKE_DIR}/../_deps/suitesparse-build/install)

    if (NOT SUITESPARSE_DIR)
        include(FetchContent)
        set(FETCHCONTENT_BASE_DIR "${SUITESPARSE_CMAKE_DIR}/../_deps")
        
        FetchContent_Declare(
            suitesparse
            GIT_REPOSITORY https://github.com/DrTimothyAldenDavis/SuiteSparse.git
            GIT_TAG v7.12.1
        )

        FetchContent_GetProperties(suitesparse)

        if(NOT suitesparse_POPULATED)
            message(STATUS "SuiteSparse library not found locally, downloading it.")
            # Only build what volesti needs: SPQR + CHOLMOD + their deps
            set(SUITESPARSE_ENABLE_PROJECTS "suitesparse_config;amd;colamd;cholmod;spqr" CACHE STRING "" FORCE)
            set(CHOLMOD_CAMD OFF CACHE BOOL "" FORCE)
            FetchContent_MakeAvailable(suitesparse)
            
            set(SUITESPARSE_SOURCE_DIR ${suitesparse_SOURCE_DIR})
            set(SUITESPARSE_BUILD_DIR ${suitesparse_BINARY_DIR})
            set(SUITESPARSE_INSTALL_DIR ${SUITESPARSE_BUILD_DIR}/install)

            # Create build directory
            file(MAKE_DIRECTORY ${SUITESPARSE_BUILD_DIR})

            # Configure SuiteSparse with CMake
            # Build only the necessary components: SuiteSparse_config, AMD, COLAMD, CAMD, CCOLAMD, CHOLMOD, and SPQR
            message(STATUS "Configuring SuiteSparse...")
            execute_process(
                COMMAND ${CMAKE_COMMAND} 
                    -S ${SUITESPARSE_SOURCE_DIR}
                    -B ${SUITESPARSE_BUILD_DIR}
                    -DCMAKE_INSTALL_PREFIX=${SUITESPARSE_INSTALL_DIR}
                    -DCMAKE_BUILD_TYPE=Release
                    -DBUILD_SHARED_LIBS=OFF
                    -DBUILD_STATIC_LIBS=ON
                    "-DSUITESPARSE_ENABLE_PROJECTS=suitesparse_config;amd;colamd;cholmod;spqr"
                    -DCHOLMOD_CAMD=OFF
                    -DCHOLMOD_SUPERNODAL=ON
                    -DSUITESPARSE_USE_OPENMP=OFF
                WORKING_DIRECTORY ${SUITESPARSE_BUILD_DIR}
                RESULT_VARIABLE SUITESPARSE_CONFIGURE_RESULT
                OUTPUT_VARIABLE SUITESPARSE_CONFIGURE_OUTPUT
                ERROR_VARIABLE SUITESPARSE_CONFIGURE_ERROR
            )

            if(NOT SUITESPARSE_CONFIGURE_RESULT EQUAL 0)
                message(FATAL_ERROR "SuiteSparse configuration failed: ${SUITESPARSE_CONFIGURE_ERROR}")
            endif()

            # Build SuiteSparse
            message(STATUS "Building SuiteSparse...")
            set(SUITESPARSE_PARALLEL_ARGS)
            if(CMAKE_VERSION VERSION_GREATER_EQUAL "3.12")
                if(DEFINED ENV{CMAKE_BUILD_PARALLEL_LEVEL} AND NOT "$ENV{CMAKE_BUILD_PARALLEL_LEVEL}" STREQUAL "")
                    set(SUITESPARSE_PARALLEL_ARGS --parallel "$ENV{CMAKE_BUILD_PARALLEL_LEVEL}")
                else()
                    include(ProcessorCount)
                    ProcessorCount(SUITESPARSE_NUM_CORES)
                    if(NOT SUITESPARSE_NUM_CORES OR SUITESPARSE_NUM_CORES EQUAL 0)
                        set(SUITESPARSE_NUM_CORES 1)
                    endif()
                    set(SUITESPARSE_PARALLEL_ARGS --parallel "${SUITESPARSE_NUM_CORES}")
                endif()
            endif()
            execute_process(
                COMMAND ${CMAKE_COMMAND} --build ${SUITESPARSE_BUILD_DIR} --config Release ${SUITESPARSE_PARALLEL_ARGS}
                WORKING_DIRECTORY ${SUITESPARSE_BUILD_DIR}
                RESULT_VARIABLE SUITESPARSE_BUILD_RESULT
                OUTPUT_VARIABLE SUITESPARSE_BUILD_OUTPUT
                ERROR_VARIABLE SUITESPARSE_BUILD_ERROR
            )

            if(NOT SUITESPARSE_BUILD_RESULT EQUAL 0)
                message(FATAL_ERROR "SuiteSparse build failed: ${SUITESPARSE_BUILD_ERROR}")
            endif()

            # Install SuiteSparse to the install directory
            message(STATUS "Installing SuiteSparse...")
            execute_process(
                COMMAND ${CMAKE_COMMAND} --install ${SUITESPARSE_BUILD_DIR} --config Release
                WORKING_DIRECTORY ${SUITESPARSE_BUILD_DIR}
                RESULT_VARIABLE SUITESPARSE_INSTALL_RESULT
                OUTPUT_VARIABLE SUITESPARSE_INSTALL_OUTPUT
                ERROR_VARIABLE SUITESPARSE_INSTALL_ERROR
            )

            if(NOT SUITESPARSE_INSTALL_RESULT EQUAL 0)
                message(FATAL_ERROR "SuiteSparse installation failed: ${SUITESPARSE_INSTALL_ERROR}")
            endif()

            set(SUITESPARSE_DIR ${SUITESPARSE_INSTALL_DIR})
            message(STATUS "SuiteSparse built and installed at: ${SUITESPARSE_DIR}")

        endif()
    else()
        message(STATUS "SuiteSparse library found: ${SUITESPARSE_DIR}")
    endif()

    # Set include directories
    include_directories(BEFORE ${SUITESPARSE_DIR}/include)
    include_directories(BEFORE ${SUITESPARSE_DIR}/include/suitesparse)

    # Set library directory
    set(SUITESPARSE_LIB_DIR ${SUITESPARSE_DIR}/lib PARENT_SCOPE)
    
    # Find the libraries (check for both static and dynamic versions)
    find_library(SPQR_LIB NAMES libspqr.a libspqr.dylib spqr PATHS ${SUITESPARSE_DIR}/lib NO_DEFAULT_PATH)
    find_library(CHOLMOD_LIB NAMES libcholmod.a libcholmod.dylib cholmod PATHS ${SUITESPARSE_DIR}/lib NO_DEFAULT_PATH)
    find_library(AMD_LIB NAMES libamd.a libamd.dylib amd PATHS ${SUITESPARSE_DIR}/lib NO_DEFAULT_PATH)
    find_library(COLAMD_LIB NAMES libcolamd.a libcolamd.dylib colamd PATHS ${SUITESPARSE_DIR}/lib NO_DEFAULT_PATH)
    find_library(SUITESPARSECONFIG_LIB NAMES libsuitesparseconfig.a libsuitesparseconfig.dylib suitesparseconfig PATHS ${SUITESPARSE_DIR}/lib NO_DEFAULT_PATH)

    # Verify all libraries were found
    if(NOT SPQR_LIB OR NOT CHOLMOD_LIB OR NOT AMD_LIB OR NOT COLAMD_LIB OR NOT SUITESPARSECONFIG_LIB)
        message(FATAL_ERROR "Failed to find one or more SuiteSparse libraries in ${SUITESPARSE_DIR}/lib")
    else()
        message(STATUS "Found SPQR: ${SPQR_LIB}")
        message(STATUS "Found CHOLMOD: ${CHOLMOD_LIB}")
        message(STATUS "Found AMD: ${AMD_LIB}")
        message(STATUS "Found COLAMD: ${COLAMD_LIB}")
        message(STATUS "Found SuiteSparseConfig: ${SUITESPARSECONFIG_LIB}")
    endif()

    # Create an interface library for SuiteSparse
    if(NOT TARGET SuiteSparse::SPQR)
        add_library(SuiteSparse::SPQR INTERFACE IMPORTED GLOBAL)
        target_link_libraries(SuiteSparse::SPQR INTERFACE
            ${SPQR_LIB}
            ${CHOLMOD_LIB}
            ${AMD_LIB}
            ${COLAMD_LIB}
            ${SUITESPARSECONFIG_LIB}
        )
        target_include_directories(SuiteSparse::SPQR INTERFACE 
            ${SUITESPARSE_DIR}/include
            ${SUITESPARSE_DIR}/include/suitesparse
        )
    endif()

    # Export the library list for direct use
    set(SUITESPARSE_LIBRARIES
        ${SPQR_LIB}
        ${CHOLMOD_LIB}
        ${AMD_LIB}
        ${COLAMD_LIB}
        ${SUITESPARSECONFIG_LIB}
        PARENT_SCOPE
    )

    message(STATUS "SuiteSparse libraries configured successfully")

endfunction()

