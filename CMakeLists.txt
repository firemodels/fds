cmake_minimum_required(VERSION 3.24 FATAL_ERROR)

# Raise an error if the source and binary directories are the same
if (${CMAKE_SOURCE_DIR} STREQUAL ${CMAKE_BINARY_DIR})
    message(FATAL_ERROR "In-place build not allowed! Please use a separate build directory.")
endif ()

project(
    fds
    VERSION 6.11.2
    LANGUAGES Fortran
)
enable_language(Fortran)

option(USE_HYPRE           "Use the hypre library"                    ON)
option(USE_HYPRE_NVIDIA    "Use the hypre library with NVIDIA GPUs"   OFF)
option(USE_HYPRE_AMDGPU    "Use the hypre library with AMD GPUs"      OFF)
option(USE_HYPRE_INTELGPU  "Use the hypre library with Intel GPUs"    OFF)
option(USE_SYSTEM_HYPRE    "Use the hypre library from the system"    OFF)

option(USE_SUNDIALS        "Use the sundials library"                 ON)
option(USE_SYSTEM_SUNDIALS "Use the sundials library from the system" OFF)

option(USE_OPENMP          "Use OpenMP"                               ON)
option(USE_WIN_IPO         "Enable /Qipo IPO for Windows Intel Release builds" OFF)
set(GNU_LINUX_ARCH "-march=x86-64-v3" CACHE STRING "Architecture flag for x86_64 Linux GNU Release builds")
set(LTO_FLAGS "-flto=auto" CACHE STRING "LTO flags for Linux GNU Release builds")

# The existing FDS makefile links MKL statically, but this is optional and can
# be changed to dynamic
set(MKL_LINK static CACHE STRING "Linking method for MKL (static or dynamic)")
set_property(CACHE MKL_LINK PROPERTY STRINGS static dynamic)

add_executable(fds
    Source/vers.f90
    Source/main.f90
    Source/vers.f90
    Source/prec.f90
    Source/cons.f90
    Source/chem.f90
    Source/prop.f90
    Source/devc.f90
    Source/type.f90
    Source/data.f90
    Source/mesh.f90
    Source/func.f90
    Source/gsmv.f90
    Source/smvv.f90
    Source/rcal.f90
    Source/turb.f90
    Source/soot.f90
    Source/pois.f90
    Source/geom.f90
    Source/ccib.f90
    Source/radi.f90
    Source/part.f90
    Source/vege.f90
    Source/ctrl.f90
    Source/hvac.f90
    Source/mass.f90
    Source/imkl.f90
    Source/wall.f90
    Source/fire.f90
    Source/velo.f90
    Source/pres.f90
    Source/init.f90
    Source/vtkf.f90
    Source/dump.f90
    Source/read.f90
    Source/divg.f90
)
target_include_directories(fds PRIVATE .)

# Get various properties about the time and git revision. These can be
# overridden which is important for building in situations where we don't have
# the git repo.
if (NOT(WIN32) AND NOT(BUILD_DATE_XLF))
    string(TIMESTAMP BUILD_DATE_XLF "%b %d\\, %Y  %H:%M:%S")
endif()
if (NOT(BUILD_DATE))
    if (WIN32)
        # Space-free, ASCII-letter-prefixed default for Windows ifx -fpp
        string(TIMESTAMP BUILD_DATE "%a-%m/%d/%Y-%H:%M:%S")
    else()
        string(TIMESTAMP BUILD_DATE "%b %d, %Y  %H:%M:%S")
    endif()
endif()
set(_fds_build_date "${BUILD_DATE}")
string(STRIP "${_fds_build_date}" _fds_build_date_stripped)
if (_fds_build_date_stripped STREQUAL "")
    set(_fds_build_date "unknown")
elseif (WIN32)
    # Guard Windows ifx -fpp against overrides containing whitespace or starting with a non-letter
    string(REGEX REPLACE "[ \t]+" "-" _fds_build_date "${_fds_build_date_stripped}")
    if (NOT _fds_build_date MATCHES "^[A-Za-z]")
        set(_fds_build_date "Built-${_fds_build_date}")
    endif()
endif()
if (NOT(GIT_DATE))
    execute_process(COMMAND git log -1 --format=%cd          WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} OUTPUT_VARIABLE GIT_DATE       OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
endif()
if (NOT(GIT_BRANCH))
    execute_process(COMMAND git rev-parse --abbrev-ref HEAD  WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} OUTPUT_VARIABLE GIT_BRANCH     OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
endif()
if (NOT(GIT_HASH))
    execute_process(COMMAND git describe --long --abbrev=7   WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} OUTPUT_VARIABLE GIT_HASH       OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
endif()
if (NOT(GIT_DIRTY))
    execute_process(COMMAND git diff --shortstat Source/*.f90 WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} OUTPUT_VARIABLE GIT_DIRTY ERROR_QUIET)
endif()
if (GIT_DIRTY STREQUAL "")
    set(GIT_STAT "")
else()
    set(GIT_STAT "-dirty")
endif()

target_compile_definitions(fds PRIVATE BUILDDATE_PP="${_fds_build_date}")
target_compile_definitions(fds PRIVATE GITHASH_PP="${GIT_HASH}${GIT_STAT}-${GIT_BRANCH}")
target_compile_definitions(fds PRIVATE GITDATE_PP="${GIT_DATE}")

# Use MPI (mandatory)
find_package(MPI REQUIRED)
target_link_libraries(fds PRIVATE MPI::MPI_Fortran)

# FDS use lp64 (4-byte integer), MKL often defaults to ilp64 (8-byte integer)
set(MKL_INTERFACE lp64)
# Turn on BLACS
set(ENABLE_BLACS ON)
# We don't need ScaLAPACK
set(ENABLE_SCALAPACK OFF)
# Use MKL if found
find_package(MKL CONFIG)
if (MKL_FOUND)
    message(STATUS "${MKL_IMPORTED_TARGETS}")
    get_target_property(MKLS MKL::MKL INTERFACE_COMPILE_OPTIONS)
    message(STATUS "MKL Compile Options: ${MKLS}")
    get_target_property(MKLS MKL::MKL INTERFACE_INCLUDE_DIRECTORIES)
    message(STATUS "MKL Include Directories: ${MKLS}")
    target_compile_definitions(fds PRIVATE WITH_MKL)
    target_link_libraries(fds PRIVATE MKL::MKL)
endif()

if (USE_OPENMP)
    # Use OpenMP
    find_package(OpenMP REQUIRED)
    target_link_libraries(fds PUBLIC OpenMP::OpenMP_Fortran)
endif()

# Set compiler flags for various compilers
set(_is_release "$<OR:$<CONFIG:Release>,$<CONFIG:RelWithDebInfo>>")
if (CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    target_compile_options(fds PRIVATE -cpp -std=f2018 -frecursive -ffpe-summary=none -fall-intrinsics)
    if (CMAKE_SYSTEM_NAME STREQUAL "Linux")
        if (CMAKE_SYSTEM_PROCESSOR MATCHES "^(x86_64|AMD64|amd64)$" AND NOT GNU_LINUX_ARCH STREQUAL "")
            separate_arguments(_fds_gnu_linux_arch_list NATIVE_COMMAND "${GNU_LINUX_ARCH}")
            foreach(_arch_flag IN LISTS _fds_gnu_linux_arch_list)
                target_compile_options(fds PRIVATE $<$<AND:${_is_release},$<COMPILE_LANGUAGE:Fortran>>:${_arch_flag}>)
                target_link_options(fds PRIVATE $<${_is_release}:${_arch_flag}>)
            endforeach()
        endif()
        if (NOT LTO_FLAGS STREQUAL "")
            separate_arguments(_fds_lto_flags_list NATIVE_COMMAND "${LTO_FLAGS}")
            foreach(_lto_flag IN LISTS _fds_lto_flags_list)
                target_compile_options(fds PRIVATE $<$<AND:${_is_release},$<COMPILE_LANGUAGE:Fortran>>:${_lto_flag}>)
                target_link_options(fds PRIVATE $<${_is_release}:${_lto_flag}>)
            endforeach()
        endif()
    endif()
elseif(CMAKE_Fortran_COMPILER_ID STREQUAL "Intel" OR CMAKE_Fortran_COMPILER_ID STREQUAL "IntelLLVM")
    target_compile_options(fds PRIVATE -fpp )
    # When compiling with Intel on Linux, enable the IFPORT library
    if (LINUX)
        target_compile_definitions(fds PRIVATE USE_IFPORT)
    endif()
    if (WIN32)
        # /Qipo is opt-in on Windows Intel builds to avoid lld-link.exe crashes
        if (USE_WIN_IPO)
            target_compile_options(fds PRIVATE $<$<AND:${_is_release},$<COMPILE_LANGUAGE:Fortran>>:/Qipo>)
            target_link_options(fds PRIVATE $<${_is_release}:/Qipo>)
        endif()
    else()
        # When compiling with Intel and not on Windows apply -no-wrap-margin.
        target_compile_options(fds PRIVATE -no-wrap-margin)
    endif()
elseif(CMAKE_Fortran_COMPILER_ID STREQUAL "NVHPC")
    target_compile_options(fds PRIVATE -Mpreprocess -Mrecursive)
    # nvfortran does not support the F2018 IMPLICIT NONE (TYPE,EXTERNAL); the preprocessor turns it into IMPLICIT NONE.
    target_compile_options(fds PRIVATE "-DNONE(T,E)=NONE")
endif()

# If we are using the old Intel Fortran compiler (ifort) suppress the warning
# that this is an old compiler.
if(CMAKE_Fortran_COMPILER_ID STREQUAL "Intel" )
    if(WIN32)
        target_compile_options(fds PRIVATE /Qdiag-disable:10448)
    else()
        target_compile_options(fds PRIVATE -diag-disable=10448)
    endif()
endif()

if(WIN32)
    set(BUILD_SHARED_LIBS OFF)
endif()

# Find or build hypre if the option is set to use it
if(USE_HYPRE OR USE_HYPRE_NVIDIA OR USE_HYPRE_AMDGPU OR USE_HYPRE_INTELGPU)
    # Unless forced to use the system version, download and build hypre
    if(NOT(USE_SYSTEM_HYPRE))
        include(FetchContent)
        # As we are not using the system hypre, we need to choose the version we
        # want
        set(HYPRE_GIT_VERSION "3.0.0" )
        FetchContent_Declare(
            HYPRE
            GIT_REPOSITORY https://github.com/hypre-space/hypre.git
            GIT_TAG        63331f19c72b2ec363824907c0575a6edf7bbf3c # From: 01/27/25 # v${HYPRE_GIT_VERSION}
            SOURCE_SUBDIR  src
            OVERRIDE_FIND_PACKAGE
        )

        # Set some options for building hypre
        if (WIN32)
            set(HYPRE_ENABLE_FMANGLE CAPS)
        endif()
        if (USE_HYPRE_NVIDIA AND USE_HYPRE_AMDGPU)
            message(FATAL_ERROR "Incompatible options: USE_HYPRE_NVIDIA and USE_HYPRE_AMDGPU")
        elseif (USE_HYPRE_NVIDIA AND USE_HYPRE_INTELGPU)
            message(FATAL_ERROR "Incompatible options: USE_HYPRE_NVIDIA and USE_HYPRE_INTELGPU")
        elseif (USE_HYPRE_AMDGPU AND USE_HYPRE_INTELGPU)
            message(FATAL_ERROR "Incompatible options: USE_HYPRE_AMDGPU and USE_HYPRE_INTELGPU")
        endif()
        if (USE_HYPRE_NVIDIA)
            set(HYPRE_ENABLE_CUDA ON CACHE BOOL "" FORCE)
        elseif (USE_HYPRE_AMDGPU)
            set(HYPRE_ENABLE_HIP ON CACHE BOOL "" FORCE)
        elseif (USE_HYPRE_INTELGPU)
            set(HYPRE_ENABLE_SYCL ON CACHE BOOL "" FORCE)
        endif()
        if (USE_HYPRE_NVIDIA OR USE_HYPRE_AMDGPU OR USE_HYPRE_INTELGPU)
            set(CMAKE_POSITION_INDEPEDENT_CODE ON CACHE BOOL "" FORCE)
        endif()

        message(STATUS "Fetching HYPRE")
        FetchContent_MakeAvailable(HYPRE)
    endif()

    # Use hypre if found
    find_package(HYPRE 2.32.0 REQUIRED)
    if(HYPRE_FOUND)
        if(NOT(HYPRE_VERSION))
            # We aren't using the system version so we'll revert to the git
            # version
            set(HYPRE_VERSION "${HYPRE_GIT_VERSION}")
        endif()
        target_link_libraries(fds PRIVATE HYPRE::HYPRE)
        target_compile_definitions(fds PRIVATE WITH_HYPRE)
        target_compile_definitions(fds PRIVATE HYPRE_PP="${HYPRE_VERSION}")
        if (USE_HYPRE_NVIDIA OR USE_HYPRE_AMDGPU OR USE_HYPRE_INTELGPU)
            target_compile_definitions(fds PRIVATE WITH_HYPRE_DEVICE)
        endif()
    endif()
endif()

# Find or build sundials if the option is set to use it
if(USE_SUNDIALS)
    # Unless forced to use the system version, download and build sundials
    if(NOT(USE_SYSTEM_SUNDIALS))
        include(FetchContent)
        # As we are not using the system sundials, we need to choose the version
        # we want
        set(SUNDIALS_GIT_VERSION "7.5.0")
        FetchContent_Declare(
            SUNDIALS
            GIT_REPOSITORY https://github.com/LLNL/sundials.git
            GIT_TAG        v${SUNDIALS_GIT_VERSION}
            OVERRIDE_FIND_PACKAGE
        )
        # Set some options for building sundials
        set(ENABLE_MPI ON CACHE BOOL "" FORCE)
        set(BUILD_FORTRAN_MODULE_INTERFACE ON CACHE BOOL "" FORCE)
        set(EXAMPLES_ENABLE_C OFF CACHE BOOL "" FORCE)
        set(EXAMPLES_ENABLE_CXX OFF CACHE BOOL "" FORCE)
        set(EXAMPLES_ENABLE_F2003 OFF CACHE BOOL "" FORCE)
        set(EXAMPLES_INSTALL OFF CACHE BOOL "" FORCE)
        set(ENABLE_OPENMP ON CACHE BOOL "" FORCE)
        if(NOT WIN32)
            set(BUILD_SHARED_LIBS ON CACHE BOOL "" FORCE)
        endif()
        if(HYPRE_FOUND)
            if(NOT USE_SYSTEM_HYPRE)
                set(ENABLE_HYPRE OFF CACHE BOOL "" FORCE)
            else()
                set(ENABLE_HYPRE ON CACHE BOOL "" FORCE)
            endif()
            if(HYPRE_ROOT)
                set(HYPRE_DIR "${HYPRE_ROOT}")
            endif()
            if(HYPRE_DIR)
                message(STATUS "Sundials using HYPRE_DIR=${HYPRE_DIR}")
            endif()
        else()
            set(ENABLE_HYPRE OFF CACHE BOOL "" FORCE)
        endif()
        message(STATUS "Fetching Sundials")
        FetchContent_MakeAvailable(SUNDIALS)
    endif()

    # Use sundials if found
    find_package(SUNDIALS)
    if(SUNDIALS_FOUND)
        if(NOT(SUNDIALS_VERSION))
            # We aren't using the system version so we'll revert to the git
            # version
            set(SUNDIALS_VERSION "${SUNDIALS_GIT_VERSION}")
        endif()
        target_link_libraries(fds PRIVATE SUNDIALS::fcvode_mod)
        target_link_libraries(fds PRIVATE SUNDIALS::fnvecserial_mod)
        target_compile_definitions(fds PRIVATE WITH_SUNDIALS)
        target_compile_definitions(fds PRIVATE SUNDIALS_PP="${SUNDIALS_VERSION}")
    endif()
endif()

install(TARGETS fds)

include(CTest)
enable_testing()
add_test(NAME "FDS Executes"
    COMMAND fds)
