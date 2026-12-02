cmake_minimum_required(VERSION 3.21)

if(POLICY CMP0144)
    cmake_policy(SET CMP0144 NEW)
endif()

project(oecluster VERSION 5.29.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

option(OECLUSTER_BUILD_TESTS "Build tests" ON)
option(OECLUSTER_BUILD_PYTHON "Build Python bindings" ON)
option(OECLUSTER_UNIVERSAL2 "Build universal2 binary for macOS" OFF)
option(OECLUSTER_USE_STABLE_ABI "Use Python stable ABI" ON)

if(APPLE)
    add_link_options("LINKER:-no_warn_duplicate_libraries")
endif()

if(APPLE AND OECLUSTER_UNIVERSAL2)
    set(CMAKE_OSX_ARCHITECTURES "x86_64;arm64" CACHE STRING "Build architectures" FORCE)
elseif(APPLE)
    unset(CMAKE_OSX_ARCHITECTURES CACHE)
endif()

if(APPLE AND NOT CMAKE_OSX_DEPLOYMENT_TARGET)
    set(CMAKE_OSX_DEPLOYMENT_TARGET "11.0" CACHE STRING "Minimum macOS version")
endif()

if(APPLE)
    execute_process(
        COMMAND brew --prefix
        OUTPUT_VARIABLE HOMEBREW_PREFIX
        OUTPUT_STRIP_TRAILING_WHITESPACE
        ERROR_QUIET
    )
    if(HOMEBREW_PREFIX)
        link_directories(${HOMEBREW_PREFIX}/lib)
        # ICU is keg-only on macOS and not linked into the main homebrew lib dir
        execute_process(
            COMMAND brew --prefix icu4c
            OUTPUT_VARIABLE ICU_PREFIX
            OUTPUT_STRIP_TRAILING_WHITESPACE
            ERROR_QUIET
        )
        if(ICU_PREFIX)
            link_directories(${ICU_PREFIX}/lib)
        endif()
    endif()
endif()

include(FetchContent)

FetchContent_Declare(
    cmake_openeye
    GIT_REPOSITORY https://github.com/scott-arne/cmake-openeye.git
    GIT_TAG v1.2.1
    GIT_SHALLOW TRUE
)
FetchContent_MakeAvailable(cmake_openeye)
list(APPEND CMAKE_MODULE_PATH "${cmake_openeye_SOURCE_DIR}")

set(OECLUSTER_OEFP_SOURCE_DIR "../oefp" CACHE PATH "Path to local oefp source tree")
set(OEFP_BUILD_TESTS OFF CACHE BOOL "" FORCE)
set(OEFP_BUILD_PYTHON OFF CACHE BOOL "" FORCE)
set(OEFP_BUILD_BENCHMARKS OFF CACHE BOOL "" FORCE)

if(IS_ABSOLUTE "${OECLUSTER_OEFP_SOURCE_DIR}")
    set(OECLUSTER_OEFP_RESOLVED_SOURCE_DIR "${OECLUSTER_OEFP_SOURCE_DIR}")
else()
    set(OECLUSTER_OEFP_RESOLVED_SOURCE_DIR
        "${CMAKE_CURRENT_SOURCE_DIR}/${OECLUSTER_OEFP_SOURCE_DIR}")
endif()

# Skip when oefp already exists as a target: this happens when oecluster is
# itself built as a subproject of oefp (e.g. oefp's parity benchmarks), where
# re-adding it would redefine the oefp and ArrowPython::* targets.
if(NOT TARGET oefp)
    if(EXISTS "${OECLUSTER_OEFP_RESOLVED_SOURCE_DIR}/CMakeLists.txt")
        add_subdirectory(
            "${OECLUSTER_OEFP_RESOLVED_SOURCE_DIR}"
            "${CMAKE_BINARY_DIR}/_deps/oefp"
        )
    else()
        FetchContent_Declare(
            oefp
            GIT_REPOSITORY https://github.com/scott-arne/oefp.git
            GIT_TAG v0.3.0
            GIT_SHALLOW TRUE
        )
        FetchContent_MakeAvailable(oefp)
    endif()
endif()

FetchContent_Declare(
    oeselect
    GIT_REPOSITORY https://github.com/scott-arne/oeselect.git
    GIT_TAG v1.4.1
    GIT_SHALLOW TRUE
)
set(OESELECT_BUILD_TESTS OFF CACHE BOOL "" FORCE)
set(OESELECT_BUILD_PYTHON OFF CACHE BOOL "" FORCE)
FetchContent_MakeAvailable(oeselect)

if(OECLUSTER_BUILD_PYTHON)
    find_package(Python3 COMPONENTS Interpreter Development REQUIRED)
    include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/DropStaleSwigCache.cmake)
    # SWIG 4.4.0 picks Python 3.13-only C API calls from the header version
    # instead of Py_LIMITED_API, so its stable-ABI wrapper does not compile
    # against Python 3.13+ headers. 4.4.1 fixed it (swig/swig#3283).
    if(OECLUSTER_USE_STABLE_ABI)
        find_package(SWIG 4.4.1)
    else()
        find_package(SWIG 4.0)
    endif()
    # The bindings below are skipped when SWIG is missing, and wheel builds
    # force OECLUSTER_BUILD_PYTHON ON, so a too-old SWIG would otherwise produce a
    # wheel with no extension. Fail here instead, as oemmpa does.
    if(NOT SWIG_FOUND)
        message(FATAL_ERROR
            "OECLUSTER_BUILD_PYTHON is ON but no suitable SWIG was found "
            "(the stable-ABI build needs 4.4.1 or newer; SWIG 4.4.0, which "
            "Ubuntu 26.04 ships, is too old). Install a newer SWIG (pip install "
            "swig==4.5.1) and re-run CMake with -DSWIG_EXECUTABLE=<path>, or "
            "configure with -DOECLUSTER_BUILD_PYTHON=OFF for a C++-only build.")
    endif()
endif()

if(OPENEYE_USE_SHARED)
    find_package(OpenEyePython REQUIRED)
endif()

find_package(OpenEye REQUIRED)

set(OECLUSTER_SOURCES
    src/StorageBackend.cpp
    src/ThreadPool.cpp
    src/PoolMode.cpp
    src/CompareUnordered.cpp
    src/PDist.cpp
    src/CDist.cpp
    src/DistanceMatrix.cpp
    src/Subset.cpp
    src/Consensus.cpp
    src/comparisons/MetricTable.cpp
    src/comparisons/FingerprintComparison.cpp
    src/comparisons/OpenEyeFingerprint.cpp
    src/comparisons/ROCSComparison.cpp
    src/comparisons/RMSDComparison.cpp
    src/comparisons/SuperposeComparison.cpp
    src/comparisons/DescriptorComparison.cpp
    src/comparisons/MCSComparison.cpp
    src/clustering/ClusterTypes.cpp
    src/clustering/ThresholdGraph.cpp
    src/clustering/Butina.cpp
    src/clustering/SphereExclusion.cpp
    src/clustering/KNNGraph.cpp
    src/clustering/JarvisPatrick.cpp
    src/clustering/SNNWeights.cpp
    src/clustering/LeidenEngine.cpp
    src/clustering/Leiden.cpp
    src/clustering/ClusterMetrics.cpp
    src/clustering/Representative.cpp
    src/clustering/ReportCommon.cpp
    src/clustering/ClusterReport.cpp
    src/clustering/DBSCAN.cpp
    src/clustering/HDBSCANLinkage.cpp
    src/clustering/PrimMST.cpp
    src/clustering/AgglomerativeRowCache.cpp
    src/clustering/StreamingCoreDistances.cpp
    src/clustering/HDBSCANTree.cpp
    src/clustering/HDBSCAN.cpp
    src/clustering/Agglomerative.cpp
    src/clustering/KMedoids.cpp
    src/clustering/BitBirchKernels.cpp
    src/clustering/BitBirchTree.cpp
    src/clustering/BitBirch.cpp
    src/clustering/ISimKernels.cpp
    src/clustering/ISimReport.cpp
    src/clustering/PartitionAgreement.cpp
    src/clustering/SARCoherence.cpp
    src/clustering/DiversitySelection.cpp
    src/clustering/SymmetricEigen.cpp
    src/clustering/SetDiversity.cpp
    src/clustering/MurckoScaffold.cpp
    src/DescriptorBuild.cpp
    src/DescriptorStatistics.cpp
)

add_library(oecluster ${OECLUSTER_SOURCES})

set_target_properties(oecluster PROPERTIES POSITION_INDEPENDENT_CODE ON)

target_include_directories(oecluster
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:include>
)

# FindOpenEye defines OpenEye::OEMedChem conditionally, only when OEMEDCHEM_LIBRARY
# resolves. A toolkit installation without it would configure clean and then fail
# at link with an unhelpful message, so refuse loudly at configure time instead.
if(NOT TARGET OpenEye::OEMedChem)
    message(FATAL_ERROR
        "OpenEye::OEMedChem not found; Murcko scaffold support requires the "
        "OEMedChem library in the OpenEye toolkit installation.")
endif()

# The OpenEye fingerprint types (circular, tree, path, maccs) are generated by
# OEGraphSim in oecluster's own sources, so link it directly instead of
# relying on oefp's link interface, and refuse a toolkit without it here
# rather than at link time.
if(NOT TARGET OpenEye::OEGraphSim)
    message(FATAL_ERROR
        "OpenEye::OEGraphSim not found; the OpenEye fingerprint types require the "
        "OEGraphSim library in the OpenEye toolkit installation.")
endif()

target_link_libraries(oecluster
    PUBLIC
        OpenEye::OEChem
        OpenEye::OEMedChem
        OpenEye::OEGraphSim
        OpenEye::OEShape
        OpenEye::OEBio
        OpenEye::OESpruce
        oefp
    PRIVATE
        oeselect
)

if(OECLUSTER_BUILD_TESTS)
    enable_testing()
    add_subdirectory(tests)
endif()

if(OECLUSTER_BUILD_PYTHON AND SWIG_FOUND AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/swig/CMakeLists.txt")
    add_subdirectory(swig)
endif()

option(OECLUSTER_BUILD_TOOLS "Build CLI tools" ON)

if(OECLUSTER_BUILD_TOOLS)
    add_subdirectory(tools)
endif()

install(TARGETS oecluster
    EXPORT oecluster-targets
    LIBRARY DESTINATION lib
    ARCHIVE DESTINATION lib
)
install(DIRECTORY include/oecluster DESTINATION include)
install(EXPORT oecluster-targets
    FILE OEClusterTargets.cmake
    NAMESPACE OECluster::
    DESTINATION lib/cmake/oecluster
)
