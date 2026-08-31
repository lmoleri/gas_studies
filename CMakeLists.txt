cmake_minimum_required(VERSION 3.20)

project(gas_study LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

set(GAS_STUDY_SHARED_GARFIELD_HINT "${CMAKE_SOURCE_DIR}/../../local/garfield")

if(DEFINED ENV{ROOTSYS})
  list(PREPEND CMAKE_PREFIX_PATH "$ENV{ROOTSYS}")
endif()
if(DEFINED ENV{GARFIELD_INSTALL} AND NOT "$ENV{GARFIELD_INSTALL}" STREQUAL "")
  list(PREPEND CMAKE_PREFIX_PATH "$ENV{GARFIELD_INSTALL}")
elseif(EXISTS "${GAS_STUDY_SHARED_GARFIELD_HINT}/lib/cmake/Garfield/GarfieldConfig.cmake")
  list(PREPEND CMAKE_PREFIX_PATH "${GAS_STUDY_SHARED_GARFIELD_HINT}")
endif()

find_package(ROOT REQUIRED COMPONENTS Core RIO Hist Graf Gpad Tree)
find_package(Garfield CONFIG QUIET)

if(NOT Garfield_FOUND)
  message(FATAL_ERROR
    "Garfield++ was not found. Set GARFIELD_INSTALL or CMAKE_PREFIX_PATH to a Garfield installation, "
    "or source ../../local/garfield/share/Garfield/setupGarfield.sh when using the shared workspace install."
  )
endif()

add_executable(gas_study
  src/gas_study.cc
)

target_include_directories(gas_study PRIVATE
  ${CMAKE_SOURCE_DIR}/third_party
)

# No neBEM here: the field is a uniform ComponentConstant, and the gas is driven
# straight off the Magboltz cross-section database (no .gas transport table).
target_link_libraries(gas_study PRIVATE
  Garfield::Garfield
  ROOT::Core
  ROOT::RIO
  ROOT::Hist
  ROOT::Graf
  ROOT::Gpad
  ROOT::Tree
)

target_compile_options(gas_study PRIVATE
  $<$<OR:$<CXX_COMPILER_ID:Clang>,$<CXX_COMPILER_ID:AppleClang>,$<CXX_COMPILER_ID:GNU>>:
    -Wall
    -Wextra
    -Wpedantic
    -Wshadow
  >
)

set(_runtime_paths "")
if(DEFINED ENV{GARFIELD_INSTALL} AND NOT "$ENV{GARFIELD_INSTALL}" STREQUAL "")
  list(APPEND _runtime_paths "$ENV{GARFIELD_INSTALL}/lib")
elseif(EXISTS "${GAS_STUDY_SHARED_GARFIELD_HINT}/lib")
  list(APPEND _runtime_paths "${GAS_STUDY_SHARED_GARFIELD_HINT}/lib")
endif()
if(DEFINED ENV{ROOTSYS})
  list(APPEND _runtime_paths "$ENV{ROOTSYS}/lib")
endif()

set_target_properties(gas_study PROPERTIES
  BUILD_RPATH "${_runtime_paths}"
  INSTALL_RPATH "${_runtime_paths}"
)

include(CTest)

if(BUILD_TESTING)
  add_test(
    NAME smoke_gas_study
    COMMAND gas_study
      --config ${CMAKE_SOURCE_DIR}/config/smoke_gas_study.json
      --out ${CMAKE_BINARY_DIR}/smoke-output
  )
  set_tests_properties(smoke_gas_study PROPERTIES
    # Run from the project root so relative paths resolve the same way the GUI
    # launches the binary.  Unlike the THGEM siblings there is no gas table to
    # find: MediumMagboltz::Initialise() reads the cross-section database that
    # ships with Garfield, so the only thing the working directory affects is
    # where a relative --out would land.
    WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    ENVIRONMENT
      "GARFIELD_INSTALL=${GAS_STUDY_SHARED_GARFIELD_HINT}"
    TIMEOUT 600
  )
endif()
