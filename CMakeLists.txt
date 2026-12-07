cmake_minimum_required(VERSION 3.5...4.0)

project(Delphes VERSION 3.5.2)

add_compile_options(-fPIC -Wall -D_FILE_OFFSET_BITS=64 -DDROP_CGAL)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE RelWithDebInfo CACHE STRING "" FORCE)
endif()

# Set the runtime path of the libraries by default but allow to switch it off:
option(SET_RPATH "Set runtime path of the ${project} libraries?" ON)
IF(SET_RPATH)
  # Set up the RPATH so executables find the libraries even when installed in non-default location
  SET(CMAKE_MACOSX_RPATH 1)
  SET(CMAKE_SKIP_BUILD_RPATH  FALSE)
  SET(CMAKE_BUILD_WITH_INSTALL_RPATH FALSE)
  SET(CMAKE_INSTALL_RPATH "${CMAKE_INSTALL_PREFIX}/lib")

  # Add the automatically determined parts of the RPATH which point to directories outside
  # the build tree to the install RPATH
  SET(CMAKE_INSTALL_RPATH_USE_LINK_PATH TRUE)

  # the RPATH to be used when installing, but only if it's not a system directory
  LIST(FIND CMAKE_PLATFORM_IMPLICIT_LINK_DIRECTORIES "${CMAKE_INSTALL_PREFIX}/lib" isSystemDir)
  IF(${isSystemDir} EQUAL -1)
    SET(CMAKE_INSTALL_RPATH "${CMAKE_INSTALL_PREFIX}/lib")
  ENDIF(${isSystemDir} EQUAL -1)
ENDIF(SET_RPATH)

set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} "${CMAKE_SOURCE_DIR}/cmake")

# Declare ROOT dependency
find_package(ROOT REQUIRED COMPONENTS EG Eve Gui GuiHtml OPTIONAL_COMPONENTS ROOTEve ROOTWebDisplay RHTTP)
set(CMAKE_CXX_STANDARD ${ROOT_CXX_STANDARD})

# EVE7 (web-based) event display, if ROOT was built with root7 and webgui.
# Split ROOT packages (e.g. Fedora) declare the targets of all libraries, even
# those not installed: also look for the files.
set(DELPHES_EVE7 OFF)
if(TARGET ROOT::ROOTEve AND TARGET ROOT::ROOTWebDisplay AND TARGET ROOT::RHTTP)
  find_path(ROOT_EVE7_INCLUDE_DIR ROOT/REveManager.hxx HINTS ${ROOT_INCLUDE_DIRS} NO_DEFAULT_PATH)
  find_library(ROOT_EVE7_LIBRARY ROOTEve HINTS ${ROOT_LIBRARY_DIR} NO_DEFAULT_PATH)
  find_library(ROOT_WEBDISPLAY_LIBRARY ROOTWebDisplay HINTS ${ROOT_LIBRARY_DIR} NO_DEFAULT_PATH)
  find_library(ROOT_RHTTP_LIBRARY RHTTP HINTS ${ROOT_LIBRARY_DIR} NO_DEFAULT_PATH)
  if(ROOT_EVE7_INCLUDE_DIR AND ROOT_EVE7_LIBRARY AND ROOT_WEBDISPLAY_LIBRARY AND ROOT_RHTTP_LIBRARY)
    set(DELPHES_EVE7 ON)
  endif()
endif()
if(DELPHES_EVE7)
  message(STATUS "ROOT EVE7 found: building the web-based event display (display7)")
else()
  message(STATUS "ROOT EVE7 not found: the web-based event display (display7) is not built")
endif()

# Declare Pythia8 dependancy
find_package(Pythia8)
if(PYTHIA8_FOUND)
  include_directories(${PYTHIA8_INCLUDE_DIRS})
endif()

if(NOT DEFINED CMAKE_INSTALL_LIBDIR)
  set(CMAKE_INSTALL_LIBDIR "lib")
endif()

function(DELPHES_GENERATE_DICTIONARY dictionary)
  if(${ROOT_VERSION} VERSION_LESS "6.0.0")
    ROOT_GENERATE_DICTIONARY(${dictionary} ${ARGN})
  else()
    ROOT_GENERATE_DICTIONARY(${dictionary} MODULE ${dictionary} ${ARGN})
  endif()
endfunction()

# Define location of all other external dependencies
set(DelphesExternals_INCLUDE_DIR ${CMAKE_SOURCE_DIR}/external)

add_subdirectory(classes)
add_subdirectory(converters)
add_subdirectory(display)
if(DELPHES_EVE7)
  add_subdirectory(display7)
endif()
add_subdirectory(examples)
add_subdirectory(external)
add_subdirectory(modules)
add_subdirectory(readers)
add_subdirectory(cards)

add_library(Delphes SHARED
  $<TARGET_OBJECTS:classes>
  $<TARGET_OBJECTS:modules>
  $<TARGET_OBJECTS:ExRootAnalysis>
  $<TARGET_OBJECTS:fastjet>
  $<TARGET_OBJECTS:tcl>
  $<TARGET_OBJECTS:Hector>
  $<TARGET_OBJECTS:PUPPI>
  $<TARGET_OBJECTS:TrackCovariance>
)

add_library(Delphes::Delphes ALIAS Delphes)
target_link_libraries(Delphes PUBLIC ROOT::Core ROOT::Hist ROOT::Tree ROOT::MathCore ROOT::Physics ROOT::EG)
target_include_directories(Delphes PUBLIC
  $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}>
  $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/external>
  $<INSTALL_INTERFACE:include>
)

if(PYTHIA8_FOUND)
  target_link_libraries(Delphes PUBLIC ${PYTHIA8_LIBRARIES} ${CMAKE_DL_LIBS})
endif()

add_library(DelphesDisplay SHARED
  $<TARGET_OBJECTS:display>
)

add_library(Delphes::DelphesDisplay ALIAS DelphesDisplay)
target_link_libraries(DelphesDisplay PUBLIC Delphes ROOT::Geom ROOT::Graf3d ROOT::RGL ROOT::Eve ROOT::GuiHtml)

install(TARGETS Delphes DelphesDisplay EXPORT DelphesTargets DESTINATION lib)

if(DELPHES_EVE7)
  add_library(DelphesDisplay7 SHARED
    $<TARGET_OBJECTS:display7>
  )
  add_library(Delphes::DelphesDisplay7 ALIAS DelphesDisplay7)
  target_link_libraries(DelphesDisplay7 PUBLIC Delphes ROOT::Geom ROOT::Gpad ROOT::RHTTP ROOT::ROOTWebDisplay ROOT::ROOTEve)
  install(TARGETS DelphesDisplay7 EXPORT DelphesTargets DESTINATION lib)
endif()

# CMake package configuration, for find_package(Delphes) downstream
include(CMakePackageConfigHelpers)
set(DELPHES_CMAKE_INSTALL_DIR lib/cmake/Delphes)
set(DELPHES_INCLUDE_INSTALL_DIR include)
set(DELPHES_BINARY_INSTALL_DIR bin)
set(DELPHES_CARDS_INSTALL_DIR cards)

install(EXPORT DelphesTargets
  NAMESPACE Delphes::
  DESTINATION ${DELPHES_CMAKE_INSTALL_DIR})

configure_package_config_file(
  ${PROJECT_SOURCE_DIR}/cmake/DelphesConfig.cmake.in
  ${PROJECT_BINARY_DIR}/DelphesConfig.cmake
  INSTALL_DESTINATION ${DELPHES_CMAKE_INSTALL_DIR}
  PATH_VARS DELPHES_INCLUDE_INSTALL_DIR DELPHES_BINARY_INSTALL_DIR DELPHES_CARDS_INSTALL_DIR)

write_basic_package_version_file(
  ${PROJECT_BINARY_DIR}/DelphesConfigVersion.cmake
  VERSION ${PROJECT_VERSION}
  COMPATIBILITY SameMajorVersion)

install(FILES
  ${PROJECT_BINARY_DIR}/DelphesConfig.cmake
  ${PROJECT_BINARY_DIR}/DelphesConfigVersion.cmake
  DESTINATION ${DELPHES_CMAKE_INSTALL_DIR})
