# This file is part of Physica.
#
# SPDX-FileCopyrightText: 2026 Weibo He
# SPDX-License-Identifier: MPL-2.0
set(_OpenSHMEM_HINTS ${OpenSHMEM_ROOT})
if(CMAKE_LIBRARY_ARCHITECTURE)
    list(APPEND _OpenSHMEM_HINTS /usr/lib/${CMAKE_LIBRARY_ARCHITECTURE}/openmpi)
endif()

find_path(OpenSHMEM_INCLUDE_DIRS shmem.h
    HINTS ${_OpenSHMEM_HINTS} ENV OpenSHMEM_ROOT ENV OSHMEM_HOME
    PATH_SUFFIXES include)
find_library(OpenSHMEM_LIBRARY oshmem
    HINTS ${_OpenSHMEM_HINTS} ENV OpenSHMEM_ROOT ENV OSHMEM_HOME
    PATH_SUFFIXES lib)
find_program(OpenSHMEMEXEC_EXECUTABLE oshrun
    HINTS ${_OpenSHMEM_HINTS} ENV OpenSHMEM_ROOT ENV OSHMEM_HOME
    PATH_SUFFIXES bin)

find_library(OpenSHMEM_OPEN_PAL_LIBRARY open-pal
    HINTS ${_OpenSHMEM_HINTS} ENV OpenSHMEM_ROOT ENV OSHMEM_HOME
    PATH_SUFFIXES lib)
find_library(OpenSHMEM_OPEN_RTE_LIBRARY open-rte
    HINTS ${_OpenSHMEM_HINTS} ENV OpenSHMEM_ROOT ENV OSHMEM_HOME
    PATH_SUFFIXES lib)
set(OpenSHMEM_RUNTIME_LIBRARIES "")
foreach(_lib IN ITEMS ${OpenSHMEM_OPEN_PAL_LIBRARY} ${OpenSHMEM_OPEN_RTE_LIBRARY})
    if(_lib)
        list(APPEND OpenSHMEM_RUNTIME_LIBRARIES "${_lib}")
    endif()
endforeach()

set(OpenSHMEM_LIBRARIES ${OpenSHMEM_LIBRARY} ${OpenSHMEM_RUNTIME_LIBRARIES})

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(OpenSHMEM DEFAULT_MSG OpenSHMEM_INCLUDE_DIRS OpenSHMEM_LIBRARY)

if(OpenSHMEM_FOUND)
    if(NOT TARGET OpenSHMEM::shmem)
        add_library(OpenSHMEM::shmem UNKNOWN IMPORTED)
        set_target_properties(OpenSHMEM::shmem PROPERTIES
            IMPORTED_LOCATION "${OpenSHMEM_LIBRARY}"
            INTERFACE_INCLUDE_DIRECTORIES "${OpenSHMEM_INCLUDE_DIRS}"
            INTERFACE_LINK_LIBRARIES "${OpenSHMEM_RUNTIME_LIBRARIES}")
    endif()
endif()

mark_as_advanced(OpenSHMEM_INCLUDE_DIRS OpenSHMEM_LIBRARY OpenSHMEM_LIBRARIES OpenSHMEMEXEC_EXECUTABLE OpenSHMEM_OPEN_PAL_LIBRARY OpenSHMEM_OPEN_RTE_LIBRARY)
unset(_OpenSHMEM_HINTS)
unset(_lib)
