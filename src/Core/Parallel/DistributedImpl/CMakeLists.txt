# This file is part of Physica.
#
# SPDX-FileCopyrightText: 2026 Weibo He
# SPDX-License-Identifier: MPL-2.0
if(PHYSICA_MPI)
    target_sources(PhysicaCore PRIVATE MPI.cpp)
endif()

if(PHYSICA_OpenSHMEM)
    target_sources(PhysicaCore PRIVATE SHMEM.cpp)
endif()
